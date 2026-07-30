# simulate_tumor.R
#
# 2D spatial tumor growth simulator on a square lattice, with mutation
# tracking, intended as input for downstream population-genetics-style
# selection scans (e.g. spatial outlier / convex-hull statistics computed
# elsewhere).
#
# This file is meant to be `source()`d. It defines functions only; the only
# top-level code is an example call guarded by `if (FALSE)` at the bottom.

# ---------------------------------------------------------------------------
# Internal helpers
# ---------------------------------------------------------------------------

# The 8 Moore-neighborhood direction vectors (dx, dy).
.directions_8 <- matrix(
  c(-1, -1,   0, -1,   1, -1,
    -1,  0,           1,  0,
    -1,  1,   0,  1,   1,  1),
  ncol = 2, byrow = TRUE
)

# Attempt a single division event for one occupied lattice cell.
#
# Walks outward from (x, y) along a randomly chosen direction, looking for
# the nearest empty site up to `max_push_distance` steps away (or to the
# grid edge, if max_push_distance = Inf). If found, every occupied cell
# between the parent and that empty site is shifted one step further out
# along the line, which vacates the site immediately next to the parent.
# A daughter cell (inheriting the parent's mutations) is placed there.
#
# This "push" mechanic is what makes max_push_distance = 0 equivalent to
# strict Eden (boundary-only) growth: with distance 0, only a division
# attempt whose neighboring site is *already* empty can succeed, since
# there is no room to shift anything. Larger (or infinite) push distances
# let interior cells shove neighbors outward, approximating unconstrained
# volumetric growth.
#
# Returns a list(success = logical, lattice = matrix, new_cell_id = integer
# or NA, new_cell_pos = c(x, y) or NA) so the caller can update bookkeeping
# (cell IDs, mutation carriers) only when a division actually occurs.
.attempt_division <- function(lattice, x, y, grid_size, max_push_distance, next_cell_id) {
  dir_idx <- sample.int(nrow(.directions_8), 1)
  dx <- .directions_8[dir_idx, 1]
  dy <- .directions_8[dir_idx, 2]

  # How far we're allowed to walk before giving up. max_push_distance counts
  # the number of already-occupied neighbors that may be pushed aside, so
  # the walk must always check at least 1 step out (the site immediately
  # adjacent to the parent) even when max_push_distance = 0: that lets a
  # division succeed exactly when the adjacent site is already empty,
  # which is what makes 0 equivalent to strict Eden (boundary-only) growth.
  max_steps <- if (is.infinite(max_push_distance)) grid_size else max_push_distance + 1

  # Walk outward step by step, recording lattice coordinates, until we hit
  # an empty site or run off the grid / exceed max_steps.
  empty_step <- NA_integer_
  steps_x <- integer(0)
  steps_y <- integer(0)
  step <- 1
  while (step <= max_steps) {
    nx <- x + dx * step
    ny <- y + dy * step
    if (nx < 1 || nx > grid_size || ny < 1 || ny > grid_size) break  # fell off the lattice

    steps_x[step] <- nx
    steps_y[step] <- ny

    if (lattice[nx, ny] == 0L) {
      empty_step <- step
      break
    }
    step <- step + 1
  }

  if (is.na(empty_step)) {
    # No empty site found within reach: division attempt fails outright.
    return(list(success = FALSE, lattice = lattice,
                new_cell_id = NA_integer_, new_cell_pos = c(NA, NA)))
  }

  # Shift every occupied cell along the line segment outward by one
  # position, working from the empty site back toward the parent. This
  # frees up the site immediately adjacent to the parent (step 1) for the
  # new daughter cell, while preserving every intermediate cell's identity
  # and mutation set (they just move one step further from the parent).
  if (empty_step > 1) {
    for (s in seq(empty_step, 2, by = -1)) {
      lattice[steps_x[s], steps_y[s]] <- lattice[steps_x[s - 1], steps_y[s - 1]]
    }
  }

  daughter_x <- steps_x[1]
  daughter_y <- steps_y[1]
  lattice[daughter_x, daughter_y] <- next_cell_id

  list(success = TRUE, lattice = lattice,
       new_cell_id = next_cell_id, new_cell_pos = c(daughter_x, daughter_y))
}

# Build a single long-format snapshot (one row per mutation present) for
# the current population state.
.build_snapshot <- function(timestep, occupied_positions, cell_mutations, driver_id) {
  # occupied_positions: data.frame(cell_id, x, y) for all currently occupied cells
  # cell_mutations: named list, cell_id (as character) -> integer vector of mutation IDs

  pop_size <- nrow(occupied_positions)

  # Full lattice occupancy at this timestep (every occupied cell, regardless
  # of mutation status). Stored identically on every row of the snapshot so
  # downstream code can recover "all cells" (e.g. to color a full tumor grid
  # by carrier/non-carrier for one mutation) without having to union across
  # every mutation's carrier_coords, which silently misses cells that carry
  # no mutation at all.
  occupied_coords <- occupied_positions[, c("x", "y"), drop = FALSE]
  rownames(occupied_coords) <- NULL

  empty_snapshot <- function() {
    df <- data.frame(
      timestep = integer(0), mutation_id = integer(0), is_driver = logical(0),
      n_carriers = integer(0), pop_size = integer(0)
    )
    df$carrier_coords <- list()
    df$occupied_coords <- list()
    df
  }

  if (pop_size == 0L) return(empty_snapshot())

  # Map each occupied cell to its mutation vector, then invert to
  # mutation_id -> which cells (rows of occupied_positions) carry it.
  mut_lists <- cell_mutations[as.character(occupied_positions$cell_id)]
  all_muts <- sort(unique(unlist(mut_lists, use.names = FALSE)))

  if (length(all_muts) == 0L) return(empty_snapshot())

  rows <- vector("list", length(all_muts))
  for (i in seq_along(all_muts)) {
    mid <- all_muts[i]
    carries <- vapply(mut_lists, function(m) mid %in% m, logical(1))
    coords <- occupied_positions[carries, c("x", "y"), drop = FALSE]
    rownames(coords) <- NULL

    rows[[i]] <- data.frame(
      timestep = timestep,
      mutation_id = mid,
      is_driver = identical(mid, driver_id) && !is.na(driver_id),
      n_carriers = sum(carries),
      pop_size = pop_size
    )
    rows[[i]]$carrier_coords <- list(coords)
    rows[[i]]$occupied_coords <- list(occupied_coords)
  }

  do.call(rbind, rows)
}

# ---------------------------------------------------------------------------
# Main simulation function
# ---------------------------------------------------------------------------

#' Simulate 2D spatial tumor growth with mutation tracking
#'
#' @param grid_size lattice is grid_size x grid_size
#' @param max_push_distance 0 = strict boundary-only (Eden) growth;
#'   Inf = unconstrained volumetric growth
#' @param driver_fitness multiplicative division-probability advantage for
#'   cells carrying the driver mutation
#' @param driver_seed_time timestep at which to seed the driver mutation in
#'   one random existing cell; if NULL, seeded automatically once the
#'   population first reaches ~50 cells
#' @param passenger_mutation_rate probability a new passenger mutation
#'   arises per division event
#' @param max_timesteps hard cap on number of timesteps simulated
#' @param max_cells hard stop once population reaches this size
#' @param log_every record a snapshot every N timesteps (plus the final one)
#' @param seed optional RNG seed for reproducibility
#'
#' @return list(snapshots, driver_id, params)
simulate_tumor <- function(grid_size = 150,
                            max_push_distance = 0,
                            driver_fitness = 1.5,
                            driver_seed_time = NULL,
                            passenger_mutation_rate = 0.2,
                            max_timesteps = 500,
                            max_cells = 5000,
                            log_every = 5,
                            seed = NULL) {

  if (!is.null(seed)) set.seed(seed)

  base_division_prob <- 0.1
  auto_seed_pop_threshold <- 50  # used only when driver_seed_time is NULL

  params <- list(
    grid_size = grid_size,
    max_push_distance = max_push_distance,
    driver_fitness = driver_fitness,
    driver_seed_time = driver_seed_time,
    passenger_mutation_rate = passenger_mutation_rate,
    max_timesteps = max_timesteps,
    max_cells = max_cells,
    log_every = log_every,
    seed = seed
  )

  # --- Lattice and bookkeeping setup -----------------------------------
  lattice <- matrix(0L, nrow = grid_size, ncol = grid_size)
  center <- ceiling(grid_size / 2)

  next_cell_id <- 1L
  next_mutation_id <- 1L
  driver_id <- NA_integer_
  driver_seeded <- FALSE
  driver_pending <- FALSE  # TRUE once the seeding condition is met, until the
                           # next daughter cell is actually born and tagged

  founder_id <- next_cell_id
  next_cell_id <- next_cell_id + 1L
  lattice[center, center] <- founder_id

  # Mutation carrier sets: named list keyed by cell_id (as character),
  # each element an integer vector of mutation IDs that cell carries.
  # A plain named list is a simple, readable stand-in for a hash map here;
  # cell counts (<=5000) keep lookups cheap enough without extra machinery.
  cell_mutations <- list()
  cell_mutations[[as.character(founder_id)]] <- integer(0)

  snapshots <- list()

  # --- Main timestep loop -----------------------------------------------
  for (t in seq_len(max_timesteps)) {

    occupied_idx <- which(lattice != 0L, arr.ind = TRUE)
    pop_size <- nrow(occupied_idx)
    if (pop_size == 0L) break  # shouldn't happen, but guards against edge cases

    occupied_positions <- data.frame(
      cell_id = lattice[occupied_idx],
      x = occupied_idx[, 1],
      y = occupied_idx[, 2]
    )

    # Mark the driver as ready to seed once the population first reaches the
    # threshold (auto mode) or the requested timestep arrives (manual mode).
    # The driver is NOT retroactively attached to an existing cell -- it is
    # attached to the next daughter cell actually born (see division loop
    # below), so it always starts life on the current growing edge rather
    # than potentially deep in an already-settled, boxed-in interior.
    should_auto_seed <- is.null(driver_seed_time) &&
      !driver_seeded && !driver_pending && pop_size >= auto_seed_pop_threshold
    should_manual_seed <- !is.null(driver_seed_time) &&
      !driver_seeded && !driver_pending && t >= driver_seed_time

    if (should_auto_seed || should_manual_seed) {
      driver_pending <- TRUE
    }

    # Each occupied cell independently attempts division this timestep,
    # in random order (avoids systematic bias toward low-index cells).
    division_order <- sample.int(pop_size)

    for (row_i in division_order) {
      if (sum(lattice != 0L) >= max_cells) break  # hard population cap

      parent_id <- occupied_positions$cell_id[row_i]
      parent_x <- occupied_positions$x[row_i]
      parent_y <- occupied_positions$y[row_i]

      # Guard against the parent having been overwritten by an earlier
      # shift this timestep (its old (x,y) position may now hold a
      # different, shifted cell). Confirm it's still there before dividing.
      if (lattice[parent_x, parent_y] != parent_id) next

      parent_muts <- cell_mutations[[as.character(parent_id)]]
      has_driver <- driver_seeded && (driver_id %in% parent_muts)
      division_prob <- base_division_prob * if (has_driver) driver_fitness else 1

      if (runif(1) > division_prob) next  # division attempt not triggered this step

      result <- .attempt_division(lattice, parent_x, parent_y, grid_size,
                                   max_push_distance, next_cell_id)
      lattice <- result$lattice
      if (!result$success) next  # no room found within push distance

      daughter_id <- result$new_cell_id
      next_cell_id <- next_cell_id + 1L

      daughter_muts <- parent_muts

      # If a driver seeding was triggered earlier this timestep (or in a
      # prior one, if no division succeeded since), attach it to this
      # daughter cell -- the next cell actually born -- rather than an
      # existing cell, so it always starts on the growing edge.
      if (driver_pending) {
        driver_id <- next_mutation_id
        next_mutation_id <- next_mutation_id + 1L
        daughter_muts <- c(daughter_muts, driver_id)
        driver_pending <- FALSE
        driver_seeded <- TRUE
      }

      if (runif(1) < passenger_mutation_rate) {
        daughter_muts <- c(daughter_muts, next_mutation_id)
        next_mutation_id <- next_mutation_id + 1L
      }
      cell_mutations[[as.character(daughter_id)]] <- daughter_muts
    }

    pop_size_now <- sum(lattice != 0L)

    if (t %% log_every == 0 || t == max_timesteps || pop_size_now >= max_cells) {
      occ_idx_now <- which(lattice != 0L, arr.ind = TRUE)
      occupied_positions_now <- data.frame(
        cell_id = lattice[occ_idx_now],
        x = occ_idx_now[, 1],
        y = occ_idx_now[, 2]
      )
      snapshots[[length(snapshots) + 1L]] <- .build_snapshot(
        t, occupied_positions_now, cell_mutations, driver_id
      )
    }

    if (pop_size_now >= max_cells) break
  }

  snapshots_df <- do.call(rbind, snapshots)
  rownames(snapshots_df) <- NULL

  list(
    snapshots = snapshots_df,
    driver_id = driver_id,
    params = params
  )
}

# ---------------------------------------------------------------------------
# Example usage (not run on source)
# ---------------------------------------------------------------------------

if (FALSE) {

  # Boundary-driven Eden growth: cells can only divide into already-empty
  # neighboring sites, so growth happens strictly at the tumor edge.
  sim_boundary <- simulate_tumor(
    grid_size = 150,
    max_push_distance = 0,
    driver_fitness = 1.5,
    passenger_mutation_rate = 0.2,
    max_timesteps = 500,
    max_cells = 5000,
    log_every = 5,
    seed = 1
  )

  # Unconstrained volumetric growth: interior cells can push neighbors
  # outward all the way to the lattice edge to make room for a daughter.
  sim_volumetric <- simulate_tumor(
    grid_size = 150,
    max_push_distance = Inf,
    driver_fitness = 1.5,
    passenger_mutation_rate = 0.2,
    max_timesteps = 500,
    max_cells = 5000,
    log_every = 5,
    seed = 1
  )

  str(sim_boundary$snapshots)
  sim_boundary$driver_id
  sim_volumetric$driver_id
}
