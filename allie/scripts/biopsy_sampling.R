# biopsy_sampling.R
#
# Downstream sampling utility for simulate_tumor() output: lays a regular
# grid of small, non-overlapping square biopsy windows across the lattice
# and computes, per biopsy, the allele frequency of every mutation present
# among the cells that window captures.
#
# This file is meant to be `source()`d (after simulate_tumor.R). It defines
# functions only; the only top-level code is an example call guarded by
# `if (FALSE)` at the bottom.

library(dplyr)

# Lay out up to `n_biopsies` square windows in a roughly-square grid layout
# spanning the given [x_min, x_max] x [y_min, y_max] extent -- normally the
# tumor's own bounding box, not the full lattice, so windows are sized to
# actually land on tissue rather than mostly on empty lattice. Windows tile
# without overlapping. Returns a tibble(window_idx, x_min, x_max, y_min,
# y_max, x_center, y_center) for every candidate window -- including ones
# that may end up empty, which the caller filters out after checking cell
# occupancy.
.layout_biopsy_windows <- function(x_range, y_range, n_biopsies) {
  # Choose a near-square arrangement of windows (n_side x n_side >= n_biopsies)
  n_side <- ceiling(sqrt(n_biopsies))
  extent_x <- x_range[2] - x_range[1] + 1
  extent_y <- y_range[2] - y_range[1] + 1

  # Window size is chosen per axis so that n_side windows fully tile that
  # axis's extent with no gap at the far edge (ceiling, not floor -- the
  # last window absorbs any remainder rather than leaving uncovered space).
  window_size_x <- max(1, ceiling(extent_x / n_side))
  window_size_y <- max(1, ceiling(extent_y / n_side))

  x_starts <- x_range[1] + (seq_len(n_side) - 1) * window_size_x
  y_starts <- y_range[1] + (seq_len(n_side) - 1) * window_size_y
  x_starts <- x_starts[x_starts <= x_range[2]]
  y_starts <- y_starts[y_starts <= y_range[2]]

  expand.grid(x_start = x_starts, y_start = y_starts) |>
    mutate(
      window_idx = row_number(),
      x_min = x_start,
      x_max = pmin(x_start + window_size_x - 1, x_range[2]),
      y_min = y_start,
      y_max = pmin(y_start + window_size_y - 1, y_range[2]),
      x_center = (x_min + x_max) / 2,
      y_center = (y_min + y_max) / 2
    ) |>
    select(window_idx, x_min, x_max, y_min, y_max, x_center, y_center) |>
    as_tibble()
}

# Assign each (x, y) coordinate to the index of the window that contains it
# (or NA if none does, e.g. it falls outside the laid-out extent). Vectorized:
# since windows tile a regular grid of fixed per-axis window sizes starting
# at a known offset, a cell's window column/row can be computed directly by
# integer division instead of scanning every window per cell.
.assign_to_window <- function(x, y, windows) {
  window_size_x <- windows$x_max[1] - windows$x_min[1] + 1
  window_size_y <- windows$y_max[1] - windows$y_min[1] + 1
  x0 <- min(windows$x_min)
  y0 <- min(windows$y_min)
  n_side_x <- length(unique(windows$x_min))
  n_side_y <- length(unique(windows$y_min))

  col <- pmin(pmax(((x - x0) %/% window_size_x) + 1, 1), n_side_x)
  row <- pmin(pmax(((y - y0) %/% window_size_y) + 1, 1), n_side_y)

  # windows are laid out in expand.grid(x_start, y_start) order: x varies
  # fastest, so window_idx = row-major index over (col, row)
  window_idx <- (row - 1) * n_side_x + col
  in_range <- x >= x0 & x <= max(windows$x_max) & y >= y0 & y <= max(windows$y_max)
  ifelse(in_range & window_idx >= 1 & window_idx <= nrow(windows), window_idx, NA_integer_)
}

# Take non-overlapping square biopsies from a simulate_tumor() result at a
# given timestep (defaults to the final logged timestep).
#
# n_biopsies: target number of biopsy windows to lay out across the full
#   grid_size x grid_size lattice (actual count returned may be lower, since
#   windows with zero occupied cells are dropped).
#
# Returns a list:
#   biopsies: tibble, one row per non-empty biopsy, columns:
#     biopsy_id, x_center, y_center, n_cells
#   mutation_af: long-format tibble, one row per (biopsy_id, mutation_id):
#     biopsy_id, x_center, y_center, mutation_id, is_driver, n_carriers,
#     n_cells, frequency (= n_carriers / n_cells within that biopsy)
take_biopsies <- function(sim, timestep = NULL, n_biopsies = 50) {
  snaps <- sim$snapshots
  if (is.null(timestep)) timestep <- max(snaps$timestep)

  snaps_t <- snaps |> filter(timestep == .env$timestep)
  stopifnot(nrow(snaps_t) > 0)

  # Every occupied cell at this timestep (identical across all mutation rows
  # of snaps_t, so the first row's copy is representative).
  occupied_raw <- snaps_t$occupied_coords[[1]]

  # Size the window layout to the tumor's own bounding box, not the full
  # lattice -- otherwise most windows would land on empty space whenever
  # the lattice is much larger than the tumor itself.
  windows <- .layout_biopsy_windows(
    x_range = range(occupied_raw$x), y_range = range(occupied_raw$y),
    n_biopsies = n_biopsies
  )

  occupied <- occupied_raw |>
    mutate(window_idx = .assign_to_window(x, y, windows))

  cell_counts <- occupied |>
    filter(!is.na(window_idx)) |>
    count(window_idx, name = "n_cells")

  # Keep only non-empty windows, with clean sequential biopsy IDs.
  biopsies <- windows |>
    inner_join(cell_counts, by = "window_idx") |>
    arrange(window_idx) |>
    mutate(biopsy_id = row_number()) |>
    select(biopsy_id, window_idx, x_center, y_center, n_cells)

  window_to_biopsy <- biopsies |> select(window_idx, biopsy_id)

  # For each mutation present at this timestep, count carriers per biopsy.
  mutation_af <- snaps_t |>
    as_tibble() |>
    select(mutation_id, is_driver, carrier_coords) |>
    tidyr::unnest(carrier_coords) |>
    mutate(window_idx = .assign_to_window(x, y, windows)) |>
    inner_join(window_to_biopsy, by = "window_idx") |>
    count(biopsy_id, mutation_id, is_driver, name = "n_carriers") |>
    inner_join(biopsies |> select(biopsy_id, x_center, y_center, n_cells), by = "biopsy_id") |>
    mutate(frequency = n_carriers / n_cells) |>
    select(biopsy_id, x_center, y_center, mutation_id, is_driver, n_carriers, n_cells, frequency) |>
    arrange(biopsy_id, desc(n_carriers))

  list(biopsies = select(biopsies, biopsy_id, x_center, y_center, n_cells),
       mutation_af = mutation_af)
}

if (FALSE) {
  source("allie/scripts/simulate_tumor.R")

  # A large-ish lattice (relative to the tumor) so 50 non-overlapping
  # biopsies have room to spread out spatially. grid_size only sets the
  # lattice size, not tumor size -- growth rate is governed by perimeter,
  # so max_cells is what actually controls how large the tumor gets.
  sim <- simulate_tumor(
    grid_size = 250,
    max_push_distance = 1,
    driver_fitness = 1.5,
    passenger_mutation_rate = 0.2,
    max_timesteps = 500,
    max_cells = 5000,
    log_every = 20,
    seed = 1
  )

  result <- take_biopsies(sim, n_biopsies = 50)
  result$biopsies
  result$mutation_af
}
