# test_simulate_tumor.R
#
# Small, fast smoke test for simulate_tumor(). Runs a boundary-driven (Eden)
# and a volumetric growth regime on a modest grid/population so the whole
# script finishes in well under 2 minutes, and checks the returned output
# has the expected shape.
#
# Run directly, e.g.:
#   Rscript scripts/test_simulate_tumor.R

this_file_arg <- grep("^--file=", commandArgs(), value = TRUE)
script_dir <- if (length(this_file_arg) > 0) {
  dirname(normalizePath(sub("^--file=", "", this_file_arg)))
} else {
  "scripts"  # fall back to CWD-relative path when sourced interactively
}
source(file.path(script_dir, "simulate_tumor.R"))

check_snapshot_shape <- function(sim, label) {
  snaps <- sim$snapshots
  expected_cols <- c("timestep", "mutation_id", "is_driver", "n_carriers", "pop_size", "carrier_coords")
  stopifnot(all(expected_cols %in% names(snaps)))
  stopifnot(is.list(snaps$carrier_coords))
  stopifnot(nrow(snaps) > 0)

  # n_carriers should match the row count of each carrier_coords entry
  mismatches <- mapply(function(n, coords) n != nrow(coords),
                        snaps$n_carriers, snaps$carrier_coords)
  stopifnot(!any(mismatches))

  # exactly one mutation flagged as driver per timestep once seeded (or zero, before seeding)
  by_t <- split(snaps$is_driver, snaps$timestep)
  driver_counts <- vapply(by_t, sum, numeric(1))
  stopifnot(all(driver_counts %in% c(0, 1)))

  cat(sprintf(
    "[%s] OK: %d snapshot rows, final pop_size = %d, driver_id = %s\n",
    label, nrow(snaps), tail(snaps$pop_size, 1), sim$driver_id
  ))
}

run_test <- function(label, max_push_distance) {
  t0 <- Sys.time()
  sim <- simulate_tumor(
    grid_size = 100,
    max_push_distance = max_push_distance,
    driver_fitness = 1.5,
    passenger_mutation_rate = 0.01,
    max_timesteps = 300,
    max_cells = 2000,
    log_every = 10,
    seed = 1
  )
  elapsed <- as.numeric(Sys.time() - t0, units = "secs")
  cat(sprintf("[%s] finished in %.2fs\n", label, elapsed))
  check_snapshot_shape(sim, label)
  sim
}

t_start <- Sys.time()

sim_boundary   <- run_test("boundary (max_push_distance = 0)", 0)
sim_volumetric <- run_test("volumetric (max_push_distance = Inf)", Inf)

cat(sprintf("\nTotal test time: %.2fs\n", as.numeric(Sys.time() - t_start, units = "secs")))
cat("All checks passed.\n")
