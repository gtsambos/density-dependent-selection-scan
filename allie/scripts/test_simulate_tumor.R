# test_simulate_tumor.R
#
# Small, fast smoke test for simulate_tumor(). Runs a boundary-driven (Eden)
# and a volumetric growth regime on a modest grid/population so the whole
# script finishes in well under 2 minutes, checks the returned output has
# the expected shape, and writes summary tables + diagnostic plots.
#
# Run directly, e.g.:
#   Rscript allie/scripts/test_simulate_tumor.R

library(dplyr)
library(tidyr)
library(ggplot2)

this_file_arg <- grep("^--file=", commandArgs(), value = TRUE)
script_dir <- if (length(this_file_arg) > 0) {
  dirname(normalizePath(sub("^--file=", "", this_file_arg)))
} else {
  "scripts"  # fall back to CWD-relative path when sourced interactively
}
source(file.path(script_dir, "simulate_tumor.R"))

repo_root <- dirname(script_dir)
out_dir <- file.path(repo_root, "out")
dir.create(out_dir, showWarnings = FALSE)

check_snapshot_shape <- function(sim, label) {
  snaps <- sim$snapshots
  expected_cols <- c("timestep", "mutation_id", "is_driver", "n_carriers", "pop_size",
                      "carrier_coords", "occupied_coords")
  stopifnot(all(expected_cols %in% names(snaps)))
  stopifnot(is.list(snaps$carrier_coords))
  stopifnot(is.list(snaps$occupied_coords))
  stopifnot(nrow(snaps) > 0)

  # n_carriers should match the row count of each carrier_coords entry
  mismatches <- purrr::map2_lgl(snaps$n_carriers, snaps$carrier_coords, ~ .x != nrow(.y))
  stopifnot(!any(mismatches))

  # occupied_coords should match pop_size at every row (it's the full lattice
  # occupancy, replicated across every mutation row for that timestep)
  occ_mismatches <- purrr::map2_lgl(snaps$pop_size, snaps$occupied_coords, ~ .x != nrow(.y))
  stopifnot(!any(occ_mismatches))

  # exactly one mutation flagged as driver per timestep once seeded (or zero, before seeding)
  driver_counts <- snaps |>
    group_by(timestep) |>
    summarise(n_driver = sum(is_driver), .groups = "drop") |>
    pull(n_driver)
  stopifnot(all(driver_counts %in% c(0, 1)))

  cat(sprintf(
    "[%s] OK: %d snapshot rows, final pop_size = %d, driver_id = %s\n",
    label, nrow(snaps), tail(snaps$pop_size, 1), sim$driver_id
  ))
}

# All occupied-cell (x, y) positions at a given timestep (the true tumor
# footprint, including cells with zero mutations).
occupied_positions_at <- function(snaps, t) {
  snaps |>
    filter(timestep == t) |>
    slice(1) |>
    pull(occupied_coords) |>
    (\(l) l[[1]])()
}

# Carrier (x, y) positions for one mutation at a given timestep, or an empty
# tibble if that mutation isn't present at that timestep.
carrier_positions_at <- function(snaps, t, mut_id) {
  row <- snaps |> filter(timestep == t, mutation_id == mut_id)
  if (nrow(row) == 0) return(tibble(x = numeric(0), y = numeric(0)))
  row$carrier_coords[[1]]
}

# Long-format table for downstream analysis: one row per (timestep,
# mutation_id) with frequency (= n_carriers / pop_size) alongside the raw
# carrier count and population size. This is the table to build the
# allele-frequency-vs-area selection scan on top of later.
mutation_frequency_table <- function(sim) {
  sim$snapshots |>
    as_tibble() |>
    transmute(timestep, mutation_id, is_driver, n_carriers, pop_size,
              frequency = n_carriers / pop_size)
}

# Per-cell grid for one mutation at a given timestep: every occupied lattice
# site, flagged with whether it carries the mutation. This is the data
# behind "color every cell in the grid by carrier status for mutation X".
mutation_grid_at <- function(sim, t, mut_id) {
  occupied <- occupied_positions_at(sim$snapshots, t)
  carriers <- carrier_positions_at(sim$snapshots, t, mut_id)
  occupied |>
    mutate(carrier = paste(x, y) %in% paste(carriers$x, carriers$y))
}

summarize_sim <- function(sim, label) {
  snaps <- sim$snapshots
  final_t <- max(snaps$timestep)

  final <- mutation_frequency_table(sim) |>
    filter(timestep == final_t) |>
    arrange(desc(n_carriers))

  cat("\n----------------------------------------\n")
  cat(sprintf("Summary: %s\n", label))
  cat("----------------------------------------\n")
  cat(sprintf("Timesteps logged: %d (t = %s)\n",
              n_distinct(snaps$timestep),
              paste(range(snaps$timestep), collapse = " to ")))
  cat(sprintf("Final population size (total cells): %d\n", unique(final$pop_size)))
  cat(sprintf("Driver mutation ID: %s\n", sim$driver_id))
  cat(sprintf("Total distinct mutations observed (any timestep): %d\n",
              n_distinct(snaps$mutation_id)))
  cat(sprintf("Mutations present at final timestep: %d\n", nrow(final)))
  cat("\nFinal-timestep mutation frequencies (carrier count, and % of cells; top 15):\n")
  final |>
    mutate(pct_cells = 100 * frequency) |>
    select(mutation_id, is_driver, n_carriers, pct_cells, frequency) |>
    head(15) |>
    as.data.frame() |>
    print(row.names = FALSE)
  invisible(final)
}

plot_sim <- function(sim, label, out_path) {
  snaps <- sim$snapshots
  final_t <- max(snaps$timestep)

  freq_df <- snaps |>
    mutate(frequency = n_carriers / pop_size,
           mutation_id = factor(mutation_id))

  # 1. Frequency trajectories over time for every mutation, driver highlighted
  p_traj <- ggplot(freq_df, aes(timestep, frequency, group = mutation_id)) +
    geom_line(data = filter(freq_df, !is_driver), color = "steelblue", alpha = 0.4) +
    geom_line(data = filter(freq_df, is_driver), color = "red", linewidth = 1.1) +
    ylim(0, 1) +
    labs(title = "Mutation frequency trajectories",
         x = "Timestep", y = "Frequency (fraction of cells)") +
    theme_minimal()

  # 2. Final-timestep frequency bar chart (top 20 mutations by carrier count)
  final <- freq_df |>
    filter(timestep == final_t) |>
    mutate(pct_cells = 100 * frequency) |>
    arrange(desc(n_carriers)) |>
    slice_head(n = 20) |>
    mutate(mutation_id = reorder(mutation_id, -n_carriers))

  p_bar <- ggplot(final, aes(mutation_id, pct_cells, fill = is_driver)) +
    geom_col() +
    scale_fill_manual(values = c(`TRUE` = "red", `FALSE` = "steelblue"), guide = "none") +
    labs(title = sprintf("Final frequencies (t = %d)", final_t),
         x = "Mutation ID", y = "% of cells") +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1))

  # 3. Number of distinct mutations present over time
  n_muts_by_t <- snaps |>
    group_by(timestep) |>
    summarise(n_mutations = n_distinct(mutation_id), .groups = "drop")

  p_count <- ggplot(n_muts_by_t, aes(timestep, n_mutations)) +
    geom_line() +
    geom_point() +
    labs(title = "Mutation count over time",
         x = "Timestep", y = "Number of mutations present") +
    theme_minimal()

  # 4. Spatial snapshot at final timestep: the true tumor footprint (all
  # occupied lattice cells, from occupied_coords), with driver carriers
  # highlighted, as a quick visual sanity check that cells occupy a
  # sensible contiguous region.
  all_cells <- occupied_positions_at(snaps, final_t)
  driver_cells <- carrier_positions_at(snaps, final_t, sim$driver_id)

  p_spatial <- ggplot(all_cells, aes(x, y)) +
    geom_point(color = "grey70", size = 0.6) +
    geom_point(data = driver_cells, color = "red", size = 0.8) +
    coord_fixed() +
    labs(title = "Spatial layout (final timestep)", x = "x", y = "y") +
    theme_minimal()

  combined <- gridExtra::arrangeGrob(p_traj, p_bar, p_count, p_spatial, ncol = 2,
                                      top = label)
  ggsave(out_path, combined, width = 10, height = 7.5, dpi = 130)
  combined
}

# Plot every occupied lattice cell at a given timestep, colored by whether
# it carries `mut_id` or not -- i.e. the full tumor grid highlighted for one
# specific mutation.
plot_mutation_grid <- function(sim, mut_id, t = NULL, title = NULL) {
  snaps <- sim$snapshots
  if (is.null(t)) t <- max(snaps$timestep)

  grid_df <- mutation_grid_at(sim, t, mut_id)
  freq <- sum(grid_df$carrier) / nrow(grid_df)

  if (is.null(title)) {
    driver_tag <- if (!is.na(sim$driver_id) && identical(mut_id, sim$driver_id)) " (driver)" else ""
    title <- sprintf("Mutation %d%s at t = %d (%.1f%% of cells)",
                      mut_id, driver_tag, t, 100 * freq)
  }

  ggplot(grid_df, aes(x, y, color = carrier)) +
    geom_point(size = 0.8) +
    scale_color_manual(values = c(`TRUE` = "red", `FALSE` = "grey80"),
                        labels = c(`TRUE` = "carrier", `FALSE` = "non-carrier"),
                        name = NULL) +
    coord_fixed() +
    labs(title = title, x = "x", y = "y") +
    theme_minimal()
}

# Grid-coloring panels for the driver plus the top N passenger mutations by
# final-timestep carrier count, arranged in one figure.
plot_top_mutation_grids <- function(sim, label, out_path, n_passengers = 3) {
  snaps <- sim$snapshots
  final_t <- max(snaps$timestep)

  top_passengers <- snaps |>
    filter(timestep == final_t, !is_driver) |>
    arrange(desc(n_carriers)) |>
    slice_head(n = n_passengers) |>
    pull(mutation_id)

  mut_ids <- c(sim$driver_id, top_passengers) |> (\(x) x[!is.na(x)])()
  if (length(mut_ids) == 0) {
    cat(sprintf("[%s] No mutations present at final timestep; skipping grid plots.\n", label))
    return(invisible(NULL))
  }

  plots <- lapply(mut_ids, function(m) plot_mutation_grid(sim, m, final_t))
  combined <- gridExtra::arrangeGrob(grobs = plots, ncol = min(2, length(plots)), top = label)
  ggsave(out_path, combined, width = 10, height = 4 * ceiling(length(plots) / 2), dpi = 130)
  combined
}

run_test <- function(label, max_push_distance) {
  t0 <- Sys.time()
  sim <- simulate_tumor(
    grid_size = 100,
    max_push_distance = max_push_distance,
    driver_fitness = 1.5,
    passenger_mutation_rate = 0.2,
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
sim_mixed      <- run_test("mixed (max_push_distance = 1, mostly boundary-driven)", 1)
sim_volumetric <- run_test("volumetric (max_push_distance = Inf)", Inf)

cat(sprintf("\nTotal test time: %.2fs\n", as.numeric(Sys.time() - t_start, units = "secs")))
cat("All checks passed.\n")

summarize_sim(sim_boundary, "boundary (max_push_distance = 0)")
summarize_sim(sim_mixed, "mixed (max_push_distance = 1, mostly boundary-driven)")
summarize_sim(sim_volumetric, "volumetric (max_push_distance = Inf)")

# Each plot is both saved to out/ and kept as an in-session variable (e.g.
# for viewing in Positron's Plots pane via `grid::grid.draw(plot_boundary)`).
plot_boundary <- plot_sim(sim_boundary, "boundary (max_push_distance = 0)",
                           file.path(out_dir, "test_output_boundary.png"))
plot_mixed <- plot_sim(sim_mixed, "mixed (max_push_distance = 1, mostly boundary-driven)",
                        file.path(out_dir, "test_output_mixed.png"))
plot_volumetric <- plot_sim(sim_volumetric, "volumetric (max_push_distance = Inf)",
                             file.path(out_dir, "test_output_volumetric.png"))

plot_boundary_grids <- plot_top_mutation_grids(
  sim_boundary, "boundary (max_push_distance = 0)",
  file.path(out_dir, "test_output_boundary_grids.png")
)
plot_mixed_grids <- plot_top_mutation_grids(
  sim_mixed, "mixed (max_push_distance = 1, mostly boundary-driven)",
  file.path(out_dir, "test_output_mixed_grids.png")
)
plot_volumetric_grids <- plot_top_mutation_grids(
  sim_volumetric, "volumetric (max_push_distance = Inf)",
  file.path(out_dir, "test_output_volumetric_grids.png")
)

cat(sprintf(
  "\nPlots written to:\n  %s\n  %s\n  %s\n  %s\n  %s\n  %s\n",
  file.path(out_dir, "test_output_boundary.png"),
  file.path(out_dir, "test_output_mixed.png"),
  file.path(out_dir, "test_output_volumetric.png"),
  file.path(out_dir, "test_output_boundary_grids.png"),
  file.path(out_dir, "test_output_mixed_grids.png"),
  file.path(out_dir, "test_output_volumetric_grids.png")
))
cat("Plot objects also available in session as: plot_boundary, plot_mixed, plot_volumetric, plot_boundary_grids, plot_mixed_grids, plot_volumetric_grids\n")
