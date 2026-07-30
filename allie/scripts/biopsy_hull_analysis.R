# biopsy_hull_analysis.R
#
# Runs the three growth regimes used in test_simulate_tumor.R (boundary,
# mixed, volumetric), takes ~50 non-overlapping biopsies from each final
# tumor, and for every mutation computes a convex-hull spatial-spread
# estimate from the biopsies it appears in. Plots hull area against two
# versions of allele frequency (whole-tumor AF, and AF pooled across just
# the biopsies inside that hull) for each regime.
#
# Raw per-regime data (whole-tumor mutation frequencies, biopsy summaries,
# and biopsy-level mutation AFs) is written to out/ as CSV so plots/analysis
# can be re-run later without re-simulating the tumors.
#
# Run directly, e.g.:
#   Rscript allie/scripts/biopsy_hull_analysis.R

library(dplyr)
library(ggplot2)

this_file_arg <- grep("^--file=", commandArgs(), value = TRUE)
script_dir <- if (length(this_file_arg) > 0) {
  dirname(normalizePath(sub("^--file=", "", this_file_arg)))
} else {
  "scripts"  # fall back to CWD-relative path when sourced interactively
}
source(file.path(script_dir, "simulate_tumor.R"))
source(file.path(script_dir, "biopsy_sampling.R"))

repo_root <- dirname(script_dir)
out_dir <- file.path(repo_root, "out")
dir.create(out_dir, showWarnings = FALSE)

# Whole-tumor long-format mutation frequency table at a given timestep
# (defaults to the final logged timestep).
whole_tumor_frequency_table <- function(sim, timestep = NULL) {
  snaps <- sim$snapshots
  if (is.null(timestep)) timestep <- max(snaps$timestep)
  snaps |>
    as_tibble() |>
    filter(timestep == .env$timestep) |>
    transmute(mutation_id, is_driver, n_carriers, pop_size,
              frequency = n_carriers / pop_size)
}

# Convex hull area (shoelace formula) over a set of (x, y) points. Returns
# 0 for fewer than 3 points or when all points are collinear (chull() then
# returns fewer than 3 hull vertices), since no 2D area is defined.
polygon_area <- function(x, y) {
  n <- length(x)
  if (n < 3) return(0)
  hull_idx <- chull(x, y)
  if (length(hull_idx) < 3) return(0)
  hx <- x[hull_idx]; hy <- y[hull_idx]
  # Shoelace formula, closing the polygon back to its first vertex.
  hx2 <- c(hx, hx[1]); hy2 <- c(hy, hy[1])
  abs(sum(hx2[-length(hx2)] * hy2[-1] - hx2[-1] * hy2[-length(hy2)])) / 2
}

# For every mutation present in at least 3 biopsies, compute:
#  - hull_area: convex hull area over the (x_center, y_center) of the
#    biopsies it appears in
#  - af_whole_tumor: its frequency across the whole tumor
#  - af_in_hull: its frequency pooled across just the biopsies making up
#    that hull (sum of carriers / sum of cells sampled in those biopsies)
mutation_hull_table <- function(sim, biopsy_result) {
  mutation_af <- biopsy_result$mutation_af
  whole_tumor <- whole_tumor_frequency_table(sim)

  mutation_af |>
    group_by(mutation_id, is_driver) |>
    filter(n() >= 3) |>
    summarise(
      hull_area = polygon_area(x_center, y_center),
      af_in_hull = sum(n_carriers) / sum(n_cells),
      n_biopsies_in_hull = n(),
      .groups = "drop"
    ) |>
    inner_join(whole_tumor |> select(mutation_id, af_whole_tumor = frequency),
               by = "mutation_id")
}

# Two-panel plot: hull area (y) vs whole-tumor AF (x), and hull area (y) vs
# in-hull pooled AF (x), for one growth regime.
plot_hull_vs_af <- function(hull_table, label, out_path) {
  passengers <- hull_table |> filter(!is_driver)
  driver <- hull_table |> filter(is_driver)

  # Passengers are drawn first, driver last (and larger/opaque) so it's
  # never hidden underneath overlapping passenger points at similar AF.
  p_whole <- ggplot(hull_table, aes(af_whole_tumor, hull_area, color = is_driver)) +
    geom_point(data = passengers, size = 2, alpha = 0.7) +
    geom_point(data = driver, size = 3.5, alpha = 1) +
    scale_color_manual(values = c(`TRUE` = "red", `FALSE` = "steelblue"), guide = "none") +
    labs(title = "Hull area vs whole-tumor AF",
         x = "Allele frequency (whole tumor)", y = "Convex hull area (biopsy centers)") +
    theme_minimal()

  p_hull <- ggplot(hull_table, aes(af_in_hull, hull_area, color = is_driver)) +
    geom_point(data = passengers, size = 2, alpha = 0.7) +
    geom_point(data = driver, size = 3.5, alpha = 1) +
    scale_color_manual(values = c(`TRUE` = "red", `FALSE` = "steelblue"),
                        labels = c(`TRUE` = "driver", `FALSE` = "passenger"), name = NULL) +
    labs(title = "Hull area vs in-hull pooled AF",
         x = "Allele frequency (pooled within hull biopsies)", y = "Convex hull area (biopsy centers)") +
    theme_minimal()

  combined <- gridExtra::arrangeGrob(p_whole, p_hull, ncol = 2, top = label)
  ggsave(out_path, combined, width = 10, height = 4.5, dpi = 130)
  combined
}

run_regime <- function(label, max_push_distance, file_tag) {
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
  cat(sprintf("[%s] simulated in %.2fs, final pop = %d\n",
              label, as.numeric(Sys.time() - t0, units = "secs"),
              tail(sim$snapshots$pop_size, 1)))

  biopsy_result <- take_biopsies(sim, n_biopsies = 50)
  cat(sprintf("[%s] %d non-empty biopsies (target 50)\n", label, nrow(biopsy_result$biopsies)))

  whole_tumor <- whole_tumor_frequency_table(sim)
  hull_table <- mutation_hull_table(sim, biopsy_result)

  # Raw data, saved so plots/analysis can be redone without re-simulating.
  write.csv(whole_tumor, file.path(out_dir, sprintf("%s_whole_tumor_af.csv", file_tag)), row.names = FALSE)
  write.csv(biopsy_result$biopsies, file.path(out_dir, sprintf("%s_biopsies.csv", file_tag)), row.names = FALSE)
  write.csv(biopsy_result$mutation_af, file.path(out_dir, sprintf("%s_biopsy_mutation_af.csv", file_tag)), row.names = FALSE)
  write.csv(hull_table, file.path(out_dir, sprintf("%s_mutation_hull.csv", file_tag)), row.names = FALSE)

  list(sim = sim, biopsy_result = biopsy_result, hull_table = hull_table)
}

t_start <- Sys.time()

result_boundary   <- run_regime("boundary (max_push_distance = 0)", 0, "boundary")
result_mixed      <- run_regime("mixed (max_push_distance = 1, mostly boundary-driven)", 1, "mixed")
result_volumetric <- run_regime("volumetric (max_push_distance = Inf)", Inf, "volumetric")

cat(sprintf("\nTotal time: %.2fs\n", as.numeric(Sys.time() - t_start, units = "secs")))

hull_boundary   <- result_boundary$hull_table
hull_mixed      <- result_mixed$hull_table
hull_volumetric <- result_volumetric$hull_table

plot_boundary_hull   <- plot_hull_vs_af(hull_boundary, "boundary (max_push_distance = 0)",
                                         file.path(out_dir, "boundary_hull_vs_af.png"))
plot_mixed_hull      <- plot_hull_vs_af(hull_mixed, "mixed (max_push_distance = 1, mostly boundary-driven)",
                                         file.path(out_dir, "mixed_hull_vs_af.png"))
plot_volumetric_hull <- plot_hull_vs_af(hull_volumetric, "volumetric (max_push_distance = Inf)",
                                         file.path(out_dir, "volumetric_hull_vs_af.png"))

cat("\nCSV + plot outputs written to out/ (boundary_*, mixed_*, volumetric_*)\n")
cat("In-session variables: result_boundary, result_mixed, result_volumetric (each with $sim, $biopsy_result, $hull_table)\n")
cat("Plot objects: plot_boundary_hull, plot_mixed_hull, plot_volumetric_hull\n")
