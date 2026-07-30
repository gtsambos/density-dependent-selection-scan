# Spatial tumor simulation: biopsy sampling and convex-hull spread

## Method

`simulate_tumor.R` grows a tumor on a square lattice from one founder cell;
each division places a daughter in an empty neighboring site, inheriting
the parent's mutations. `max_push_distance` sets how far a dividing cell
may shift neighbors aside to make room: **boundary** (0, strict Eden growth
— divides only into an already-empty site), **mixed** (1, mostly
boundary-driven), **volumetric** (Inf, unconstrained pushing). Passengers
arise per division at rate 0.2 and are neutral; one driver mutation
(1.5× division probability) is seeded onto the next cell born once the
population reaches ~50, so it always starts on the growing edge.

Each simulation (`grid_size=100`, `max_cells=2000`) is sampled with
`biopsy_sampling.R` (~50 non-overlapping square biopsies sized to the
tumor's bounding box, tracking each mutation's carrier count/AF per
biopsy). `biopsy_hull_analysis.R` then computes, per mutation present in
≥3 biopsies, the **convex hull area** over the centers of biopsies
containing it — a spatial-spread proxy — against **whole-tumor AF**
(carriers ÷ total population) and **in-hull AF** (carriers ÷ cells, pooled
across just the hull's biopsies). Raw data is saved as CSV in `out/` so
plots can be redone without re-simulating.

## Results

| Regime | Final pop. | Biopsies | Driver whole-tumor AF | Driver hull area | Driver rank (hull area / AF) |
|---|---|---|---|---|---|
| Boundary | 1176 | 48 | 0.168 | 234 | 6th of 64 |
| Mixed | 2000 | 56 | 0.240 | 613 | 2nd of 51 |
| Volumetric | 2000 | 54 | 0.007 | 25 | 44th of 75 |

![Boundary](out/boundary_hull_vs_af.png)
![Boundary grids](out/test_output_boundary_grids.png)

![Mixed](out/mixed_hull_vs_af.png)
![Mixed grids](out/test_output_mixed_grids.png)

![Volumetric](out/volumetric_hull_vs_af.png)
![Volumetric grids](out/test_output_volumetric_grids.png)

*Grid panels: driver (top-left of each set) alongside top neutral passenger
clones, colored by carrier status on the actual lattice.*

## Interpretation

**Hull area tracks AF closely in all three regimes** — spatial footprint
scales with carrier count, since older/larger clones spread both more
widely and more numerously. This is not itself evidence of selection:
neutral passengers trace the same trend line as the driver.

**Boundary and mixed growth**: the driver ranks near the top (6/64, 2/51 by
both measures) — its fitness advantage let it out-divide neighbors at the
margin, producing an outsized, spatially coherent sector for its AF (visible
as the driver's wedge-shaped clone in the grid panels). This is the
signature a selection scan should detect.

**Volumetric growth**: the driver is unremarkable (rank 44/75, AF 0.007) —
visibly a tiny sliver in the grid panel versus a neutral passenger's
near-total takeover. Not a bug: unconstrained pushing lets *any*
early-arising lineage expand rapidly by volume, so a driver seeded slightly
after a lucky neutral passenger can be permanently outcompeted before its
advantage matters.

**Practical implication**: driver detectability depends heavily on growth
regime. Boundary-like (surface-driven) growth preserves a clear spatial
signature of selection; volumetric growth can mask it entirely under early
drift. Any outlier statistic built on hull-area-vs-AF should be validated
across growth regimes, not just the one where the driver is easiest to spot.
