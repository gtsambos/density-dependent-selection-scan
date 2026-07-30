"""
Frequency-vs-area analysis for the tumor spatial-sweep model.

For each saved tree-sequence snapshot (simulation_<tick>.trees):
  1. Find all currently-alive cells descending from the driver mutation (m1),
     and compute the physical area they occupy (convex hull of their x,y positions).
  2. Sample several random "neutral" clades directly from the genealogy -- since
     this model has no recombination, a clade is just "everyone descending from
     some ancestral cell" -- and compute their occupied area too, as a background
     to compare the driver against.

Usage:
    python plot_frequency_area.py <output_dir> [--pattern simulation_*.trees] [--n-neutral 20]
"""
import argparse
import glob
import re

import numpy as np
import tskit
from scipy.spatial import ConvexHull
import matplotlib.pyplot as plt


def n_alive_individuals(ts):
    """Count distinct individuals with a currently-alive sample node in this
    snapshot -- avoids relying on pyslim's time-based "alive at" lookup, which
    can disagree with a snapshot's recorded cycle-stage metadata."""
    individuals = {ts.node(n).individual for n in ts.samples()}
    individuals.discard(tskit.NULL)
    return len(individuals)


def occupied_area(xy):
    """Convex hull area of a set of (x, y) points; needs >= 3 non-collinear points."""
    if len(xy) < 3:
        return 0.0
    try:
        return ConvexHull(xy).volume  # in 2D, ConvexHull.volume is the enclosed area
    except Exception:
        return 0.0


def positions_for_samples(ts, sample_nodes):
    xy = []
    for node in sample_nodes:
        ind = ts.node(node).individual
        if ind == tskit.NULL:
            continue
        loc = ts.individual(ind).location
        xy.append((loc[0], loc[1]))
    return np.array(xy)


def driver_clade(ts):
    """Sample nodes (currently alive cells) descending from the driver mutation."""
    muts = ts.tables.mutations
    if len(muts) == 0:
        return None
    site_pos = ts.tables.sites.position[muts.site[0]]
    node = muts.node[0]
    tree = ts.at(site_pos)
    return set(tree.samples(node))


def random_neutral_clades(tree, exclude, n_neutral, rng):
    """Sample several random clades from the genealogy (excluding the driver's own
    clade) as stand-ins for neutral mutations that could have arisen elsewhere
    in the (non-recombining) tree."""
    nodes = list(tree.nodes())
    rng.shuffle(nodes)
    clades = []
    for node in nodes:
        if len(clades) >= n_neutral:
            break
        clade = set(tree.samples(node))
        if clade and clade.isdisjoint(exclude):
            clades.append(clade)
    return clades


def process_snapshot(path, n_neutral, rng):
    ts = tskit.load(path)
    carriers = driver_clade(ts)
    if not carriers:
        return None

    n_alive = n_alive_individuals(ts)
    driver_freq = len(carriers) / n_alive
    driver_area = occupied_area(positions_for_samples(ts, carriers))

    tree = ts.first()
    neutral = random_neutral_clades(tree, carriers, n_neutral, rng)
    neutral_points = [
        (len(c) / n_alive, occupied_area(positions_for_samples(ts, c)))
        for c in neutral
    ]

    tick_match = re.search(r"_(\d+)\.trees$", path)
    tick = int(tick_match.group(1)) if tick_match else None
    return {
        "tick": tick,
        "driver_freq": driver_freq,
        "driver_area": driver_area,
        "neutral_points": neutral_points,
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("output_dir", help="folder containing simulation_*.trees snapshots")
    ap.add_argument("--pattern", default="simulation_*.trees")
    ap.add_argument("--n-neutral", type=int, default=20,
                     help="how many random neutral clades to sample per snapshot")
    args = ap.parse_args()

    rng = np.random.default_rng()
    files = sorted(glob.glob(f"{args.output_dir}/{args.pattern}"))
    if not files:
        raise SystemExit(f"No files matched {args.pattern} in {args.output_dir}")
    print(f"Found {len(files)} snapshot(s) to process")

    results = []
    for i, f in enumerate(files):
        results.append(process_snapshot(f, args.n_neutral, rng))
        if (i + 1) % 25 == 0 or (i + 1) == len(files):
            print(f"  processed {i + 1}/{len(files)}")
    results = [r for r in results if r is not None]
    if not results:
        raise SystemExit("No snapshot had the driver mutation present -- nothing to plot")

    fig, ax = plt.subplots()
    for i, r in enumerate(results):
        xs = [p[0] for p in r["neutral_points"]]
        ys = [p[1] for p in r["neutral_points"]]
        ax.scatter(xs, ys, color="gray", alpha=0.4, s=15,
                   label="neutral clades" if i == 0 else None)

    ax.plot([r["driver_freq"] for r in results],
            [r["driver_area"] for r in results],
            color="crimson", marker="o", label="driver mutation")

    ax.set_xlabel("Mutation frequency")
    ax.set_ylabel("Occupied area (convex hull)")
    ax.set_title("Driver mutation vs. random neutral clades: frequency vs. spatial spread")
    ax.legend()

    out_path = f"{args.output_dir}/frequency_area.png"
    fig.savefig(out_path, dpi=150)
    print(f"Saved plot to {out_path}")


if __name__ == "__main__":
    main()
