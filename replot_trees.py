"""Redraw the per-segment tree figures from saved Newick trees, without recomputing distances.

`benchmark.py segments` saves one Newick file per segment plus shared_strains.txt
(label, strain, per-segment accessions) in results/<job>/segment_trees_n<N>_<tag>/.
This script reads those files, looks up each tip's geography (or host) from the same
GenBank files the run used, and writes tree_<segment>.png next to each .nwk.

Example (on Koa, from the project root):
    python replot_trees.py results/15856477/segment_trees_n1000_edit --entries 2000
"""

import argparse
import os
import re

import phylo.config as config
from phylo.data_loader import load_segment_records
from phylo.plot_tree import plot_tree


def read_strain_table(tree_dir):
    """Return {segment: {accession: label}} from shared_strains.txt."""
    by_segment = {}
    with open(os.path.join(tree_dir, "shared_strains.txt")) as f:
        for line in f:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 3:
                continue
            label, accessions = parts[0], parts[2]
            for item in accessions.split():
                seg, acc = item.split(":", 1)
                by_segment.setdefault(seg.upper(), {})[acc] = label
    return by_segment


def main():
    """Redraw tree_<segment>.png for each saved Newick tree in tree_dir."""
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("tree_dir", help="A segment_trees_n<N>_<tag> directory with .nwk files.")
    parser.add_argument("--entries", type=int, required=True, help="--entries used by the original run (e.g. 2000).")
    parser.add_argument("--data-dir", default=None, help="Directory holding h5n_<segment>_<entries>.gb (default: data/).")
    parser.add_argument("--segments", type=str.upper, nargs="+", default=None, help="Default: every segment in the directory.")
    parser.add_argument("--color-by", choices=("geo", "host"), default="geo")
    parser.add_argument("--tolerance", type=float, default=config.DEFAULT_LENGTH_TOLERANCE)
    args = parser.parse_args()

    tree_dir = args.tree_dir.rstrip("/")
    acc_to_label = read_strain_table(tree_dir)
    segments = args.segments or list(acc_to_label)

    # Recover n and the metric tag from the directory name for the figure title
    m = re.search(r"segment_trees_n(\d+)_(.+)$", os.path.basename(tree_dir))
    n_strains, tag = (m.group(1), m.group(2)) if m else ("?", "")
    legend_title = "Geography" if args.color_by == "geo" else "Host"

    for seg in segments:
        nwk_path = os.path.join(tree_dir, f"tree_{seg.lower()}.nwk")
        with open(nwk_path) as f:
            newick = f.read().strip()

        gb_path = config.get_data_path(args.entries, segment=seg)
        if args.data_dir:
            gb_path = os.path.join(args.data_dir, os.path.basename(gb_path))
        # Metadata only: this parses the GenBank file and builds no distance matrix
        records, _ = load_segment_records(
            gb_path, segment=seg, max_records=args.entries, length_tolerance=args.tolerance, verbose=False
        )
        # Map each tip label to its trait via the accession recorded in shared_strains.txt
        wanted = acc_to_label[seg]
        trait_by_label = {wanted[r["id"]]: r[args.color_by] for r in records if r["id"] in wanted}
        missing = len(wanted) - len(trait_by_label)
        if missing:
            print(f"  {seg}: {missing} accessions not found in {gb_path}; those tips are drawn as unknown.")

        plot_tree(
            newick,
            trait_by_label,
            title=f"H5Nx {seg} NJ tree ({tag}, n={n_strains} shared strains)",
            legend_title=legend_title,
            save_path=os.path.join(tree_dir, f"tree_{seg.lower()}.png"),
        )


if __name__ == "__main__":
    main()
