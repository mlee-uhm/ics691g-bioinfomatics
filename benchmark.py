"""
Experiments for Hypotheses 2, 3 and 4.

  python benchmark.py accuracy  # normalized RF vs. k and MinHash sketch size (Hypothesis 2)
  python benchmark.py scaling   # runtime/memory of Mash distance and NJ as N grows (Hypothesis 3)
  python benchmark.py segments  # per-segment trees on shared strains, compared pairwise (Hypothesis 4)

Every mode writes a CSV and a PNG to --save-dir.
"""
import argparse
import csv
import os
import time
import tracemalloc

import numpy as np

import phylo.config as config
from phylo.data_loader import download_h5n_data, load_genbank
from phylo.edit_distance import edit_distance_matrix
from phylo.kmer_distance import kmer_distance_matrix
from phylo.metrics import robinson_foulds
from phylo.neighbor_joining import neighbor_joining
from phylo.plot_tree import plot_accuracy_curves, plot_scaling_curves
import phylo.segment_compare as segment_compare
from phylo.segment_compare import run_segment_comparison


def parse_args():
    """Parse the mode subcommand and its options."""
    # Options shared by every mode
    base = argparse.ArgumentParser(add_help=False)
    base.add_argument("--api-key", default=config.NCBI_API_KEY, help="NCBI API key (optional).")
    base.add_argument(
        "--email",
        default=config.NCBI_EMAIL,
        help="Contact address sent to NCBI (or set NCBI_EMAIL). Recommended.",
    )
    base.add_argument("--entries", type=int, default=None, help="Records to fetch/load (default depends on mode).")
    base.add_argument("--tolerance", type=float, default=config.DEFAULT_LENGTH_TOLERANCE)
    base.add_argument("--save-dir", default="results", help="Output directory for CSV and PNG (default: results).")
    base.add_argument("--seed", type=int, default=42, help="Seed for choosing sequence subsets.")
    base.add_argument("--force-download", action="store_true", help="Re-download even if the file exists.")

    # Options for the single-segment modes (accuracy, scaling)
    common = argparse.ArgumentParser(add_help=False, parents=[base])
    common.add_argument(
        "--segment", type=str.upper, default=config.DEFAULT_SEGMENT, choices=list(config.SEGMENTS.keys())
    )
    common.add_argument("--data-file", default=None, help="GenBank file (defaults to data/h5n_<segment>_<entries>.gb).")

    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest="mode", required=True)

    acc = sub.add_parser("accuracy", parents=[common], help="RF distance vs. k and sketch size.")
    acc.add_argument("--n", type=int, default=200, help="Sequences to use (default: 200).")
    acc.add_argument("--ks", type=int, nargs="+", default=[5, 7, 9, 11, 13, 15, 17, 21])
    acc.add_argument(
        "--sketch-sizes",
        nargs="+",
        default=["100", "500", "1000", "exact"],
        help='MinHash sketch sizes; "exact" uses all k-mers (default: 100 500 1000 exact).',
    )
    acc.add_argument(
        "--reference",
        choices=("edit", "exact"),
        default="edit",
        help="Reference tree: normalized edit distance NJ (default), or exact Mash at --reference-k.",
    )
    acc.add_argument("--reference-k", type=int, default=21)

    sc = sub.add_parser("scaling", parents=[common], help="Runtime and memory vs. number of sequences.")
    sc.add_argument("--sizes", type=int, nargs="+", default=[100, 250, 500, 1000, 2000])
    sc.add_argument("--k", type=int, default=config.DEFAULT_K_MER_SIZE)
    sc.add_argument("--sketch-size", type=int, default=None, help="MinHash sketch size (default: exact).")
    sc.add_argument("--repeats", type=int, default=1, help="Repeat each size and keep the fastest run.")

    seg = sub.add_parser(
        "segments",
        parents=[base],
        help="Build a tree per segment on strains shared by all of them and compare the topologies.",
    )
    seg.add_argument(
        "--segments",
        type=str.upper,
        nargs="+",
        default=["PB2", "PB1", "PA", "HA", "NP", "NA", "MP", "NS"],
        choices=list(config.SEGMENTS.keys()),
        help="Segments to compare (default: all eight).",
    )
    seg.add_argument(
        "--distance",
        choices=("mash", "edit", "both"),
        default="mash",
        help="Distance metric: mash (default), edit, or both (builds and compares both trees).",
    )
    seg.add_argument("--k", type=int, default=config.DEFAULT_K_MER_SIZE)
    seg.add_argument("--sketch-size", type=int, default=None, help="MinHash sketch size (default: exact).")
    seg.add_argument(
        "--max-strains",
        type=int,
        default=segment_compare.DEFAULT_MAX_STRAINS,
        help=(
            "Cap the shared strain set at this many strains, sampled with --seed "
            f"(default: {segment_compare.DEFAULT_MAX_STRAINS}; 0 means no cap)."
        ),
    )
    seg.add_argument(
        "--no-tree-plots",
        action="store_true",
        help="Skip the per-segment tree figures and draw only the comparison heatmaps.",
    )
    seg.add_argument(
        "--min-strains",
        type=int,
        default=4,
        help="Fail if fewer than this many strains are shared by all segments (default: 4).",
    )
    seg.add_argument(
        "--count-strains",
        action="store_true",
        help="Report how many strains the segments share and stop, without building any trees.",
    )
    seg.add_argument("--permutations", type=int, default=1000, help="Fitch permutations per segment.")
    seg.add_argument("--data-dir", default=None, help="Directory holding the per-segment GenBank files.")

    args = parser.parse_args()
    # Default entry count: enough records for the largest subset the mode needs
    if args.entries is None:
        if args.mode == "accuracy":
            args.entries = args.n
        elif args.mode == "scaling":
            args.entries = max(args.sizes)
        else:
            args.entries = 1000
    return args


def load_sequences(args):
    """Download the segment's GenBank file if needed and return (ids, seqs)."""
    data_file = args.data_file or config.get_data_path(args.entries, segment=args.segment)
    if not os.path.exists(data_file) or args.force_download:
        download_h5n_data(
            api_key=args.api_key,
            search_term=config.build_search_term(args.segment),
            entries=args.entries,
            output_path=data_file,
            email=args.email,
            force=args.force_download,
        )
    ids, seqs, _, _, _ = load_genbank(
        data_file, segment=args.segment, max_records=args.entries, length_tolerance=args.tolerance
    )
    return ids, seqs


def subset(ids, seqs, n, rng):
    """Random subset of n sequences (all of them if n >= len(ids)), in original order."""
    if n >= len(ids):
        return list(ids), list(seqs)
    idx = np.sort(rng.choice(len(ids), size=n, replace=False))
    return [ids[i] for i in idx], [seqs[i] for i in idx]


def write_csv(rows, path):
    """Write a list of uniform dicts to CSV, creating the parent directory."""
    os.makedirs(os.path.dirname(path) or ".", exist_ok=True)
    with open(path, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)
    print(f"Saved results to {path}")


def run_accuracy(args, ids, seqs):
    """Hypothesis 2: RF distance of Mash trees to a reference tree across k and sketch size."""
    rng = np.random.default_rng(args.seed)
    ids, seqs = subset(ids, seqs, args.n, rng)
    n = len(ids)
    seg = args.segment.lower()

    if args.reference == "edit":
        print(f"Building edit-distance reference tree on {n} sequences (this is the slow step)...", flush=True)
        ref_D = edit_distance_matrix(seqs, normalize=True)
        ref_label = "edit"
    else:
        print(f"Building exact Mash reference tree (k={args.reference_k}) on {n} sequences...", flush=True)
        ref_D = kmer_distance_matrix(seqs, k=args.reference_k)
        ref_label = f"exact_k{args.reference_k}"
    ref_newick = neighbor_joining(ids, ref_D).newick()

    # Build a Mash tree for every (sketch size, k) pair and score it against the reference
    rows = []
    for sketch in args.sketch_sizes:
        s = None if sketch == "exact" else int(sketch)
        for k in args.ks:
            t0 = time.perf_counter()
            D = kmer_distance_matrix(seqs, k=k, sketch_size=s)
            dist_time = time.perf_counter() - t0
            rf = robinson_foulds(neighbor_joining(ids, D).newick(), ref_newick)
            rows.append(
                {
                    "n_seqs": n,
                    "k": k,
                    "sketch_size": sketch,
                    "reference": ref_label,
                    "rf": rf["rf"],
                    "max_rf": rf["max_rf"],
                    "normalized_rf": round(rf["normalized_rf"], 6),
                    "distance_time_sec": round(dist_time, 6),
                }
            )
            print(f"  s={sketch:>6} k={k:>2}: normalized RF = {rf['normalized_rf']:.4f}", flush=True)

    write_csv(rows, os.path.join(args.save_dir, f"accuracy_{seg}_n{n}_ref-{ref_label}.csv"))
    plot_accuracy_curves(rows, save_path=os.path.join(args.save_dir, f"accuracy_{seg}_n{n}_ref-{ref_label}.png"))


def run_scaling(args, ids, seqs):
    """Hypothesis 3: runtime and peak memory of Mash + NJ as the number of sequences grows."""
    rng = np.random.default_rng(args.seed)
    seg = args.segment.lower()
    sizes = sorted({min(n, len(ids)) for n in args.sizes})
    if sizes[-1] < max(args.sizes):
        print(f"Only {len(ids)} sequences passed filtering; capping sizes at {len(ids)}.")

    rows = []
    for n in sizes:
        sub_ids, sub_seqs = subset(ids, seqs, n, rng)
        best = None
        for _ in range(args.repeats):
            tracemalloc.start()
            t0 = time.perf_counter()
            D = kmer_distance_matrix(sub_seqs, k=args.k, sketch_size=args.sketch_size)
            t1 = time.perf_counter()
            neighbor_joining(sub_ids, D)
            t2 = time.perf_counter()
            _, peak = tracemalloc.get_traced_memory()
            tracemalloc.stop()
            run = (t1 - t0, t2 - t1, peak / (1024 * 1024))
            # Keep the fastest repeat to reduce timing noise
            if best is None or run[0] + run[1] < best[0] + best[1]:
                best = run
        rows.append(
            {
                "n_seqs": n,
                "k": args.k,
                "sketch_size": args.sketch_size if args.sketch_size else "exact",
                "distance_time_sec": round(best[0], 6),
                "nj_time_sec": round(best[1], 6),
                "total_time_sec": round(best[0] + best[1], 6),
                "peak_memory_mb": round(best[2], 4),
            }
        )
        print(f"  N={n:>5}: Mash {best[0]:.3f}s, NJ {best[1]:.3f}s, peak {best[2]:.1f} MB", flush=True)

    tag = f"k{args.k}" + (f"_s{args.sketch_size}" if args.sketch_size else "")
    write_csv(rows, os.path.join(args.save_dir, f"scaling_{seg}_{tag}.csv"))
    if len(rows) >= 2:
        plot_scaling_curves(rows, save_path=os.path.join(args.save_dir, f"scaling_{seg}_{tag}.png"))


def run_segments(args):
    """Hypothesis 4: compare per-segment trees on the strains shared by all segments."""
    run_segment_comparison(
        segments=args.segments,
        entries=args.entries,
        api_key=args.api_key,
        email=args.email,
        length_tolerance=args.tolerance,
        data_dir=args.data_dir,
        force_download=args.force_download,
        distance=args.distance,
        k=args.k,
        sketch_size=args.sketch_size,
        max_strains=args.max_strains or None,
        min_strains=args.min_strains,
        seed=args.seed,
        permutations=args.permutations,
        save_dir=args.save_dir,
        plot=not args.count_strains,
        plot_trees=not args.no_tree_plots,
        count_only=args.count_strains,
    )


def main():
    """Dispatch to the selected experiment."""
    args = parse_args()
    if args.mode == "segments":
        run_segments(args)
        return
    ids, seqs = load_sequences(args)
    if args.mode == "accuracy":
        run_accuracy(args, ids, seqs)
    else:
        run_scaling(args, ids, seqs)


if __name__ == "__main__":
    main()
