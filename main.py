"""Command-line entry point: download data, build an NJ tree, test clustering and plot.

Also runs the Mash vs. edit benchmark (--compare-edit) and the cross-segment comparison
(--compare-segments).
"""

import argparse
import os
import time
import tracemalloc

import phylo.config as config
from phylo.compare_edit import compare_mash_vs_edit
from phylo.data_loader import download_h5n_data, load_genbank
from phylo.edit_distance import edit_distance_matrix
from phylo.kmer_distance import kmer_distance_matrix
from phylo.metrics import fitch_parsimony_test
from phylo.neighbor_joining import neighbor_joining
from phylo.plot_tree import plot_tree
import phylo.segment_compare as segment_compare
from phylo.segment_compare import run_segment_comparison


def parse_args():
    """Define and parse the command-line options."""
    parser = argparse.ArgumentParser(
        description=(
            "Download H5Nx sequences, build a Neighbor-Joining tree from Mash (k-mer) or edit "
            "distances, test host/geography clustering, and benchmark performance."
        )
    )
    parser.add_argument(
        "--api-key",
        type=str,
        default=config.NCBI_API_KEY,
        help="NCBI API key (or set NCBI_API_KEY). Optional; speeds up downloads.",
    )
    parser.add_argument(
        "--email",
        type=str,
        default=config.NCBI_EMAIL,
        help=(
            "Contact address sent to NCBI with each request (or set NCBI_EMAIL). "
            "Recommended: NCBI warns you before blocking heavy usage."
        ),
    )
    parser.add_argument(
        "--segment",
        type=str.upper,
        default=config.DEFAULT_SEGMENT,
        choices=list(config.SEGMENTS.keys()),
        help=f"Influenza A genome segment to analyze (default: {config.DEFAULT_SEGMENT}).",
    )
    parser.add_argument(
        "--entries",
        type=int,
        default=config.DEFAULT_ENTRIES,
        help=f"Number of records to fetch/load before length filtering (default: {config.DEFAULT_ENTRIES}).",
    )
    parser.add_argument(
        "--distance",
        choices=("mash", "edit", "both"),
        default="mash",
        help=(
            "Distance metric for the tree (default: mash). 'both' applies only to "
            "--compare-segments, where it builds a Mash tree and an edit-distance tree per "
            "segment and compares them."
        ),
    )
    parser.add_argument(
        "--k",
        type=int,
        default=config.DEFAULT_K_MER_SIZE,
        help=f"k-mer size for Mash distance (default: {config.DEFAULT_K_MER_SIZE}).",
    )
    parser.add_argument(
        "--sketch-size",
        type=int,
        default=None,
        help="MinHash sketch size s for Mash distance. Omit to use exact Jaccard over all k-mers.",
    )
    parser.add_argument(
        "--no-normalize",
        action="store_true",
        help="With --distance edit: use raw edit counts instead of dividing by the longer length.",
    )
    parser.add_argument(
        "--tolerance",
        type=float,
        default=config.DEFAULT_LENGTH_TOLERANCE,
        help=f"Length filter tolerance around median (default: {config.DEFAULT_LENGTH_TOLERANCE}).",
    )
    parser.add_argument(
        "--data-file",
        type=str,
        default=None,
        help="Custom path to a GenBank file (defaults to data/h5n_<segment>_<entries>.gb).",
    )
    parser.add_argument(
        "--force-download",
        action="store_true",
        help="Overwrite an existing local GenBank file by re-downloading from NCBI.",
    )
    parser.add_argument(
        "--save-dir",
        type=str,
        default=None,
        help="Directory to save plots as PNGs instead of opening interactive windows.",
    )
    parser.add_argument(
        "--no-plot",
        action="store_true",
        help="Skip plotting (useful for running back-to-back benchmarks).",
    )
    parser.add_argument(
        "--compare-segments",
        type=str.upper,
        nargs="+",
        default=None,
        choices=list(config.SEGMENTS.keys()),
        metavar="SEG",
        help=(
            "Compare trees across segments: build one tree per segment over the strains shared "
            "by all of them and report pairwise Robinson-Foulds distance. --segment is always "
            "included, so '--segment HA --compare-segments PB2 PB1' compares HA, PB2 and PB1."
        ),
    )
    parser.add_argument(
        "--count-strains",
        action="store_true",
        help=(
            "With --compare-segments: report how many strains the segments share and stop, "
            "without building any trees. Use this to size a run before committing to it."
        ),
    )
    parser.add_argument(
        "--max-strains",
        type=int,
        default=segment_compare.DEFAULT_MAX_STRAINS,
        help=(
            "With --compare-segments: cap the shared strain set at this many strains, sampled "
            f"with --seed (default: {segment_compare.DEFAULT_MAX_STRAINS}; 0 means no cap)."
        ),
    )
    parser.add_argument(
        "--seed",
        type=int,
        default=42,
        help="Seed for the random strain subset taken by --max-strains (default: 42).",
    )
    parser.add_argument(
        "--no-tree-plots",
        action="store_true",
        help="With --compare-segments: skip the per-segment tree figures.",
    )
    parser.add_argument(
        "--min-strains",
        type=int,
        default=4,
        help="With --compare-segments: fail if fewer strains are shared than this (default: 4).",
    )
    parser.add_argument(
        "--compare-edit",
        action="store_true",
        help="Benchmark Mash vs. edit distance on the same sequences and report Robinson-Foulds distance.",
    )
    parser.add_argument(
        "--permutations",
        type=int,
        default=1000,
        help="Number of permutations for Fitch parsimony trait clustering tests (default: 1000).",
    )
    return parser.parse_args()


def mash_tag(k, sketch_size):
    """Short filename/label tag describing the Mash settings."""
    return f"k{k}" if sketch_size is None else f"k{k}_s{sketch_size}"


def main():
    args = parse_args()

    if args.distance == "both" and not args.compare_segments:
        raise SystemExit("--distance both only applies with --compare-segments.")

    # 0. Cross-segment comparison mode: its own download/load path, one tree per segment
    if args.compare_segments:
        run_segment_comparison(
            segments=[args.segment] + list(args.compare_segments),
            entries=args.entries,
            api_key=args.api_key,
            email=args.email,
            length_tolerance=args.tolerance,
            force_download=args.force_download,
            # With --compare-segments, --data-file names the directory the per-segment
            # GenBank files live in, since one file per segment is needed
            data_dir=os.path.dirname(args.data_file) if args.data_file else None,
            distance=args.distance,
            k=args.k,
            sketch_size=args.sketch_size,
            max_strains=args.max_strains or None,
            min_strains=args.min_strains,
            seed=args.seed,
            permutations=args.permutations,
            save_dir=args.save_dir,
            plot=not (args.no_plot or args.count_strains),
            plot_trees=not args.no_tree_plots,
            count_only=args.count_strains,
        )
        return

    data_file = args.data_file or config.get_data_path(args.entries, segment=args.segment)
    seg_tag = args.segment.lower()

    # 1. Download data if missing or if --force-download was requested
    if not os.path.exists(data_file) or args.force_download:
        search_term = config.build_search_term(args.segment)
        download_h5n_data(
            api_key=args.api_key,
            search_term=search_term,
            entries=args.entries,
            output_path=data_file,
            email=args.email,
            force=args.force_download,
        )

    # 2. Load and filter homologous sequences for the selected segment
    ids, seqs, host_by_id, geo_by_id, length_stats = load_genbank(
        data_file,
        segment=args.segment,
        max_records=args.entries,
        length_tolerance=args.tolerance,
    )
    n = len(ids)

    # 3. Optional Mash vs. Edit Distance benchmark mode
    if args.compare_edit:
        print(f"Running Mash ({mash_tag(args.k, args.sketch_size)}) vs. edit distance on {n} sequences...", flush=True)
        mash_res, edit_res, _ = compare_mash_vs_edit(
            sequences=seqs,
            seq_ids=ids,
            host_by_id=host_by_id,
            geo_by_id=geo_by_id,
            mash_fn=kmer_distance_matrix,
            nj_fn=neighbor_joining,
            k=args.k,
            sketch_size=args.sketch_size,
            permutations=args.permutations,
        )

        if not args.no_plot:
            mash_path, edit_path = None, None
            if args.save_dir:
                os.makedirs(args.save_dir, exist_ok=True)
                mash_path = os.path.join(
                    args.save_dir, f"tree_mash_{seg_tag}_n{n}_{mash_tag(args.k, args.sketch_size)}.png"
                )
                edit_path = os.path.join(args.save_dir, f"tree_edit_{seg_tag}_n{n}.png")

            plot_tree(
                mash_res["newick"],
                geo_by_id,
                title=f"H5N {args.segment} Mash Tree ({mash_tag(args.k, args.sketch_size)}, n={n})",
                legend_title="Geography",
                save_path=mash_path,
            )
            plot_tree(
                edit_res["newick"],
                geo_by_id,
                title=f"H5N {args.segment} Edit Distance Tree (n={n})",
                legend_title="Geography",
                save_path=edit_path,
            )
        return

    # 4. Benchmark distance matrix + Neighbor-Joining
    if args.distance == "mash":
        metric_label = f"Mash ({mash_tag(args.k, args.sketch_size)})"
        file_tag = mash_tag(args.k, args.sketch_size)
    else:
        metric_label = f"Edit distance ({'raw' if args.no_normalize else 'normalized'})"
        file_tag = "edit"

    # Time the distance matrix and NJ separately; track peak memory over both
    print("Starting memory and time tracking...", flush=True)
    tracemalloc.start()
    t0 = time.perf_counter()

    if args.distance == "mash":
        D = kmer_distance_matrix(seqs, k=args.k, sketch_size=args.sketch_size)
    else:
        D = edit_distance_matrix(seqs, normalize=not args.no_normalize)
    t1 = time.perf_counter()
    print(f"Distance matrix finished in {t1 - t0:.2f}s. Starting Neighbor-Joining...", flush=True)

    tree = neighbor_joining(ids, D)
    t2 = time.perf_counter()

    _, peak_memory = tracemalloc.get_traced_memory()
    tracemalloc.stop()

    print("=== Benchmarking Results ===", flush=True)
    print(
        f"Segment: {length_stats['segment']} ({length_stats['count']} sequences kept, "
        f"median {length_stats['median_bp']:.0f} bp)"
    )
    print(f"Distance Metric: {metric_label}")
    print(f"Distance Time: {t1 - t0:.4f} seconds")
    print(f"Neighbor-Joining Time: {t2 - t1:.4f} seconds")
    print(f"Total Runtime: {t2 - t0:.4f} seconds")
    print(f"Peak Memory Usage: {peak_memory / (1024 * 1024):.4f} MB")
    print("============================", flush=True)

    # 5. Quantify Geography vs. Host clustering with Fitch parsimony
    newick_str = tree.newick()
    geo_fitch = fitch_parsimony_test(newick_str, geo_by_id, n_permutations=args.permutations)
    host_fitch = fitch_parsimony_test(newick_str, host_by_id, n_permutations=args.permutations)

    print("=== Fitch Parsimony Clustering Test ===", flush=True)
    for label, res in (("Geography", geo_fitch), ("Host", host_fitch)):
        print(
            f"{label:<10}: obs={res['observed_transitions']} null_mean={res['null_mean']:.2f} "
            f"(z={res['z_score']:.2f}, p={res['p_value']:.4f}, "
            f"leaves={res['n_leaves']}, states={res['n_states']})"
        )
    print("=======================================", flush=True)

    # 6. Save the tree and visualize results
    if args.save_dir:
        os.makedirs(args.save_dir, exist_ok=True)
        nwk_path = os.path.join(args.save_dir, f"tree_{seg_tag}_n{n}_{file_tag}.nwk")
        with open(nwk_path, "w") as f:
            f.write(newick_str + "\n")
        print(f"Saved Newick tree to {nwk_path}")

    if not args.no_plot:
        host_path, geo_path = None, None
        if args.save_dir:
            host_path = os.path.join(args.save_dir, f"tree_host_{seg_tag}_n{n}_{file_tag}.png")
            geo_path = os.path.join(args.save_dir, f"tree_geo_{seg_tag}_n{n}_{file_tag}.png")

        plot_tree(
            newick_str,
            host_by_id,
            title=f"H5N {args.segment} NJ Tree, {metric_label} (Colored by Host, n={n})",
            legend_title="Host",
            save_path=host_path,
        )
        plot_tree(
            newick_str,
            geo_by_id,
            title=f"H5N {args.segment} NJ Tree, {metric_label} (Colored by Geography, n={n})",
            legend_title="Geography",
            save_path=geo_path,
        )


if __name__ == "__main__":
    main()
