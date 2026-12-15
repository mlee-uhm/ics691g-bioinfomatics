import argparse
import os
import time
import tracemalloc

import phylo.config as config
from phylo.benchmark import compare_mash_vs_edit
from phylo.data_loader import download_h5n_data, load_genbank
from phylo.kmer_distance import kmer_distance_matrix
from phylo.metrics import fitch_parsimony_test
from phylo.neighbor_joining import neighbor_joining
from phylo.plot_tree import plot_tree


def parse_args():
    parser = argparse.ArgumentParser(
        description="Download H5N sequences, construct a k-mer Neighbor-Joining tree, and benchmark performance."
    )
    parser.add_argument(
        "--api-key",
        type=str,
        default=config.NCBI_API_KEY,
        help="NCBI API key (or set NCBI_API_KEY env var). Required only when downloading.",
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
        help=f"Number of sequences to fetch/load (default: {config.DEFAULT_ENTRIES}).",
    )
    parser.add_argument(
        "--k",
        type=int,
        default=config.DEFAULT_K_MER_SIZE,
        help=f"k-mer size for Mash distance (default: {config.DEFAULT_K_MER_SIZE}).",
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
        "--compare-edit",
        action="store_true",
        help="Benchmark Mash distance vs. Edit distance and compute Robinson-Foulds similarity.",
    )
    parser.add_argument(
        "--permutations",
        type=int,
        default=1000,
        help="Number of permutations for Fitch parsimony trait clustering tests (default: 1000).",
    )
    return parser.parse_args()


def main():
    args = parse_args()
    data_file = args.data_file or config.get_data_path(args.entries, segment=args.segment)
    seg_tag = args.segment.lower()

    # 1. Download data if missing or if --force-download was requested
    if not os.path.exists(data_file) or args.force_download:
        if not args.api_key:
            raise SystemExit(
                "Error: --api-key (or the NCBI_API_KEY environment variable) is required to download from NCBI."
            )
        search_term = config.build_search_term(args.segment)
        download_h5n_data(
            api_key=args.api_key,
            search_term=search_term,
            entries=args.entries,
            output_path=data_file,
            force=args.force_download,
        )

    # 2. Load and filter homologous sequences for the selected segment
    ids, seqs, host_by_id, geo_by_id, length_stats = load_genbank(
        data_file,
        segment=args.segment,
        max_records=args.entries,
        length_tolerance=args.tolerance,
    )

    # 3. Optional Mash vs. Edit Distance benchmark mode
    if args.compare_edit:
        print(f"Running Mash (k={args.k}) vs. Edit Distance comparison on {len(ids)} sequences...", flush=True)
        mash_res, edit_res, _ = compare_mash_vs_edit(
            sequences=seqs,
            seq_ids=ids,
            host_by_id=host_by_id,
            geo_by_id=geo_by_id,
            mash_fn=kmer_distance_matrix,
            nj_fn=neighbor_joining,
            k=args.k,
            permutations=args.permutations,
        )

        if not args.no_plot:
            mash_path, edit_path = None, None
            if args.save_dir:
                os.makedirs(args.save_dir, exist_ok=True)
                mash_path = os.path.join(args.save_dir, f"tree_mash_{seg_tag}_n{args.entries}_k{args.k}.png")
                edit_path = os.path.join(args.save_dir, f"tree_edit_{seg_tag}_n{args.entries}.png")

            plot_tree(
                mash_res["newick"],
                geo_by_id,
                title=f"H5N {args.segment} Mash Tree (k={args.k}, n={len(ids)})",
                legend_title="Geography",
                save_path=mash_path,
            )
            plot_tree(
                edit_res["newick"],
                geo_by_id,
                title=f"H5N {args.segment} Edit Distance Tree (n={len(ids)})",
                legend_title="Geography",
                save_path=edit_path,
            )
        return

    # 4. Benchmark Mash distance matrix + Neighbor-Joining
    print("Starting memory and time tracking...", flush=True)
    tracemalloc.start()
    t0 = time.perf_counter()

    D = kmer_distance_matrix(seqs, k=args.k)
    t1 = time.perf_counter()
    print(f"Mash distance finished in {t1 - t0:.2f}s. Starting Neighbor-Joining...", flush=True)

    tree = neighbor_joining(ids, D)
    t2 = time.perf_counter()

    _, peak_memory = tracemalloc.get_traced_memory()
    tracemalloc.stop()

    dist_time = t1 - t0
    nj_time = t2 - t1
    total_time = t2 - t0
    memory_mb = peak_memory / (1024 * 1024)

    print("=== Preliminary Benchmarking Results ===", flush=True)
    print(
        f"Segment: {length_stats['segment']} ({length_stats['count']} sequences kept, "
        f"median {length_stats['median_bp']:.0f} bp)"
    )
    print(f"k-mer Size: {args.k}")
    print(f"Mash Distance Time: {dist_time:.4f} seconds")
    print(f"Neighbor-Joining Time: {nj_time:.4f} seconds")
    print(f"Total Runtime: {total_time:.4f} seconds")
    print(f"Peak Memory Usage: {memory_mb:.4f} MB")
    print("========================================", flush=True)

    # 5. Quantify Geography vs. Host clustering with Fitch parsimony
    newick_str = tree.newick()
    geo_fitch = fitch_parsimony_test(newick_str, geo_by_id, n_permutations=args.permutations)
    host_fitch = fitch_parsimony_test(newick_str, host_by_id, n_permutations=args.permutations)

    print("=== Fitch Parsimony Clustering Test ===", flush=True)
    print(
        f"Geography : obs={geo_fitch['observed_transitions']} "
        f"(z={geo_fitch['z_score']:.2f}, p={geo_fitch['p_value']:.4f})"
    )
    print(
        f"Host      : obs={host_fitch['observed_transitions']} "
        f"(z={host_fitch['z_score']:.2f}, p={host_fitch['p_value']:.4f})"
    )
    print("=======================================", flush=True)

    # 6. Visualize results
    if not args.no_plot:
        host_path, geo_path = None, None
        if args.save_dir:
            os.makedirs(args.save_dir, exist_ok=True)
            host_path = os.path.join(args.save_dir, f"tree_host_{seg_tag}_n{args.entries}_k{args.k}.png")
            geo_path = os.path.join(args.save_dir, f"tree_geo_{seg_tag}_n{args.entries}_k{args.k}.png")

        plot_tree(
            newick_str,
            host_by_id,
            title=f"H5N {args.segment} Neighbor-Joining Tree (Colored by Host, n={len(ids)})",
            legend_title="Host",
            save_path=host_path,
        )
        plot_tree(
            newick_str,
            geo_by_id,
            title=f"H5N {args.segment} Neighbor-Joining Tree (Colored by Geography, n={len(ids)})",
            legend_title="Geography",
            save_path=geo_path,
        )


if __name__ == "__main__":
    main()