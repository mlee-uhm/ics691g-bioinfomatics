"""Cross-segment tree comparison (Hypothesis 4).

Builds one Neighbor-Joining tree per Influenza A genome segment over the *same* set of
strains and compares the topologies pairwise. Because every tree carries identical leaf
labels (the strain name, not the per-segment accession), Robinson-Foulds distance is
directly interpretable: it measures how much the evolutionary history inferred from, say,
PB2 disagrees with the one inferred from HA for the same isolates.

Two complementary comparisons are reported:

* **Normalized Robinson-Foulds** on the topologies (discrete, ignores branch lengths).
* **Matrix correlation** (Pearson and Spearman on the pairwise distances, the statistic
  behind a Mantel test) on the distance matrices themselves, which is sensitive to
  branch-length structure that RF throws away.
"""

import csv
import os
import re
import time

import numpy as np

import phylo.config as config
from phylo.data_loader import download_h5n_data, load_segment_records
from phylo.edit_distance import edit_distance_matrix
from phylo.kmer_distance import kmer_distance_matrix
from phylo.metrics import fitch_parsimony_test, robinson_foulds
from phylo.neighbor_joining import neighbor_joining

# Default cap on the shared strain set. 1,000 strains keeps the edit-distance path inside a
# six-hour Slurm job (cost grows with the square of this number); raise it for Mash-only runs.
DEFAULT_MAX_STRAINS = 1000

# Characters that terminate or structure a Newick token, plus whitespace
_NEWICK_UNSAFE = re.compile(r"[\s(),:;'\"\[\]]+")


def newick_safe(name):
    """Make a strain name usable as a Newick leaf label."""
    return _NEWICK_UNSAFE.sub("_", str(name).strip()).strip("_")


def load_segment_datasets(
    segments,
    entries,
    api_key=None,
    email=None,
    length_tolerance=config.DEFAULT_LENGTH_TOLERANCE,
    data_dir=None,
    force_download=False,
):
    """Download (if needed) and load one dataset per segment, keyed by strain name.

    Within a segment, when several accessions share a strain name the longest sequence is
    kept, so a partial duplicate deposit cannot displace the full-length record.

    Returns:
        Tuple of (by_segment, stats_by_segment) where by_segment maps
        segment -> {strain: record dict}.
    """
    by_segment, stats_by_segment = {}, {}

    for seg in segments:
        path = config.get_data_path(entries, segment=seg)
        if data_dir:
            path = os.path.join(data_dir, os.path.basename(path))
        if not os.path.exists(path) or force_download:
            download_h5n_data(
                api_key=api_key,
                search_term=config.build_search_term(seg),
                entries=entries,
                output_path=path,
                email=email,
                force=force_download,
            )

        records, stats = load_segment_records(
            path, segment=seg, max_records=entries, length_tolerance=length_tolerance
        )

        # One record per strain; records without a strain name cannot be matched
        kept = {}
        for rec in records:
            strain = rec["strain"]
            if not strain:
                continue
            prev = kept.get(strain)
            if prev is None or len(rec["seq"]) > len(prev["seq"]):
                kept[strain] = rec

        stats["strains"] = len(kept)
        by_segment[seg] = kept
        stats_by_segment[seg] = stats
        print(f"{seg}: {len(kept)} distinct strains usable for cross-segment matching.", flush=True)

    return by_segment, stats_by_segment


def shared_strains(by_segment, segments=None, max_strains=None, seed=42):
    """Return the strain names present in every segment's dataset, as sorted labels.

    Returns:
        Tuple of (strains, labels) where labels are the Newick-safe leaf names, in the
        same order as strains.
    """
    segments = list(segments or by_segment.keys())
    # Intersect the strain names across all segments
    common = None
    for seg in segments:
        names = set(by_segment[seg].keys())
        common = names if common is None else (common & names)
    common = sorted(common or [])

    # Reproducible random subset when the shared set is larger than the cap
    if max_strains is not None and len(common) > max_strains:
        rng = np.random.default_rng(seed)
        idx = np.sort(rng.choice(len(common), size=max_strains, replace=False))
        common = [common[i] for i in idx]

    # Guard against two different strain names collapsing onto the same Newick label
    labels, used = [], set()
    for strain in common:
        base = newick_safe(strain) or "unnamed"
        label, suffix = base, 2
        while label in used:
            label = f"{base}_{suffix}"
            suffix += 1
        used.add(label)
        labels.append(label)

    return common, labels


def build_segment_trees(
    by_segment,
    strains,
    labels,
    segments=None,
    distance="mash",
    k=config.DEFAULT_K_MER_SIZE,
    sketch_size=None,
):
    """Build one NJ tree per segment over the same strains, with identical leaf labels.

    Returns:
        Dict segment -> {newick, D, labels, host_by_label, geo_by_label, accessions,
        median_bp, dist_time, nj_time}.
    """
    segments = list(segments or by_segment.keys())
    trees = {}

    for seg in segments:
        # Same strain order in every segment, so leaf labels line up across trees
        recs = [by_segment[seg][s] for s in strains]
        seqs = [r["seq"] for r in recs]

        t0 = time.perf_counter()
        if distance == "edit":
            D = edit_distance_matrix(seqs, normalize=True)
        else:
            D = kmer_distance_matrix(seqs, k=k, sketch_size=sketch_size)
        t1 = time.perf_counter()
        newick = neighbor_joining(labels, D).newick()
        t2 = time.perf_counter()

        trees[seg] = {
            "newick": newick,
            "D": D,
            "labels": labels,
            "accessions": {lab: r["id"] for lab, r in zip(labels, recs)},
            "host_by_label": {lab: r["host"] for lab, r in zip(labels, recs)},
            "geo_by_label": {lab: r["geo"] for lab, r in zip(labels, recs)},
            "median_bp": float(np.median([len(s) for s in seqs])),
            "dist_time": t1 - t0,
            "nj_time": t2 - t1,
        }
        print(
            f"  {seg}: tree built on {len(labels)} strains "
            f"(median {trees[seg]['median_bp']:.0f} bp, "
            f"distance {t1 - t0:.2f}s, NJ {t2 - t1:.2f}s)",
            flush=True,
        )

    return trees


def _upper_triangle(D):
    """Flatten the pairwise distances above the diagonal into a 1-D array."""
    i, j = np.triu_indices(D.shape[0], k=1)
    return D[i, j]


def _spearman(x, y):
    """Spearman rank correlation without a SciPy dependency (ties averaged)."""
    def rank(v):
        order = np.argsort(v, kind="mergesort")
        ranks = np.empty(len(v), dtype=float)
        ranks[order] = np.arange(len(v), dtype=float)
        # Average the ranks of tied values
        sv = v[order]
        start = 0
        for end in range(1, len(sv) + 1):
            if end == len(sv) or sv[end] != sv[start]:
                if end - start > 1:
                    ranks[order[start:end]] = (start + end - 1) / 2.0
                start = end
        return ranks

    rx, ry = rank(np.asarray(x, dtype=float)), rank(np.asarray(y, dtype=float))
    return _pearson(rx, ry)


def _pearson(x, y):
    """Pearson correlation; NaN if either input is constant."""
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    if x.std() == 0 or y.std() == 0:
        return float("nan")
    return float(np.corrcoef(x, y)[0, 1])


def compare_segment_trees(trees, segments=None):
    """Compare every pair of segment trees by RF distance and distance-matrix correlation.

    Returns:
        Tuple of (rows, matrices) where rows is a list of per-pair dicts and matrices maps
        "normalized_rf" / "pearson" / "spearman" to square numpy arrays in `segments` order.
    """
    segments = list(segments or trees.keys())
    m = len(segments)
    norm_rf = np.zeros((m, m), dtype=float)
    pearson = np.ones((m, m), dtype=float)
    spearman = np.ones((m, m), dtype=float)
    rows = []

    # Each segment's distance matrix as a flat vector, for the correlations
    flat = {seg: _upper_triangle(trees[seg]["D"]) for seg in segments}

    for a in range(m):
        for b in range(a + 1, m):
            seg_a, seg_b = segments[a], segments[b]
            rf = robinson_foulds(trees[seg_a]["newick"], trees[seg_b]["newick"])
            r_p = _pearson(flat[seg_a], flat[seg_b])
            r_s = _spearman(flat[seg_a], flat[seg_b])

            norm_rf[a, b] = norm_rf[b, a] = rf["normalized_rf"]
            pearson[a, b] = pearson[b, a] = r_p
            spearman[a, b] = spearman[b, a] = r_s

            rows.append(
                {
                    "segment_a": seg_a,
                    "segment_b": seg_b,
                    "n_strains": rf["shared_leaves"],
                    "rf": rf["rf"],
                    "max_rf": rf["max_rf"],
                    "normalized_rf": round(rf["normalized_rf"], 6),
                    "pearson_r": round(r_p, 6),
                    "spearman_rho": round(r_s, 6),
                }
            )

    return rows, {"normalized_rf": norm_rf, "pearson": pearson, "spearman": spearman}


def segment_clustering_summary(trees, segments=None, permutations=1000):
    """Per-segment Fitch parsimony tests for host and geography on the shared strain set."""
    segments = list(segments or trees.keys())
    rows = []
    for seg in segments:
        t = trees[seg]
        geo = fitch_parsimony_test(t["newick"], t["geo_by_label"], n_permutations=permutations)
        host = fitch_parsimony_test(t["newick"], t["host_by_label"], n_permutations=permutations)
        rows.append(
            {
                "segment": seg,
                "n_strains": len(t["labels"]),
                "median_bp": round(t["median_bp"], 1),
                "distance_time_sec": round(t["dist_time"], 6),
                "nj_time_sec": round(t["nj_time"], 6),
                "geo_observed": geo["observed_transitions"],
                "geo_null_mean": round(geo["null_mean"], 3),
                "geo_z": round(geo["z_score"], 4),
                "geo_p": round(geo["p_value"], 6),
                "host_observed": host["observed_transitions"],
                "host_null_mean": round(host["null_mean"], 3),
                "host_z": round(host["z_score"], 4),
                "host_p": round(host["p_value"], 6),
            }
        )
    return rows


def metric_tag(distance, k, sketch_size):
    """Short filename/label tag for a distance setting."""
    if distance == "edit":
        return "edit"
    return f"mash_k{k}" + (f"_s{sketch_size}" if sketch_size else "")


def estimate_edit_runtime(n_strains, median_bp, n_segments):
    """Print a rough wall-clock estimate for the edit-distance path and warn if it is long.

    Myers' bit-parallel distance is O(L^2 / 64) per pair with a Python-level loop over one
    sequence, so cost grows with the square of both the strain count and the sequence
    length. The constant below was measured at ~2.9 ms per pair on 2,280 bp sequences.
    """
    ms_per_pair = 2.9 * (median_bp / 2280.0) ** 2
    pairs = n_strains * (n_strains - 1) / 2
    minutes = pairs * ms_per_pair / 1000.0 / 60.0
    total = minutes * n_segments
    print(
        f"\nEdit distance estimate: ~{minutes:.0f} min per segment "
        f"({pairs:,.0f} pairwise alignments at ~{median_bp:.0f} bp), "
        f"~{total:.0f} min for {n_segments} segments.",
        flush=True,
    )
    if total > 240:
        print(
            "  That is over four hours. Lower --max-strains (cost scales with the square of "
            "the strain count) or compare fewer segments, or raise the Slurm --time.",
            flush=True,
        )


def save_segment_trees(trees, segments, strains, labels, tree_dir):
    """Write one Newick file per segment plus the strain/accession table."""
    os.makedirs(tree_dir, exist_ok=True)
    for seg in segments:
        with open(os.path.join(tree_dir, f"tree_{seg.lower()}.nwk"), "w") as f:
            f.write(trees[seg]["newick"] + "\n")
    with open(os.path.join(tree_dir, "shared_strains.txt"), "w") as f:
        for strain, label in zip(strains, labels):
            accessions = " ".join(f"{seg}:{trees[seg]['accessions'][label]}" for seg in segments)
            f.write(f"{label}\t{strain}\t{accessions}\n")
    print(f"Saved {len(segments)} Newick trees and the strain/accession table to {tree_dir}")


def plot_segment_tree_figures(trees, segments, tag, n_strains, save_dir=None):
    """Render one geography-colored tree figure per segment."""
    from phylo.plot_tree import plot_tree

    for seg in segments:
        path = (
            os.path.join(save_dir, f"segment_trees_n{n_strains}_{tag}", f"tree_{seg.lower()}.png")
            if save_dir
            else None
        )
        plot_tree(
            trees[seg]["newick"],
            trees[seg]["geo_by_label"],
            title=f"H5Nx {seg} NJ tree ({tag}, n={n_strains} shared strains)",
            legend_title="Geography",
            save_path=path,
        )


def compare_metrics_per_segment(trees_a, trees_b, segments, label_a="mash", label_b="edit"):
    """Compare the two distance metrics *within* each segment: same leaves, two trees.

    This is the per-segment version of `main.py --compare-edit`, run over the shared strain
    set so every segment is judged on the same isolates.
    """
    rows = []
    print(f"\n=== {label_a} vs. {label_b} within each segment ===")
    print(f"{'Seg':<5}{'RF':>8}{'max_RF':>8}{'norm_RF':>9}{'pearson':>9}{'spearman':>10}{'speedup':>9}")
    for seg in segments:
        a, b = trees_a[seg], trees_b[seg]
        rf = robinson_foulds(a["newick"], b["newick"])
        flat_a, flat_b = _upper_triangle(a["D"]), _upper_triangle(b["D"])
        r_p, r_s = _pearson(flat_a, flat_b), _spearman(flat_a, flat_b)
        speedup = b["dist_time"] / a["dist_time"] if a["dist_time"] > 0 else float("inf")
        rows.append(
            {
                "segment": seg,
                "metric_a": label_a,
                "metric_b": label_b,
                "n_strains": rf["shared_leaves"],
                "rf": rf["rf"],
                "max_rf": rf["max_rf"],
                "normalized_rf": round(rf["normalized_rf"], 6),
                "pearson_r": round(r_p, 6),
                "spearman_rho": round(r_s, 6),
                "dist_time_a_sec": round(a["dist_time"], 6),
                "dist_time_b_sec": round(b["dist_time"], 6),
                "speedup_a_over_b": round(speedup, 2),
            }
        )
        print(
            f"{seg:<5}{rf['rf']:>8}{rf['max_rf']:>8}{rf['normalized_rf']:>9.4f}"
            f"{r_p:>9.4f}{r_s:>10.4f}{speedup:>8.1f}x"
        )
    print("=" * 58)
    print(
        f"Mean normalized RF between {label_a} and {label_b} trees: "
        f"{np.mean([r['normalized_rf'] for r in rows]):.4f}"
    )
    return rows


def strain_overlap_report(by_segment, segments):
    """Print how many strains each segment has, how they overlap pairwise, and how the
    all-segment intersection shrinks as segments are added.

    Returns:
        Tuple of (rows, overlap_matrix, running) where rows is one dict per segment,
        overlap_matrix is the pairwise shared-strain count, and running lists the
        cumulative intersection size after each segment in `segments` order.
    """
    segments = list(segments)
    sets = {seg: set(by_segment[seg].keys()) for seg in segments}
    m = len(segments)

    # Diagonal: strains in the segment; off-diagonal: strains shared by the pair
    overlap = np.zeros((m, m), dtype=int)
    for i, a in enumerate(segments):
        for j, b in enumerate(segments):
            overlap[i, j] = len(sets[a]) if i == j else len(sets[a] & sets[b])

    running, acc = [], None
    for seg in segments:
        acc = sets[seg] if acc is None else (acc & sets[seg])
        running.append(len(acc))

    rows = [
        {"segment": seg, "strains": len(sets[seg]), "cumulative_shared": running[i]}
        for i, seg in enumerate(segments)
    ]

    print_matrix(overlap, segments, "Strains shared by each segment pair", fmt="{:.0f}")
    print("\n=== Shared strains as segments are added ===")
    for i, seg in enumerate(segments):
        print(f"  + {seg:<4} ({len(sets[seg])} strains) -> {running[i]} shared by all so far")
    print("=" * 44)

    return rows, overlap, running


def write_csv(rows, path):
    """Write a list of uniform dicts to CSV, creating the parent directory."""
    os.makedirs(os.path.dirname(path) or ".", exist_ok=True)
    with open(path, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)
    print(f"Saved results to {path}")


def run_segment_comparison(
    segments,
    entries,
    api_key=None,
    email=None,
    length_tolerance=config.DEFAULT_LENGTH_TOLERANCE,
    data_dir=None,
    force_download=False,
    distance="mash",
    k=config.DEFAULT_K_MER_SIZE,
    sketch_size=None,
    max_strains=DEFAULT_MAX_STRAINS,
    min_strains=4,
    seed=42,
    permutations=1000,
    save_dir=None,
    plot=True,
    plot_trees=True,
    count_only=False,
):
    """End-to-end cross-segment comparison: load, match strains, build trees, compare, report.

    Shared by `benchmark.py segments` and `main.py --compare-segments`. Writes CSVs, Newick
    trees and the heatmap figure when `save_dir` is given; always prints the matrices.
    With count_only, it stops after reporting the strain overlap, which is the cheap way to
    check whether a segment set is worth running before paying for the trees.

    Returns:
        Dict with keys segments, strains, labels, trees, pair_rows, matrices, summary_rows.
    """
    from phylo.plot_tree import plot_segment_comparison  # imported here to keep this module headless

    if distance not in ("mash", "edit", "both"):
        raise ValueError("distance must be 'mash', 'edit' or 'both'.")

    segments = list(dict.fromkeys(s.upper() for s in segments))  # de-duplicate, keep order
    if len(segments) < 2:
        raise SystemExit("Need at least two segments to compare; pass e.g. PB2 PB1 HA.")

    # 1. Load each segment and find the strains present in all of them
    by_segment, _ = load_segment_datasets(
        segments,
        entries=entries,
        api_key=api_key,
        email=email,
        length_tolerance=length_tolerance,
        data_dir=data_dir,
        force_download=force_download,
    )

    overlap_rows, overlap, _ = strain_overlap_report(by_segment, segments)

    strains, labels = shared_strains(by_segment, segments, max_strains=max_strains, seed=seed)
    print(f"\n{len(strains)} strains are present in all {len(segments)} segments.", flush=True)

    if count_only:
        if save_dir:
            write_csv(overlap_rows, os.path.join(save_dir, f"segments_overlap_{'-'.join(segments).lower()}.csv"))
        print("Stopping after the strain count (--count-strains); no trees were built.")
        return {
            "segments": segments,
            "strains": strains,
            "labels": labels,
            "overlap_rows": overlap_rows,
            "overlap": overlap,
        }

    # 2. Build and compare trees (once per metric when distance='both')
    if len(strains) < min_strains:
        raise SystemExit(
            f"Only {len(strains)} shared strains found (need >= {min_strains}). "
            "Raise the entry count so each segment's download covers more of the same "
            "isolates, or compare fewer segments."
        )

    n = len(strains)
    seg_tag = "-".join(segments).lower()
    metrics = ("mash", "edit") if distance == "both" else (distance,)

    if "edit" in metrics:
        median_bp = float(
            np.median([len(by_segment[seg][st]["seq"]) for seg in segments for st in strains])
        )
        estimate_edit_runtime(n, median_bp, len(segments))

    results = {}
    for metric in metrics:
        tag = metric_tag(metric, k, sketch_size)
        print(f"\nBuilding one {metric} tree per segment on the shared strain set...", flush=True)
        trees = build_segment_trees(
            by_segment, strains, labels, segments=segments, distance=metric, k=k, sketch_size=sketch_size
        )

        pair_rows, matrices = compare_segment_trees(trees, segments)
        summary_rows = segment_clustering_summary(trees, segments, permutations=permutations)

        print_matrix(
            matrices["normalized_rf"], segments, f"[{tag}] Pairwise normalized Robinson-Foulds distance"
        )
        print_matrix(
            matrices["spearman"], segments, f"[{tag}] Pairwise Spearman correlation of distance matrices"
        )

        print(f"\n=== [{tag}] Per-segment host/geography clustering (shared strains) ===")
        print(
            f"{'Seg':<5}{'n':>6}{'bp':>8}{'geo_obs':>9}{'geo_z':>8}{'geo_p':>9}"
            f"{'host_obs':>10}{'host_z':>8}{'host_p':>9}"
        )
        for r in summary_rows:
            print(
                f"{r['segment']:<5}{r['n_strains']:>6}{r['median_bp']:>8.0f}{r['geo_observed']:>9}"
                f"{r['geo_z']:>8.2f}{r['geo_p']:>9.4f}{r['host_observed']:>10}"
                f"{r['host_z']:>8.2f}{r['host_p']:>9.4f}"
            )
        print("=" * 72)

        # Report the most and least similar segment pairs
        most = max(pair_rows, key=lambda r: r["normalized_rf"])
        least = min(pair_rows, key=lambda r: r["normalized_rf"])
        print(
            f"[{tag}] Mean pairwise normalized RF = "
            f"{np.mean([r['normalized_rf'] for r in pair_rows]):.4f}. "
            f"Most discordant: {most['segment_a']}-{most['segment_b']} ({most['normalized_rf']:.4f}); "
            f"most concordant: {least['segment_a']}-{least['segment_b']} ({least['normalized_rf']:.4f})."
        )

        if save_dir:
            write_csv(pair_rows, os.path.join(save_dir, f"segments_rf_{seg_tag}_n{n}_{tag}.csv"))
            write_csv(summary_rows, os.path.join(save_dir, f"segments_summary_{seg_tag}_n{n}_{tag}.csv"))
            save_segment_trees(
                trees, segments, strains, labels, os.path.join(save_dir, f"segment_trees_n{n}_{tag}")
            )

        if plot:
            plot_segment_comparison(
                segments,
                matrices["normalized_rf"],
                matrices["spearman"],
                title=f"H5Nx cross-segment tree comparison ({n} shared strains, {tag})",
                save_path=(
                    os.path.join(save_dir, f"segments_{seg_tag}_n{n}_{tag}.png") if save_dir else None
                ),
            )
            if plot_trees:
                plot_segment_tree_figures(trees, segments, tag, n, save_dir)

        results[metric] = {
            "tag": tag,
            "trees": trees,
            "pair_rows": pair_rows,
            "matrices": matrices,
            "summary_rows": summary_rows,
        }

    # 3. With both metrics, also compare Mash vs. edit trees within each segment
    metric_rows = None
    if len(metrics) == 2:
        metric_rows = compare_metrics_per_segment(
            results["mash"]["trees"], results["edit"]["trees"], segments,
            label_a=results["mash"]["tag"], label_b=results["edit"]["tag"],
        )
        if save_dir:
            write_csv(metric_rows, os.path.join(save_dir, f"segments_metric_agreement_{seg_tag}_n{n}.csv"))

    primary = results["mash" if "mash" in results else "edit"]

    return {
        "segments": segments,
        "strains": strains,
        "labels": labels,
        "by_metric": results,
        "metric_rows": metric_rows,
        # Back-compatible single-metric view (Mash when both were built)
        "trees": primary["trees"],
        "pair_rows": primary["pair_rows"],
        "matrices": primary["matrices"],
        "summary_rows": primary["summary_rows"],
    }


def print_matrix(matrix, segments, title, fmt="{:.3f}"):
    """Print a labeled square matrix to stdout (also lands in Slurm .out logs)."""
    width = max(6, max(len(s) for s in segments) + 1)
    print(f"\n=== {title} ===")
    print(" " * width + "".join(f"{s:>{width}}" for s in segments))
    for i, seg in enumerate(segments):
        cells = "".join(f"{fmt.format(matrix[i, j]):>{width}}" for j in range(len(segments)))
        print(f"{seg:<{width}}{cells}")
    print("=" * (width * (len(segments) + 1)))
