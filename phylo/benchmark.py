"""Side-by-side Mash vs. edit-distance tree benchmark used by main.py --compare-edit."""

import time
import tracemalloc
from phylo.edit_distance import edit_distance_matrix
from phylo.metrics import robinson_foulds, fitch_parsimony_test


def run_distance_pipeline(name, dist_fn, sequences, seq_ids, nj_fn):
    """Run a distance function + Neighbor-Joining and capture runtime & peak memory."""
    # tracemalloc records peak Python memory across both steps
    tracemalloc.start()

    t0 = time.perf_counter()
    dist_matrix = dist_fn(sequences)
    t_dist = time.perf_counter() - t0

    t1 = time.perf_counter()
    tree = nj_fn(seq_ids, dist_matrix)
    t_nj = time.perf_counter() - t1

    _, peak_bytes = tracemalloc.get_traced_memory()
    tracemalloc.stop()

    return {
        "name": name,
        "tree": tree,
        "newick": tree.newick(),
        "dist_time": t_dist,
        "nj_time": t_nj,
        "total_time": t_dist + t_nj,
        "peak_mb": peak_bytes / (1024 * 1024),
    }


def compare_mash_vs_edit(
    sequences, 
    seq_ids, 
    host_by_id, 
    geo_by_id, 
    mash_fn, 
    nj_fn, 
    k=11, 
    sketch_size=None, 
    permutations=1000
):
    """Run Mash and edit-distance NJ pipelines on the same sequences and compare speed and topology."""
    mash_label = f"Mash (k={k})" if sketch_size is None else f"Mash (k={k},s={sketch_size})"
    mash_res = run_distance_pipeline(
        mash_label,
        lambda seqs: mash_fn(seqs, k=k, sketch_size=sketch_size),
        sequences,
        seq_ids,
        nj_fn,
    )
    edit_res = run_distance_pipeline(
        "Edit Distance",
        lambda seqs: edit_distance_matrix(seqs, normalize=True),
        sequences,
        seq_ids,
        nj_fn,
    )

    # Topology agreement and how much faster Mash builds its distance matrix
    rf = robinson_foulds(mash_res["newick"], edit_res["newick"])
    speedup = edit_res["dist_time"] / mash_res["dist_time"] if mash_res["dist_time"] > 0 else float("inf")

    print("\n=== Mash vs. Edit Distance Comparison ===")
    print(f"{'Method':<20} {'Dist (s)':>10} {'NJ (s)':>10} {'Total (s)':>10} {'Peak MB':>10}")
    for res in (mash_res, edit_res):
        print(
            f"{res['name']:<20} {res['dist_time']:>10.4f} {res['nj_time']:>10.4f} "
            f"{res['total_time']:>10.4f} {res['peak_mb']:>10.2f}"
        )
    print(f"Distance Matrix Speedup (Mash vs Edit): {speedup:.2f}x")
    print(
        f"Topology Similarity (Robinson-Foulds): RF={rf['rf']}/{rf['max_rf']} "
        f"(normalized RF={rf['normalized_rf']:.4f}, shared_leaves={rf['shared_leaves']})"
    )

    # Clustering test on each tree: fewer host/geography changes than chance = clustering
    for res in (mash_res, edit_res):
        host_f = fitch_parsimony_test(res["newick"], host_by_id, n_permutations=permutations)
        geo_f = fitch_parsimony_test(res["newick"], geo_by_id, n_permutations=permutations)
        print(
            f"{res['name']} Fitch -> "
            f"Geo: obs={geo_f['observed_transitions']} (z={geo_f['z_score']:.2f}, p={geo_f['p_value']:.4f}) | "
            f"Host: obs={host_f['observed_transitions']} (z={host_f['z_score']:.2f}, p={host_f['p_value']:.4f})"
        )
    print("=========================================\n")

    return mash_res, edit_res, rf