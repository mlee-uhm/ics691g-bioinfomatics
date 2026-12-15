import io
import numpy as np
from Bio import Phylo


def _extract_unrooted_splits(tree, leaf_subset):
    """Extract canonical non-trivial unrooted bipartitions restricted to leaf_subset."""
    splits = set()
    n_total = len(leaf_subset)
    # Unrooted trees with fewer than 4 leaves have no internal branches (0 non-trivial splits)
    if n_total < 4:
        return splits

    def dfs(clade):
        # Base case: return a single-element set if this tip belongs to the shared leaf subset
        if clade.is_terminal():
            return {clade.name} if clade.name in leaf_subset else set()

        # Collect all shared descendant leaves under this internal clade
        desc = set()
        for child in clade.clades:
            desc |= dfs(child)

        k = len(desc)
        # Keep only non-trivial splits where both sides of the branch have at least 2 leaves
        if 2 <= k <= n_total - 2:
            other = leaf_subset - desc
            # Canonicalize the unrooted bipartition by storing the smaller side (or
            # lexicographically smaller side on ties) so root placement does not matter
            if k < len(other) or (k == len(other) and min(desc) < min(other)):
                splits.add(frozenset(desc))
            else:
                splits.add(frozenset(other))
        return desc

    dfs(tree.root)
    return splits


def robinson_foulds(newick_a, newick_b):
    """
    Compute raw and normalized unrooted Robinson-Foulds (RF) distance between two Newick trees.
    Normalized RF = 0.0 means identical topology; 1.0 means zero shared non-trivial clades.
    """
    tree_a = Phylo.read(io.StringIO(newick_a), "newick")
    tree_b = Phylo.read(io.StringIO(newick_b), "newick")

    # Restrict comparison to leaves present in both trees so extra/missing taxa don't break RF
    leaves_a = {t.name for t in tree_a.get_terminals() if t.name}
    leaves_b = {t.name for t in tree_b.get_terminals() if t.name}
    shared = leaves_a & leaves_b

    if len(shared) < 4:
        raise ValueError(f"Trees share only {len(shared)} leaves; need at least 4 for RF distance.")

    splits_a = _extract_unrooted_splits(tree_a, shared)
    splits_b = _extract_unrooted_splits(tree_b, shared)

    # Symmetric difference (^) counts splits present in one tree but absent from the other
    rf = len(splits_a ^ splits_b)
    # Using len(splits_a) + len(splits_b) handles both bifurcating and multifurcating trees
    max_rf = len(splits_a) + len(splits_b)
    norm_rf = rf / max_rf if max_rf > 0 else 0.0

    return {
        "shared_leaves": len(shared),
        "rf": rf,
        "max_rf": max_rf,
        "normalized_rf": norm_rf,
    }


def fitch_parsimony_test(
    newick_str,
    label_map,
    n_permutations=1000,
    seed=42,
    unknown_prefix="Unknown",
):
    """
    Quantify metadata (host/geography) clade clustering using Fitch's parsimony score
    and a Monte Carlo permutation test (Maddison-Slatkin test).

    Lower observed transitions relative to the permuted null distribution indicate
    stronger phylogenetic clustering of the trait.
    """
    tree = Phylo.read(io.StringIO(newick_str), "newick")

    # Flatten the tree into post-order index tables so children always appear before
    # their parents—avoiding Python recursion overhead across 1,000+ permutations
    nodes = []
    children_map = []
    leaf_ids = []
    leaf_names = []

    def index_tree(clade):
        child_indices = [index_tree(c) for c in clade.clades]
        idx = len(nodes)
        nodes.append(clade)
        children_map.append(child_indices)
        if not child_indices:
            leaf_ids.append(idx)
            leaf_names.append(clade.name)
        return idx

    index_tree(tree.root)

    # Separate leaves with known metadata from "Unknown_*" leaves
    known_indices = []
    known_labels = []
    for node_idx, name in zip(leaf_ids, leaf_names):
        lbl = label_map.get(name, f"{unknown_prefix}_Missing")
        if not lbl.startswith(unknown_prefix):
            known_indices.append(node_idx)
            known_labels.append(lbl)

    # If fewer than 2 distinct categories exist, zero transitions are ever needed
    categories = sorted(set(known_labels))
    if len(categories) < 2:
        return {
            "n_known_leaves": len(known_indices),
            "n_categories": len(categories),
            "observed_transitions": 0,
            "null_mean": 0.0,
            "null_std": 0.0,
            "z_score": 0.0,
            "p_value": 1.0,
        }

    # Encode each category as a distinct power-of-2 bit (e.g., 1, 2, 4, 8...)
    cat_to_bit = {cat: (1 << i) for i, cat in enumerate(categories)}
    # Bitmask with all category bits set to 1 (acts as an "any state" wildcard)
    all_bits = (1 << len(categories)) - 1
    n_nodes = len(nodes)
    # Use dtype=object so Python big-ints support >64 categories without 64-bit overflow
    known_bits = np.array([cat_to_bit[lbl] for lbl in known_labels], dtype=object)

    def count_transitions(bit_assignment):
        # Initialize every node to all_bits; "Unknown" leaves remain all_bits so they
        # match any neighbor without forcing artificial evolutionary transitions
        masks = [all_bits] * n_nodes
        for idx, bit in zip(known_indices, bit_assignment):
            masks[idx] = int(bit)

        transitions = 0
        # Walk bottom-up in post-order (children are guaranteed to be computed before parents)
        for idx, ch_list in enumerate(children_map):
            if not ch_list:
                continue  # Skip leaf nodes
            cur = masks[ch_list[0]]
            for c in ch_list[1:]:
                # Bitwise AND (&) = set intersection; bitwise OR (|) = set union
                inter = cur & masks[c]
                if inter:
                    cur = inter
                else:
                    cur = cur | masks[c]
                    transitions += 1
            masks[idx] = cur
        return transitions

    # Score the actual observed trait distribution on the tree
    observed = count_transitions(known_bits)

    # Build the null distribution by randomly shuffling known labels across known leaves
    rng = np.random.default_rng(seed)
    null_scores = np.empty(n_permutations, dtype=float)
    perm = known_bits.copy()
    for p in range(n_permutations):
        rng.shuffle(perm)
        null_scores[p] = count_transitions(perm)

    # Compute standardized effect size (z-score) and bounded Monte Carlo p-value
    null_mean = float(null_scores.mean())
    null_std = float(null_scores.std(ddof=1)) if n_permutations > 1 else 0.0
    z_score = (observed - null_mean) / null_std if null_std > 0 else 0.0
    p_value = float((np.sum(null_scores <= observed) + 1) / (n_permutations + 1))

    return {
        "n_known_leaves": len(known_indices),
        "n_categories": len(categories),
        "observed_transitions": int(observed),
        "null_mean": null_mean,
        "null_std": null_std,
        "z_score": float(z_score),
        "p_value": p_value,
    }