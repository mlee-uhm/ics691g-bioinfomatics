"""Phylogenetic evaluation metrics: Robinson-Foulds distance and Fitch parsimony."""

from collections import Counter
import random
import statistics


class _Node:
    """Minimal tree node for parsed Newick trees (name + list of children)."""

    __slots__ = ("name", "children")

    def __init__(self, name=None):
        self.name = name
        self.children = []


def parse_newick(newick_str):
    """Iteratively parse a Newick string into a tree of _Node objects."""
    s = newick_str.strip()
    n = len(s)
    root = _Node()
    curr = root
    stack = []  # parents of the node currently being filled in
    i = 0

    while i < n:
        ch = s[i]

        if ch.isspace():
            i += 1
            continue

        # "(" opens a new child; "," starts a sibling; ")" returns to the parent
        if ch == "(":
            child = _Node()
            curr.children.append(child)
            stack.append(curr)
            curr = child
            i += 1
        elif ch == ",":
            if not stack:
                raise ValueError("Malformed Newick string: unexpected ','.")
            sibling = _Node()
            stack[-1].children.append(sibling)
            curr = sibling
            i += 1
        elif ch == ")":
            if not stack:
                raise ValueError("Malformed Newick string: unmatched ')'.")
            curr = stack.pop()
            i += 1
        elif ch == ":":
            # Skip branch length (including negative values and scientific notation)
            i += 1
            while i < n and s[i] not in ",);":
                i += 1
        elif ch == ";":
            break
        elif ch in ("'", '"'):
            # Quoted label: read up to the matching quote
            quote = ch
            i += 1
            start = i
            while i < n and s[i] != quote:
                i += 1
            curr.name = s[start:i]
            i += 1  # Skip closing quote
        else:
            # Unquoted label (leaf name or internal node name)
            start = i
            while i < n and s[i] not in "(),:;":
                i += 1
            label = s[start:i].strip()
            if label:
                curr.name = label

    return root


def _postorder_nodes(root):
    """Return all nodes in iterative post-order (children before parents)."""
    order = []
    stack = [(root, False)]
    while stack:
        node, visited = stack.pop()
        if visited:
            order.append(node)
        else:
            stack.append((node, True))
            for child in reversed(node.children):
                stack.append((child, False))
    return order


def _bit_count(x):
    """Number of set bits (int.bit_count needs Python 3.10+)."""
    return x.bit_count() if hasattr(x, "bit_count") else bin(x).count("1")


def _extract_unrooted_splits(root, leaf_to_bit, full_mask, num_shared):
    """Return canonical non-trivial bipartition bitmasks restricted to shared leaves."""
    masks = {}
    splits = set()

    # Each node's mask is the set of shared leaves below it (one bit per leaf)
    for node in _postorder_nodes(root):
        if not node.children:
            bit = leaf_to_bit.get(node.name)
            m = (1 << bit) if bit is not None else 0
        else:
            m = 0
            for child in node.children:
                m |= masks[id(child)]
        masks[id(node)] = m

        # Keep only non-trivial bipartitions (both sides have >= 2 shared leaves)
        cnt = _bit_count(m)
        if 1 < cnt < num_shared - 1:
            # A split and its complement are the same bipartition: store the side without leaf 0
            canonical = (full_mask ^ m) if (m & 1) else m
            splits.add(canonical)

    return splits


def robinson_foulds(newick_a, newick_b):
    """Compute unrooted Robinson-Foulds distance between two Newick trees.

    Returns a dict with keys: rf, max_rf, normalized_rf, shared_leaves.
    """
    root_a = parse_newick(newick_a)
    root_b = parse_newick(newick_b)

    leaves_a = {node.name for node in _postorder_nodes(root_a) if not node.children and node.name}
    leaves_b = {node.name for node in _postorder_nodes(root_b) if not node.children and node.name}
    shared = sorted(leaves_a & leaves_b)
    m = len(shared)

    # Trees with fewer than 4 leaves have no non-trivial splits
    if m < 4:
        return {
            "rf": 0,
            "max_rf": 0,
            "normalized_rf": 0.0,
            "shared_leaves": m,
        }

    leaf_to_bit = {name: idx for idx, name in enumerate(shared)}
    full_mask = (1 << m) - 1

    splits_a = _extract_unrooted_splits(root_a, leaf_to_bit, full_mask, m)
    splits_b = _extract_unrooted_splits(root_b, leaf_to_bit, full_mask, m)

    # RF = number of splits found in only one of the two trees
    rf = len(splits_a ^ splits_b)
    max_rf = len(splits_a) + len(splits_b)
    normalized_rf = (rf / max_rf) if max_rf > 0 else 0.0

    return {
        "rf": rf,
        "max_rf": max_rf,
        "normalized_rf": normalized_rf,
        "shared_leaves": m,
    }


def _compile_active_topology(root, valid_leaf_ids):
    """Prune unlabeled leaves and compile the tree into fast integer post-order arrays.

    Returns (leaf_names, binary_ops, trifurcation_ops, poly_ops, total_nodes).
    """
    # Map original node id -> compressed node index (or None if subtree has no labeled leaves)
    node_idx = {}
    leaf_names = []
    # Operations stored as (parent_idx, child_indices_tuple) in strict post-order
    ops = []
    next_idx = 0

    for node in _postorder_nodes(root):
        if not node.children:
            if node.name in valid_leaf_ids:
                idx = next_idx
                next_idx += 1
                node_idx[id(node)] = idx
                leaf_names.append((idx, node.name))
            else:
                node_idx[id(node)] = None
        else:
            active_children = [
                node_idx[id(c)] for c in node.children if node_idx[id(c)] is not None
            ]
            if not active_children:
                node_idx[id(node)] = None
            elif len(active_children) == 1:
                # Collapse unary path
                node_idx[id(node)] = active_children[0]
            else:
                idx = next_idx
                next_idx += 1
                node_idx[id(node)] = idx
                ops.append((idx, tuple(active_children)))

    return leaf_names, ops, next_idx


def _fitch_score(masks, ops):
    """Evaluate exact Fitch parsimony transitions using bitmask operations."""
    # masks[i] is the set of possible states at node i (one bit per state);
    # an empty intersection of children means one state change is needed
    steps = 0
    for parent, children in ops:
        k = len(children)
        if k == 2:
            # Binary node (the common case)
            ma = masks[children[0]]
            mb = masks[children[1]]
            inter = ma & mb
            if inter:
                masks[parent] = inter
            else:
                masks[parent] = ma | mb
                steps += 1
        elif k == 3:
            # Three children (NJ root or a trifurcation)
            ma = masks[children[0]]
            mb = masks[children[1]]
            mc = masks[children[2]]
            all3 = ma & mb & mc
            if all3:
                masks[parent] = all3
            else:
                any2 = (ma & mb) | (ma & mc) | (mb & mc)
                if any2:
                    masks[parent] = any2
                    steps += 1
                else:
                    masks[parent] = ma | mb | mc
                    steps += 2
        else:
            # General Fitch rule for multifurcations (degree > 3)
            counts = Counter()
            for c in children:
                m = masks[c]
                while m:
                    lsb = m & -m
                    counts[lsb] += 1
                    m ^= lsb
            max_freq = max(counts.values())
            best_mask = 0
            for bit, freq in counts.items():
                if freq == max_freq:
                    best_mask |= bit
            masks[parent] = best_mask
            steps += k - max_freq
    return steps


def fitch_parsimony_test(
    newick_str,
    trait_by_id,
    n_permutations=1000,
    seed=42,
    ignore_values=("", "unknown", "n/a", "none"),
):
    """Run Fitch parsimony with a Maddison-Slatkin tip-shuffling permutation test.

    A strongly negative z-score and small p-value indicate significantly fewer
    trait transitions than expected by chance (strong phylogenetic clustering).
    """
    ignore_set = {v.lower() for v in ignore_values}
    clean_traits = {}
    for seq_id, val in trait_by_id.items():
        if val is None:
            continue
        sval = str(val).strip()
        low = sval.lower()
        # Skip missing metadata, including the loader's "Unknown_Host"/"Unknown_Region"
        # placeholders, so unknowns are never scored as a real trait state
        if low in ignore_set or low.startswith("unknown"):
            continue
        clean_traits[seq_id] = sval

    # Compile the tree once so each permutation only re-scores leaf states
    root = parse_newick(newick_str)
    leaf_entries, ops, total_nodes = _compile_active_topology(root, clean_traits)

    if len(leaf_entries) < 2 or not ops:
        return {
            "observed_transitions": 0,
            "null_mean": 0.0,
            "null_std": 0.0,
            "z_score": 0.0,
            "p_value": 1.0,
            "n_leaves": len(leaf_entries),
            "n_states": 0,
        }

    unique_states = sorted({clean_traits[name] for _, name in leaf_entries})
    state_to_bit = {state: (1 << idx) for idx, state in enumerate(unique_states)}

    leaf_indices = [idx for idx, _ in leaf_entries]
    observed_leaf_masks = [state_to_bit[clean_traits[name]] for _, name in leaf_entries]

    # Score the real tip states
    masks = [0] * total_nodes
    for idx, bit in zip(leaf_indices, observed_leaf_masks):
        masks[idx] = bit
    observed = _fitch_score(masks, ops)

    if len(unique_states) < 2 or n_permutations <= 0:
        return {
            "observed_transitions": observed,
            "null_mean": float(observed),
            "null_std": 0.0,
            "z_score": 0.0,
            "p_value": 1.0,
            "n_leaves": len(leaf_entries),
            "n_states": len(unique_states),
        }

    # Null distribution: shuffle states across tips, keeping the tree fixed
    rng = random.Random(seed)
    perm_masks = list(observed_leaf_masks)
    null_scores = []

    for _ in range(n_permutations):
        rng.shuffle(perm_masks)
        for idx, bit in zip(leaf_indices, perm_masks):
            masks[idx] = bit
        null_scores.append(_fitch_score(masks, ops))

    null_mean = statistics.mean(null_scores)
    null_std = statistics.stdev(null_scores) if len(null_scores) > 1 else 0.0
    z_score = ((observed - null_mean) / null_std) if null_std > 0 else 0.0
    # One-sided p-value with +1 correction (observed counts as one permutation)
    p_value = (sum(1 for s in null_scores if s <= observed) + 1) / (n_permutations + 1)

    return {
        "observed_transitions": observed,
        "null_mean": null_mean,
        "null_std": null_std,
        "z_score": z_score,
        "p_value": p_value,
        "n_leaves": len(leaf_entries),
        "n_states": len(unique_states),
    }