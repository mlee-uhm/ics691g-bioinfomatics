"""Neighbor-Joining tree construction (Saitou and Nei, 1987) and Newick output."""

import numpy as np


class Node:
    """Node for a phylogenetic tree."""

    def __init__(self, name, children=None):
        self.name = name
        # List of (child Node, branch length) pairs; empty for a leaf
        self.children = children or []

    def is_leaf(self):
        """True if the node has no children."""
        return not self.children

    def newick(self, digits=6):
        """Recursively serialize the tree into Newick format."""
        def rec(node):
            if node.is_leaf():
                return node.name
            parts = [f"{rec(c)}:{length:.{digits}f}" for c, length in node.children]
            return "(" + ",".join(parts) + ")"

        return rec(self) + ";"


def _validate(labels, matrix):
    """Validate distance matrix invariants."""
    D = np.array(matrix, dtype=float)
    n = len(labels)

    if n < 2:
        raise ValueError("Needs at least 2 taxa.")
    if len(set(labels)) != n:
        raise ValueError("Labels are not unique.")
    if D.shape != (n, n):
        raise ValueError("Distance matrix must be square and match the labels.")
    if not np.allclose(D, D.T):
        raise ValueError("Distance matrix is not symmetric.")
    if not np.allclose(np.diag(D), 0):
        raise ValueError("Diagonal is not all zeros.")


def neighbor_joining(labels, matrix, clamp_negative=True):
    """
    Build a Neighbor-Joining tree from a symmetric distance matrix in O(N^3) time.

    Args:
        labels: List of unique taxon names.
        matrix: n x n symmetric matrix with 0s on the diagonal.
        clamp_negative: If True, clamps negative branch lengths to 0.0 per standard NJ convention.

    Returns:
        Root Node of the tree.
    """
    # Ensure that the labels and matrix are correct
    _validate(labels, matrix)

    # Create the D matrix
    D = np.array(matrix, dtype=float)
    nodes = [Node(name) for name in labels]
    counter = 0

    # Repeat until there are only two nodes left
    while len(nodes) > 2:
        n = len(nodes)
        r = D.sum(axis=1)  # total distance from each node to all others

        # Compute D* matrix
        D_star = (n - 2) * D - r[:, None] - r[None, :]
        D_star[np.tril_indices(n)] = np.inf  # search the upper triangle only (i < j)

        # Find the indices of the pair with the smallest D* value: these are merged
        i, j = np.unravel_index(np.argmin(D_star), D_star.shape)
        dij = D[i, j]

        # Branch lengths to the new node
        li = 0.5 * dij + (r[i] - r[j]) / (2 * (n - 2))
        lj = dij - li

        # NJ can give a negative branch; move the deficit to the sibling branch
        if clamp_negative:
            if li < 0.0:
                lj = max(0.0, lj + li)
                li = 0.0
            if lj < 0.0:
                li = max(0.0, li + lj)
                lj = 0.0

        # Distances from new node to remaining nodes
        keep = [k for k in range(n) if k not in (i, j)]
        new_row = np.maximum(0.0, 0.5 * (D[i, keep] + D[j, keep] - dij))

        # Reconstruct D with the new node (D')
        m = len(keep)
        D_prime = np.zeros((m + 1, m + 1), dtype=float)
        D_prime[:m, :m] = D[np.ix_(keep, keep)]
        D_prime[m, :m] = new_row
        D_prime[:m, m] = new_row
        D = D_prime

        # Create new node
        u = Node(f"u{counter}", [(nodes[i], li), (nodes[j], lj)])
        counter += 1
        nodes = [nodes[k] for k in keep] + [u]  # new node takes the last row/column of D'

    # Place root in between the last two nodes
    half = max(0.0, D[0, 1] / 2.0)
    # Return the root
    return Node("root", [(nodes[0], half), (nodes[1], half)])