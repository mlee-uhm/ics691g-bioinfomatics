import numpy as np


class Node:
    """Node for a phylogenetic tree."""

    def __init__(self, name, children=None):
        self.name = name
        self.children = children or []

    def is_leaf(self):
        return not self.children

    def newick(self, digits=5):
        """Recursively serialize the tree into Newick format."""
        def rec(node):
            if node.is_leaf():
                return node.name
            parts = [f"{rec(c)}:{length:.{digits}f}" for c, length in node.children]
            return "(" + ",".join(parts) + ")"

        return rec(self) + ";"


def _validate(labels, matrix):
    """Validate distance matrix invariants."""
    D = np.array(matrix, float)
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


def neighbor_joining(labels, matrix):
    """
    Build a neighbor-joining tree from a symmetric distance matrix.

    Args:
        labels: List of unique taxon names.
        matrix: n x n symmetric matrix with 0s on the diagonal.

    Returns:
        Root Node of the tree.
    """
    _validate(labels, matrix)

    D = np.array(matrix, dtype=float)
    nodes = [Node(name) for name in labels]
    counter = 0

    while len(nodes) > 2:
        n = len(nodes)
        r = D.sum(axis=1)

        # Compute Q-matrix (D*)
        D_star = (n - 2) * D - r[:, None] - r[None, :]
        D_star[np.tril_indices(n)] = np.inf

        i, j = np.unravel_index(np.argmin(D_star), D_star.shape)
        dij = D[i, j]

        # Branch lengths to the new node
        li = 0.5 * dij + (r[i] - r[j]) / (2 * (n - 2))
        lj = dij - li

        # Distances from new node to remaining nodes
        keep = [k for k in range(n) if k not in (i, j)]
        new_row = 0.5 * (D[i, keep] + D[j, keep] - dij)

        m = len(keep)
        D_next = np.zeros((m + 1, m + 1))
        D_next[:m, :m] = D[np.ix_(keep, keep)]
        D_next[m, :m] = new_row
        D_next[:m, m] = new_row
        D = D_next

        u = Node(f"u{counter}", [(nodes[i], li), (nodes[j], lj)])
        counter += 1
        nodes = [nodes[k] for k in keep] + [u]

    half = D[0, 1] / 2
    return Node("root", [(nodes[0], half), (nodes[1], half)])