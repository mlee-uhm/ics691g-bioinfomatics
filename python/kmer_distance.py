import numpy as np
from scipy import sparse


def kmer_distance_matrix(seqs, k=11):
    """
    Compute a pairwise Mash distance matrix directly from raw (unaligned) sequences.

    Each sequence becomes the set of its distinct k-mers. The Jaccard index
    J = |A & B| / |A | B| is converted to an estimated substitutions-per-site
    distance: D = -ln(2J / (1 + J)) / k (Ondov et al. 2016).
    """
    if not 1 <= k <= 31:
        raise ValueError("k must be between 1 and 31.")

    lookup = np.full(256, -1, dtype=np.int64)
    for code, base in enumerate("ACGT"):
        lookup[ord(base)] = code
    powers = 4 ** np.arange(k - 1, -1, -1, dtype=np.int64)

    rows, codes = [], []
    for r, s in enumerate(seqs):
        a = lookup[np.frombuffer(s.upper().encode(), dtype=np.uint8)]
        if len(a) < k:
            raise ValueError(f"Sequence {r} is shorter than k={k}.")
        windows = np.lib.stride_tricks.sliding_window_view(a, k)
        kmers = np.unique(windows[(windows >= 0).all(axis=1)] @ powers)
        if len(kmers) == 0:
            raise ValueError(f"Sequence {r} has no k-mers made only of A/C/G/T.")
        rows.append(np.full(len(kmers), r))
        codes.append(kmers)

    rows, codes = np.concatenate(rows), np.concatenate(codes)
    _, cols = np.unique(codes, return_inverse=True)
    n = len(seqs)

    X = sparse.csr_matrix(
        (np.ones(len(rows), dtype=np.float32), (rows, cols)),
        shape=(n, cols.max() + 1),
    )
    shared = (X @ X.T).toarray()
    sizes = np.asarray(X.sum(axis=1)).ravel()
    J = shared / (sizes[:, None] + sizes[None, :] - shared)

    if (J[~np.eye(n, dtype=bool)] == 0).any():
        raise ValueError("Some pairs share no k-mers; try a smaller k.")

    D = -np.log(2 * J / (1 + J)) / k
    np.fill_diagonal(D, 0.0)
    return D