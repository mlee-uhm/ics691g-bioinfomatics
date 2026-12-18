"""Alignment-free Mash distance from k-mer sets (exact Jaccard or MinHash sketches)."""

import warnings
import numpy as np
from scipy import sparse

# Padding value for sketches of sequences with fewer than `sketch_size` distinct k-mers
_PAD = np.iinfo(np.uint64).max


def _encode_kmers(seqs, k):
    """Return a list of sorted, unique uint64 k-mer codes (2 bits per base) for each sequence."""
    if not 1 <= k <= 31:
        raise ValueError("k must be between 1 and 31.")

    # Base-4 encoding: A=0, C=1, G=2, T=3; everything else (N, IUPAC codes) = -1
    lookup = np.full(256, -1, dtype=np.int8)
    for code, base in enumerate("ACGT"):
        lookup[ord(base)] = code
    # Place values for each position of the k-mer (4^(k-1), ..., 4, 1)
    powers = np.uint64(1) << (np.uint64(2) * np.arange(k - 1, -1, -1, dtype=np.uint64))

    kmer_sets = []
    for r, s in enumerate(seqs):
        arr = lookup[np.frombuffer(str(s).upper().encode("ascii", errors="ignore"), dtype=np.uint8)]
        if len(arr) < k:
            raise ValueError(f"Sequence {r} is shorter than k={k}.")
        # Sliding window over the sequence; drop any window containing a non-ACGT base
        windows = np.lib.stride_tricks.sliding_window_view(arr, k)
        valid = windows[(windows >= 0).all(axis=1)]
        if len(valid) == 0:
            raise ValueError(f"Sequence {r} has no k-mers made only of A/C/G/T.")
        # Base-4 digits -> one integer per k-mer, then keep the distinct set
        kmer_sets.append(np.unique(valid.astype(np.uint64) @ powers))
    return kmer_sets


def _hash64(x):
    """SplitMix64 finalizer: a fast, well-mixed 64-bit hash for MinHash ordering."""
    with np.errstate(over="ignore"):
        z = x.astype(np.uint64) + np.uint64(0x9E3779B97F4A7C15)
        z = (z ^ (z >> np.uint64(30))) * np.uint64(0xBF58476D1CE4E5B9)
        z = (z ^ (z >> np.uint64(27))) * np.uint64(0x94D049BB133111EB)
        return z ^ (z >> np.uint64(31))


def _exact_jaccard(kmer_sets):
    """Exact pairwise Jaccard similarity using a sparse (sequence x k-mer) incidence matrix."""
    n = len(kmer_sets)
    rows = np.concatenate([np.full(len(km), r, dtype=np.int32) for r, km in enumerate(kmer_sets)])
    codes = np.concatenate(kmer_sets)
    # Re-index k-mer codes to 0..M-1 so they can be used as sparse column indices
    _, cols = np.unique(codes, return_inverse=True)

    X = sparse.csr_matrix(
        (np.ones(len(rows), dtype=np.float64), (rows, cols)),
        shape=(n, int(cols.max()) + 1),
    )
    shared = (X @ X.T).toarray()  # |A & B|
    sizes = np.asarray(X.sum(axis=1)).ravel()  # |A|
    return shared / (sizes[:, None] + sizes[None, :] - shared)  # |A & B| / |A | B|


def _minhash_jaccard(kmer_sets, sketch_size):
    """
    Estimate pairwise Jaccard similarity from bottom-s MinHash sketches (Ondov et al., 2016).

    Each sequence keeps only its `sketch_size` smallest k-mer hashes. For a pair (A, B),
    the s smallest distinct hashes of S(A) | S(B) form a sketch of A | B, and the estimate is
    the fraction of that union sketch present in both S(A) and S(B).
    """
    n = len(kmer_sets)
    s = int(sketch_size)
    if s < 1:
        raise ValueError("sketch_size must be a positive integer.")

    # Build an (n, s) matrix of sorted sketches, padded when a sequence has < s k-mers
    S = np.full((n, s), _PAD, dtype=np.uint64)
    for r, km in enumerate(kmer_sets):
        h = np.sort(_hash64(km))[:s]
        S[r, : len(h)] = h

    # Compare sketch i against all later sketches in one vectorized step
    J = np.eye(n, dtype=np.float64)
    for i in range(n - 1):
        others = S[i + 1 :]
        # Merge sketch i with every later sketch at once: (m, 2s) sorted rows
        merged = np.sort(np.concatenate([np.broadcast_to(S[i], others.shape), others], axis=1), axis=1)
        real = merged != _PAD
        # A hash in both sketches appears twice in a row (a single sketch has no duplicates)
        dup_next = np.zeros_like(real)
        dup_next[:, :-1] = (merged[:, 1:] == merged[:, :-1]) & real[:, :-1]
        # Mark the first occurrence of each distinct hash in the merged row
        first = real.copy()
        first[:, 1:] &= merged[:, 1:] != merged[:, :-1]
        # Keep only the first s distinct values of the union (the union sketch)
        in_union_sketch = first & (np.cumsum(first, axis=1) <= s)
        union_size = in_union_sketch.sum(axis=1)
        shared = (in_union_sketch & dup_next).sum(axis=1)
        est = np.divide(shared, union_size, out=np.zeros(len(others)), where=union_size > 0)
        J[i, i + 1 :] = est
        J[i + 1 :, i] = est
    return J


def kmer_distance_matrix(seqs, k=11, sketch_size=None):
    """
    Compute a pairwise Mash distance matrix directly from raw (unaligned) sequences.

    Each sequence becomes the set of its distinct k-mers. The Jaccard similarity J is
    converted to an estimated substitutions-per-site distance:
        D = -ln(2J / (1 + J)) / k        (Ondov et al., 2016)

    k-mers are taken from the strand as deposited (not canonicalized with their reverse
    complement), which is appropriate for same-orientation GenBank segment records.

    Args:
        seqs: List of nucleotide sequences (str).
        k: k-mer length (1-31).
        sketch_size: If None (default), use the exact Jaccard over all k-mers. If an
            integer s, estimate J from bottom-s MinHash sketches, as Mash does.
    """
    # 1. Each sequence -> its set of distinct k-mer codes
    kmer_sets = _encode_kmers(seqs, k)
    n = len(kmer_sets)

    # 2. Pairwise Jaccard similarity, exact or estimated

    if sketch_size is None:
        J = _exact_jaccard(kmer_sets)
    else:
        J = _minhash_jaccard(kmer_sets, sketch_size)

    # Mash distance uses log(J), so pairs sharing no k-mers get capped at 1.0
    off_diag = ~np.eye(n, dtype=bool)
    zero_pairs = int(np.sum(J[off_diag] == 0)) // 2
    if zero_pairs > 0:
        warnings.warn(
            f"{zero_pairs} pair(s) share no k-mers (k={k}); capping their Mash distance at 1.0.",
            UserWarning,
        )

    # 3. Jaccard -> Mash distance (pairs with J = 0 keep the cap of 1.0)
    D = np.ones((n, n), dtype=np.float64)
    pos = J > 0
    D[pos] = -np.log(2.0 * J[pos] / (1.0 + J[pos])) / k
    # Clean tiny negative values from floating-point error
    np.maximum(D, 0.0, out=D)
    # Enforce symmetry and a zero diagonal
    D = 0.5 * (D + D.T)
    np.fill_diagonal(D, 0.0)
    return D
