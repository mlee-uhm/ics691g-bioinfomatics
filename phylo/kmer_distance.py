import warnings
import numpy as np
from scipy import sparse


def kmer_distance_matrix(seqs, k=11, sketch_size=None, seed=42):
    """
    Compute a pairwise Mash distance matrix directly from raw (unaligned) sequences.

    If sketch_size is None, computes exact Jaccard similarity over all distinct k-mers.
    If sketch_size is a positive integer s, computes an unbiased MinHash Jaccard
    estimate using s independent universal hash functions.

    Mash distance: D = -ln(2J / (1 + J)) / k (Ondov et al., 2016).
    """
    if not 1 <= k <= 31:
        raise ValueError("k must be between 1 and 31.")
    if sketch_size is not None and sketch_size <= 0:
        raise ValueError("sketch_size must be a positive integer or None.")
    if k < 9:
        warnings.warn(
            f"k={k} is short for ~1.5 kb viral genes (only {4**k:,} possible k-mers) "
            "and may suffer from heavy k-mer collisions; consider k >= 11.",
            UserWarning,
        )

    lookup = np.full(256, -1, dtype=np.int8)
    for code, base in enumerate("ACGT"):
        lookup[ord(base)] = code
    powers = np.uint64(1) << (np.uint64(2) * np.arange(k - 1, -1, -1, dtype=np.uint64))

    if sketch_size is not None:
        rng = np.random.default_rng(seed)
        u64_max = np.iinfo(np.uint64).max
        a = rng.integers(0, u64_max, size=sketch_size, dtype=np.uint64, endpoint=True) | np.uint64(1)
        b = rng.integers(0, u64_max, size=sketch_size, dtype=np.uint64, endpoint=True)
        hash_indices = np.arange(sketch_size, dtype=np.uint64) << np.uint64(32)

    rows, codes = [], []
    for r, s in enumerate(seqs):
        arr = lookup[np.frombuffer(s.upper().encode("ascii", errors="ignore"), dtype=np.uint8)]
        if len(arr) < k:
            raise ValueError(f"Sequence {r} is shorter than k={k}.")
        windows = np.lib.stride_tricks.sliding_window_view(arr, k)
        valid = windows[(windows >= 0).all(axis=1)]
        if len(valid) == 0:
            raise ValueError(f"Sequence {r} has no k-mers made only of A/C/G/T.")
        kmers = np.unique(valid.astype(np.uint64) @ powers)

        if sketch_size is None:
            rows.append(np.full(len(kmers), r, dtype=np.int32))
            codes.append(kmers)
        else:
            # Compute MinHash signature in chunks to keep transient memory low
            sig = np.empty(sketch_size, dtype=np.uint64)
            with np.errstate(over="ignore"):
                for start in range(0, sketch_size, 256):
                    end = min(start + 256, sketch_size)
                    h = (kmers[:, None] * a[None, start:end] + b[None, start:end]) >> np.uint64(32)
                    sig[start:end] = h.min(axis=0)
            # Pack (hash_index, 32-bit minhash) into a unique uint64 feature key
            packed = hash_indices | sig
            rows.append(np.full(sketch_size, r, dtype=np.int32))
            codes.append(packed)

    rows = np.concatenate(rows)
    codes = np.concatenate(codes)
    _, cols = np.unique(codes, return_inverse=True)
    n = len(seqs)

    X = sparse.csr_matrix(
        (np.ones(len(rows), dtype=np.float64), (rows, cols)),
        shape=(n, int(cols.max()) + 1),
    )
    shared = (X @ X.T).toarray()

    if sketch_size is None:
        sizes = np.asarray(X.sum(axis=1)).ravel()
        J = shared / (sizes[:, None] + sizes[None, :] - shared)
    else:
        J = shared / float(sketch_size)

    off_diag = ~np.eye(n, dtype=bool)
    zero_pairs = int(np.sum(J[off_diag] == 0)) // 2
    if zero_pairs > 0:
        warnings.warn(
            f"{zero_pairs} pair(s) share no k-mers/hashes (k={k}, sketch_size={sketch_size}); "
            "capping their Mash distance at 1.0.",
            UserWarning,
        )

    D = np.ones((n, n), dtype=np.float64)
    pos = J > 0
    D[pos] = -np.log(2.0 * J[pos] / (1.0 + J[pos])) / k
    np.maximum(D, 0.0, out=D)
    D = 0.5 * (D + D.T)
    np.fill_diagonal(D, 0.0)
    return D