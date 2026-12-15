import warnings
import numpy as np
from scipy import sparse


def kmer_distance_matrix(seqs, k=11):
    """
    Compute a pairwise Mash distance matrix directly from raw (unaligned) sequences.

    Each sequence becomes the set of its distinct k-mers. The exact Jaccard
    similarity J = |A & B| / |A | B| is converted to an estimated
    substitutions-per-site distance: D = -ln(2J / (1 + J)) / k (Ondov et al., 2016).
    """

    # Check if our kmer length is of the right size (limit to 31, since we use base-4 encoding (ACGT))
    if not 1 <= k <= 31:
        raise ValueError("k must be between 1 and 31.")

    # Apply the base-4 encoding
    lookup = np.full(256, -1, dtype=np.int8)
    for code, base in enumerate("ACGT"):
        lookup[ord(base)] = code
    # Create an array that converts from base-4 to binary when multiplied
    powers = np.uint64(1) << (np.uint64(2) * np.arange(k - 1, -1, -1, dtype=np.uint64))

    rows, codes = [], []
    # Convert each sequence into a set of kmers (represented as a number)
    for r, s in enumerate(seqs):
        arr = lookup[np.frombuffer(s.upper().encode("ascii", errors="ignore"), dtype=np.uint8)]
        if len(arr) < k:
            raise ValueError(f"Sequence {r} is shorter than k={k}.")
        # Use a sliding window to convert them efficiently
        windows = np.lib.stride_tricks.sliding_window_view(arr, k)
        valid = windows[(windows >= 0).all(axis=1)]
        if len(valid) == 0:
            raise ValueError(f"Sequence {r} has no k-mers made only of A/C/G/T.")
        # Convert the base-4 encoding of the kmer into a base-10 number
        kmers = np.unique(valid.astype(np.uint64) @ powers)
        # Add the index of the sequence and the kmer into their arrays
        rows.append(np.full(len(kmers), r, dtype=np.int32))
        codes.append(kmers)

    # 
    rows = np.concatenate(rows)
    codes = np.concatenate(codes)

    # Convert the kmers into unique codes, to avoid using a 64 bit number
    _, cols = np.unique(codes, return_inverse=True)
    n = len(seqs)

    # Create a sparse matrix that contains information about each (sequence, kmer)
    X = sparse.csr_matrix(
        (np.ones(len(rows), dtype=np.float64), (rows, cols)),
        shape=(n, int(cols.max()) + 1),
    )

    # Compute the Jaccard similarity of each pair
    shared = (X @ X.T).toarray() # Shared kmers
    sizes = np.asarray(X.sum(axis=1)).ravel() # Size of each set for a sequence
    J = shared / (sizes[:, None] + sizes[None, :] - shared) # Compute the Jaccard similarity

    # Look in the matrix for pairs that have a Jaccard similarity of 0
    off_diag = ~np.eye(n, dtype=bool)
    zero_pairs = int(np.sum(J[off_diag] == 0)) // 2
    # Send a warning since Mash distance uses the log function
    if zero_pairs > 0:
        warnings.warn(
            f"{zero_pairs} pair(s) share no k-mers (k={k}); "
            "capping their Mash distance at 1.0.",
            UserWarning,
        )

    # Construct the distance array
    D = np.ones((n, n), dtype=np.float64)
    # Fill in the values for D
    pos = J > 0
    D[pos] = -np.log(2.0 * J[pos] / (1.0 + J[pos])) / k
    # Clean small negative values (from floating-point precision) to 0
    np.maximum(D, 0.0, out=D)

    # Ensure that D is symmetrical
    D = 0.5 * (D + D.T)
    # Ensure that the diagonal is 0 (self distance is 0)
    np.fill_diagonal(D, 0.0)

    return D