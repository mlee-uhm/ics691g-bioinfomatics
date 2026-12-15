import numpy as np


def _build_peq(seq):
    """Build character bitmasks for Myers' bit-parallel edit distance."""
    peq = {}
    for i, ch in enumerate(seq):
        peq[ch] = peq.get(ch, 0) | (1 << i)
    return peq


def levenshtein_distance(seq_a, seq_b, peq_a=None):
    """
    Exact global Levenshtein (edit) distance using Myers' bit-parallel algorithm.
    Uses Python's arbitrary-precision integers so sequences of any length work.
    """
    m = len(seq_a)
    n = len(seq_b)
    if m == 0:
        return n
    if n == 0:
        return m

    if peq_a is None:
        peq_a = _build_peq(seq_a)

    mask = (1 << m) - 1
    high_bit = 1 << (m - 1)
    pv = mask
    mv = 0
    score = m

    for ch in seq_b:
        eq = peq_a.get(ch, 0)
        xv = eq | mv
        xh = (((eq & pv) + pv) ^ pv) | eq
        ph = mv | (mask & ~(xh | pv))
        mh = pv & xh

        if ph & high_bit:
            score += 1
        elif mh & high_bit:
            score -= 1

        ph = ((ph << 1) | 1) & mask
        mh = (mh << 1) & mask
        pv = mh | (mask & ~(xv | ph))
        mv = ph & xv

    return score


def edit_distance_matrix(sequences, normalize=True):
    """
    Compute a symmetric pairwise Levenshtein distance matrix.

    Parameters
    ----------
    sequences : list of str or Bio.Seq.Seq
        Input nucleotide sequences.
    normalize : bool, default=True
        If True, divides each distance by max(len(a), len(b)) so values fall in [0, 1],
        putting branch lengths on a comparable scale to Mash distance.
    """
    seqs = [str(s).upper() for s in sequences]
    n = len(seqs)
    dist_matrix = np.zeros((n, n), dtype=np.float64)

    for i in range(n):
        seq_i = seqs[i]
        len_i = len(seq_i)
        # Precompute bitmasks once for row i and reuse across all j > i
        peq_i = _build_peq(seq_i)

        for j in range(i + 1, n):
            seq_j = seqs[j]
            d = levenshtein_distance(seq_i, seq_j, peq_a=peq_i)
            if normalize:
                max_len = max(len_i, len(seq_j))
                d = d / max_len if max_len > 0 else 0.0
            dist_matrix[i, j] = d
            dist_matrix[j, i] = d

    return dist_matrix