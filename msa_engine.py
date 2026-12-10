"""
msa_engine.py
Assignment 1, Task 2: multiple sequence alignment and conservation (own code, no libraries).

  * build_msa(sequences)         centre-star multiple alignment built on our own
                                 Needleman-Wunsch aligner (alignment_engine.py)
  * sp_score(alignment)          sum-of-pairs score of an alignment
  * column_entropy(column)       Shannon entropy of one column in bits, gaps ignored
  * conservation_score(alignment) mean of (log2 20 - entropy) over columns with <= 50% gaps
  * column_profile(alignment)    per-column gap fraction, entropy and conservation (for the page)

Centre-star in three steps:
  1. Score every pair of sequences with global alignment.
  2. The centre is the sequence with the highest total score to all others
     (the one "most similar to everyone").
  3. Align every other sequence to the centre, and merge those pairwise alignments
     one by one, using the centre as the common reference. Gaps are never removed
     ("once a gap, always a gap").
"""

import math
from collections import Counter

from alignment_engine import BLOSUM62, global_alignment, global_alignment_score

GAP = "-"
MSA_GAP_PENALTY = -8          # linear gap penalty used with BLOSUM62 for protein families
MAX_GAP_FRACTION = 0.5        # columns with more gaps than this are left out of the score
LOG2_20 = math.log2(20)       # maximum entropy for 20 amino acids (about 4.32 bits)


# --------------------------------------------------------------------------------------
# 2.1  build_msa
# --------------------------------------------------------------------------------------
def _merge_into_msa(rows, centre, centre_aligned, other_aligned):
    """Add one pairwise alignment (centre vs new sequence) to the growing MSA.

    rows           : dict  index -> list of characters (all the same length)
    centre         : index of the centre row in `rows`
    centre_aligned : the centre as it appears in the new pairwise alignment
    other_aligned  : the new sequence as it appears in the new pairwise alignment

    We walk along the centre row of the MSA (M) and the centre of the pair (P) together.
    They contain the same residues; only the gap positions differ:
      * gap in P only -> new gap column: insert '-' in every existing row
      * gap in M only -> old gap column: the new sequence gets '-'
      * otherwise     -> same column: copy it and add the new sequence's character
    Returns (new_rows, new_row_for_the_added_sequence).
    """
    M = rows[centre]
    P = centre_aligned
    merged = {k: [] for k in rows}
    added = []
    i = j = 0
    while i < len(M) or j < len(P):
        m = M[i] if i < len(M) else None
        p = P[j] if j < len(P) else None
        if p == GAP and m != GAP:            # the pair opened a new gap in the centre
            for k in rows:
                merged[k].append(GAP)
            added.append(other_aligned[j])
            j += 1
        elif m == GAP and p != GAP:          # the MSA already has a gap column here
            for k in rows:
                merged[k].append(rows[k][i])
            added.append(GAP)
            i += 1
        else:                                # same centre residue (or gap in both)
            for k in rows:
                merged[k].append(rows[k][i])
            added.append(other_aligned[j])
            i += 1
            j += 1
    return merged, added


def build_msa(sequences, gap=MSA_GAP_PENALTY, substitution_matrix=BLOSUM62, return_centre=False):
    """Centre-star multiple sequence alignment.

    sequences : list of sequence strings (one family)
    Returns the aligned sequences, in the same order as the input, all the same length.
    With return_centre=True, returns (aligned, centre_index, pairwise_score_matrix).
    """
    seqs = [s.upper() for s in sequences]
    k = len(seqs)
    if k == 0:
        return ([], None, []) if return_centre else []
    if k == 1:
        return (list(seqs), 0, [[0]]) if return_centre else list(seqs)

    # Step 1: score every pair (score only, the matrix is symmetric)
    scores = [[0] * k for _ in range(k)]
    for a in range(k):
        for b in range(a + 1, k):
            s = global_alignment_score(seqs[a], seqs[b], gap, substitution_matrix)
            scores[a][b] = scores[b][a] = s

    # Step 2: centre = highest total score to all the others
    centre = max(range(k), key=lambda a: sum(scores[a]))

    # Step 3: align each sequence to the centre and merge
    rows = {centre: list(seqs[centre])}
    for idx in range(k):
        if idx == centre:
            continue
        pair = global_alignment(seqs[centre], seqs[idx], 0, 0, gap,
                                substitution_matrix=substitution_matrix)
        rows, added = _merge_into_msa(rows, centre, pair["aligned_seq1"], pair["aligned_seq2"])
        rows[idx] = added

    aligned = ["".join(rows[idx]) for idx in range(k)]
    return (aligned, centre, scores) if return_centre else aligned


# --------------------------------------------------------------------------------------
# 2.2  sp_score
# --------------------------------------------------------------------------------------
def sp_score(alignment, match=2, mismatch=-1, gap=-2, substitution_matrix=None):
    """Sum-of-pairs score: add the score of every pair of rows in every column.

    residue / residue -> match or mismatch (or the substitution matrix value)
    residue / gap     -> gap
    gap / gap         -> 0
    Defaults are the lecture values (match +2, mismatch -1, gap -2).
    """
    if not alignment:
        return 0
    if len({len(r) for r in alignment}) != 1:
        raise ValueError("All aligned sequences must have the same length.")
    total = 0
    n = len(alignment)
    for col in range(len(alignment[0])):
        for a in range(n):
            x = alignment[a][col]
            for b in range(a + 1, n):
                y = alignment[b][col]
                if x == GAP and y == GAP:
                    continue
                if x == GAP or y == GAP:
                    total += gap
                elif substitution_matrix is not None:
                    total += substitution_matrix.get((x, y), -1)
                else:
                    total += match if x == y else mismatch
    return total


# --------------------------------------------------------------------------------------
# 2.3  column_entropy
# --------------------------------------------------------------------------------------
def column_entropy(column):
    """Shannon entropy of one alignment column in bits, ignoring gaps.

    H = - sum over residues of p * log2(p), where p is the residue's share of the
    non-gap characters. 0 = every sequence has the same residue (fully conserved).
    """
    residues = [c for c in column if c != GAP]
    if not residues:
        return 0.0
    n = len(residues)
    h = -sum((c / n) * math.log2(c / n) for c in Counter(residues).values())
    return h + 0.0   # turns -0.0 into 0.0


# --------------------------------------------------------------------------------------
# 2.4  conservation_score
# --------------------------------------------------------------------------------------
def column_profile(alignment, max_gap_fraction=MAX_GAP_FRACTION):
    """One dict per column: position, gap fraction, entropy, conservation, included."""
    if not alignment:
        return []
    n = len(alignment)
    profile = []
    for pos in range(len(alignment[0])):
        column = [row[pos] for row in alignment]
        gap_fraction = column.count(GAP) / n
        entropy = column_entropy(column)
        profile.append({
            "position": pos + 1,
            "gap_fraction": gap_fraction,
            "entropy": entropy,
            "conservation": LOG2_20 - entropy,
            "included": gap_fraction <= max_gap_fraction,
        })
    return profile


def conservation_score(alignment, max_gap_fraction=MAX_GAP_FRACTION):
    """One value per family: mean of (log2 20 - entropy) over columns with <= 50% gaps.

    Higher = more conserved. The maximum is log2 20 = 4.32 (every kept column identical).
    """
    kept = [c["conservation"] for c in column_profile(alignment, max_gap_fraction) if c["included"]]
    return sum(kept) / len(kept) if kept else float("nan")
