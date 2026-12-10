"""
alignment_engine.py
Pairwise sequence alignment implemented from scratch (no external libraries).

  * global_alignment -> Needleman-Wunsch  (end-to-end alignment)
  * local_alignment  -> Smith-Waterman    (best matching sub-regions)

Both functions use a linear gap penalty and return the same dictionary shape,
so the Streamlit UI can treat them identically.

Conventions (rows = sequence 1, columns = sequence 2):
    "diag" : residue of seq1 aligned with residue of seq2 (match / mismatch)
    "up"   : residue of seq1 aligned with a gap in seq2   (move to row i-1)
    "left" : residue of seq2 aligned with a gap in seq1   (move to column j-1)

Gap penalty is added as-is, so enter it as a NEGATIVE number (e.g. -2).
When several moves tie, the traceback prefers diag > up > left, but every
optimal move is recorded in the traceback matrix so the UI can show them all.
"""

ARROWS = {"diag": "↖", "up": "↑", "left": "←"}


def _substitution(a, b, match, mismatch):
    return match if a == b else mismatch


def _fill_matrix(seq1, seq2, match, mismatch, gap, local):
    """Fill the score matrix and the traceback matrix.

    Returns (matrix, traceback, best_score, best_cell).
    traceback[i][j] is a tuple of every move that achieves matrix[i][j].
    """
    n, m = len(seq1), len(seq2)
    matrix = [[0] * (m + 1) for _ in range(n + 1)]
    traceback = [[() for _ in range(m + 1)] for _ in range(n + 1)]

    # Initialisation: global alignment pays for leading gaps, local does not.
    if not local:
        for i in range(1, n + 1):
            matrix[i][0] = i * gap
            traceback[i][0] = ("up",)
        for j in range(1, m + 1):
            matrix[0][j] = j * gap
            traceback[0][j] = ("left",)

    best_score, best_cell = 0, (0, 0)

    for i in range(1, n + 1):
        for j in range(1, m + 1):
            diag = matrix[i - 1][j - 1] + _substitution(seq1[i - 1], seq2[j - 1], match, mismatch)
            up = matrix[i - 1][j] + gap
            left = matrix[i][j - 1] + gap

            best = max(diag, up, left)
            if local and best <= 0:
                # Smith-Waterman: a negative running score is reset to 0
                matrix[i][j] = 0
                traceback[i][j] = ()
                continue

            matrix[i][j] = best
            moves = []
            if diag == best:
                moves.append("diag")
            if up == best:
                moves.append("up")
            if left == best:
                moves.append("left")
            traceback[i][j] = tuple(moves)

            if local and best > best_score:
                best_score, best_cell = best, (i, j)

    if not local:
        best_score, best_cell = matrix[n][m], (n, m)

    return matrix, traceback, best_score, best_cell


def _traceback(seq1, seq2, matrix, traceback, start, local):
    """Walk the traceback matrix from `start`.

    Returns (aligned1, aligned2, path, steps).
      path  : list of (i, j) cells from the START of the alignment to its end
      steps : one dict per move, in traceback order (end -> start)
    """
    i, j = start
    aligned1, aligned2 = [], []
    path = [(i, j)]
    steps = []

    while True:
        if local and matrix[i][j] == 0:
            break                      # local alignment ends at a zero cell
        if not local and i == 0 and j == 0:
            break                      # global alignment ends at the origin

        move = traceback[i][j][0]      # first entry = preferred (diag > up > left)
        steps.append({
            "from": (i, j),
            "score": matrix[i][j],
            "move": move,
            "residue1": seq1[i - 1] if move in ("diag", "up") else "-",
            "residue2": seq2[j - 1] if move in ("diag", "left") else "-",
        })

        if move == "diag":
            aligned1.append(seq1[i - 1])
            aligned2.append(seq2[j - 1])
            i, j = i - 1, j - 1
        elif move == "up":
            aligned1.append(seq1[i - 1])
            aligned2.append("-")
            i -= 1
        else:  # left
            aligned1.append("-")
            aligned2.append(seq2[j - 1])
            j -= 1
        path.append((i, j))

    return "".join(reversed(aligned1)), "".join(reversed(aligned2)), path[::-1], steps


def _summarise(aligned1, aligned2):
    """Build the match line (| match, . mismatch, space gap) and basic statistics."""
    line = []
    matches = mismatches = gaps = 0
    for a, b in zip(aligned1, aligned2):
        if a == "-" or b == "-":
            line.append(" ")
            gaps += 1
        elif a == b:
            line.append("|")
            matches += 1
        else:
            line.append(".")
            mismatches += 1
    length = len(aligned1)
    return {
        "match_line": "".join(line),
        "length": length,
        "matches": matches,
        "mismatches": mismatches,
        "gaps": gaps,
        "identity_pct": (matches / length * 100.0) if length else 0.0,
    }


def _align(seq1, seq2, match, mismatch, gap, local):
    matrix, traceback, score, end_cell = _fill_matrix(seq1, seq2, match, mismatch, gap, local)

    if local and score <= 0:
        # No positive-scoring region exists, so the local alignment is empty.
        aligned1 = aligned2 = ""
        path, steps = [], []
    else:
        aligned1, aligned2, path, steps = _traceback(seq1, seq2, matrix, traceback, end_cell, local)

    result = {
        "mode": "local" if local else "global",
        "score": score,
        "aligned_seq1": aligned1,
        "aligned_seq2": aligned2,
        "matrix": matrix,
        "traceback": traceback,
        "path": path,
        "steps": steps,
        "end_cell": end_cell if path else None,
        # 0-based half-open ranges of each sequence that take part in the alignment
        "range1": (path[0][0], path[-1][0]) if path else (0, 0),
        "range2": (path[0][1], path[-1][1]) if path else (0, 0),
    }
    result.update(_summarise(aligned1, aligned2))
    return result


def global_alignment(seq1, seq2, match, mismatch, gap):
    """Needleman-Wunsch global alignment."""
    return _align(seq1, seq2, match, mismatch, gap, local=False)


def local_alignment(seq1, seq2, match, mismatch, gap):
    """Smith-Waterman local alignment."""
    return _align(seq1, seq2, match, mismatch, gap, local=True)
