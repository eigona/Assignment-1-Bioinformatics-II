
def global_alignment(seq1, seq2, match, mismatch, gap):
    rows = len(seq1) + 1
    cols = len(seq2) + 1

    matrix = [[0] * cols for _ in range(rows)]
    traceback = [[None] * cols for _ in range(rows)]

    # Initialise first column
    for i in range(1, rows):
        matrix[i][0] = i * gap
        traceback[i][0] = "up"

    # Initialise first row
    for j in range(1, cols):
        matrix[0][j] = j * gap
        traceback[0][j] = "left"

    # Fill scoring matrix
    for i in range(1, rows):
        for j in range(1, cols):

            diagonal = matrix[i-1][j-1] + (
                match if seq1[i-1] == seq2[j-1] else mismatch
            )

            up = matrix[i-1][j] + gap
            left = matrix[i][j-1] + gap

            best = max(diagonal, up, left)
            matrix[i][j] = best

            if best == diagonal:
                traceback[i][j] = "diag"
            elif best == up:
                traceback[i][j] = "up"
            else:
                traceback[i][j] = "left"

    # Traceback
    aligned1 = ""
    aligned2 = ""

    i = len(seq1)
    j = len(seq2)

    path = [(i, j)]

    while i > 0 or j > 0:

        direction = traceback[i][j]

        if direction == "diag":
            aligned1 += seq1[i-1]
            aligned2 += seq2[j-1]
            i -= 1
            j -= 1

        elif direction == "up":
            aligned1 += seq1[i-1]
            aligned2 += "-"
            i -= 1

        elif direction == "left":
            aligned1 += "-"
            aligned2 += seq2[j-1]
            j -= 1

        path.append((i, j))

    return {
        "score": matrix[len(seq1)][len(seq2)],
        "aligned_seq1": aligned1[::-1],
        "aligned_seq2": aligned2[::-1],
        "matrix": matrix,
        "path": path[::-1]
    }


def local_alignment(seq1, seq2, match, mismatch, gap):
    rows = len(seq1) + 1
    cols = len(seq2) + 1

    matrix = [[0] * cols for _ in range(rows)]
    traceback = [[None] * cols for _ in range(rows)]

    max_score = 0
    max_position = (0, 0)

    # Fill scoring matrix
    for i in range(1, rows):
        for j in range(1, cols):

            diagonal = matrix[i-1][j-1] + (
                match if seq1[i-1] == seq2[j-1] else mismatch
            )

            up = matrix[i-1][j] + gap
            left = matrix[i][j-1] + gap

            best = max(0, diagonal, up, left)
            matrix[i][j] = best

            if best == 0:
                traceback[i][j] = None
            elif best == diagonal:
                traceback[i][j] = "diag"
            elif best == up:
                traceback[i][j] = "up"
            else:
                traceback[i][j] = "left"

            if best > max_score:
                max_score = best
                max_position = (i, j)

    # Traceback starts at highest score
    i, j = max_position

    aligned1 = ""
    aligned2 = ""

    path = [(i, j)]

    while i > 0 and j > 0 and matrix[i][j] > 0:

        direction = traceback[i][j]

        if direction == "diag":
            aligned1 += seq1[i-1]
            aligned2 += seq2[j-1]
            i -= 1
            j -= 1

        elif direction == "up":
            aligned1 += seq1[i-1]
            aligned2 += "-"
            i -= 1

        elif direction == "left":
            aligned1 += "-"
            aligned2 += seq2[j-1]
            j -= 1

        path.append((i, j))

    return {
        "score": max_score,
        "aligned_seq1": aligned1[::-1],
        "aligned_seq2": aligned2[::-1],
        "matrix": matrix,
        "path": path[::-1]
    }
