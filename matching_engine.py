_COMPLEMENT = str.maketrans("ACGT", "TGCA")


def revcomp(seq):
    """Reverse the sequence, then swap A<->T and C<->G (N stays N)."""
    return seq[::-1].translate(_COMPLEMENT)


def naive(p, t):
    """Try every alignment of p against t, comparing one character at a time."""
    offsets = []
    m, n = len(p), len(t)
    if m == 0:
        return offsets
    for i in range(n - m + 1):
        j = 0
        while j < m and t[i + j] == p[j]:
            j += 1
        if j == m:
            offsets.append(i)
    return offsets


def bad_character_table(p):
    """Rightmost position of every character that occurs in the pattern."""
    return {char: index for index, char in enumerate(p)}


def boyer_moore(p, t):
    """Boyer-Moore with the bad character rule: compare right to left, then skip."""
    offsets = []
    m, n = len(p), len(t)
    if m == 0:
        return offsets
    last = bad_character_table(p)
    i = 0
    while i <= n - m:
        j = m - 1
        while j >= 0 and p[j] == t[i + j]:
            j -= 1
        if j < 0:
            offsets.append(i)
            i += 1
        else:
            # line up the mismatched text character with its rightmost copy in p;
            # if that copy is to the right of j, move one step instead
            i += max(1, j - last.get(t[i + j], -1))
    return offsets


def parse_fastq(text):
    """Return [(name, bases), ...] from FASTQ text (four lines per read)."""
    lines = text.strip().splitlines()
    if not lines:
        raise ValueError("The reads file is empty.")
    if len(lines) % 4 != 0:
        raise ValueError("Not a valid FASTQ file: the line count is not a multiple of 4.")
    reads = []
    for k in range(0, len(lines), 4):
        header, bases, plus = lines[k], lines[k + 1].strip().upper(), lines[k + 2]
        if not header.startswith("@") or not plus.startswith("+") or not bases:
            raise ValueError(f"Not a valid FASTQ record starting at line {k + 1}.")
        name = header[1:].split()
        reads.append((name[0] if name else f"read_{k // 4 + 1}", bases))
    return reads


def match_reads(reads, genome, algorithm, progress=None):
    """
    Match every read as it is (forward strand) and as its reverse complement
    (reverse strand). Returns one dict per read.
    """
    results = []
    for count, (name, read) in enumerate(reads, start=1):
        forward = algorithm(read, genome)
        reverse = algorithm(revcomp(read), genome)
        if forward and reverse:
            strand = "both"
        elif forward:
            strand = "forward"
        elif reverse:
            strand = "reverse"
        else:
            strand = "no match"
        results.append({"name": name, "read": read, "strand": strand,
                        "forward": forward, "reverse": reverse})
        if progress:
            progress(count, len(reads))
    return results