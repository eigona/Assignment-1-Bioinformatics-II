"""Checks for Task 2. Run with:  python -m pytest tests  (or: python tests/test_msa.py)"""
import math
import random
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from alignment_engine import BLOSUM62, global_alignment, global_alignment_score
from msa_engine import build_msa, column_entropy, conservation_score, sp_score


def test_sp_score_lecture_example():
    assert sp_score(["GA-TT", "GACTT", "GA-TA"], match=2, mismatch=-1, gap=-2) == 14


def test_column_entropy_lecture_example():
    assert math.isclose(column_entropy(["K", "K", "V", "E"]), 1.5)


def test_entropy_ignores_gaps():
    assert column_entropy(["A", "A", "-", "-"]) == 0.0


def test_conservation_identical_sequences_is_maximum():
    assert math.isclose(conservation_score(["ACDE", "ACDE", "ACDE"]), math.log2(20))


def test_conservation_skips_gappy_columns():
    # column 2 is 2/3 gaps -> excluded, so the score stays at the maximum
    assert math.isclose(conservation_score(["AWC", "A-C", "A-C"]), math.log2(20))


def test_score_only_matches_full_alignment():
    random.seed(1)
    for _ in range(20):
        a = "".join(random.choice("ACDEFGHIKLMNPQRSTVWY") for _ in range(random.randint(1, 40)))
        b = "".join(random.choice("ACDEFGHIKLMNPQRSTVWY") for _ in range(random.randint(1, 40)))
        full = global_alignment(a, b, 0, 0, -8, substitution_matrix=BLOSUM62)["score"]
        assert global_alignment_score(a, b, -8, BLOSUM62) == full


def test_msa_rows_same_length_and_keep_sequences():
    random.seed(2)
    base = "".join(random.choice("ACDEFGHIKLMNPQRSTVWY") for _ in range(80))
    family = []
    for _ in range(6):
        s = list(base)
        for _ in range(8):
            pos = random.randrange(len(s))
            r = random.random()
            if r < 0.4:
                s[pos] = random.choice("ACDEFGHIKLMNPQRSTVWY")
            elif r < 0.7:
                del s[pos]
            else:
                s.insert(pos, random.choice("ACDEFGHIKLMNPQRSTVWY"))
        family.append("".join(s))
    aligned = build_msa(family)
    assert len({len(r) for r in aligned}) == 1
    assert [r.replace("-", "") for r in aligned] == family
    assert not any(all(r[c] == "-" for r in aligned) for c in range(len(aligned[0])))


if __name__ == "__main__":
    for name, fn in list(globals().items()):
        if name.startswith("test_"):
            fn()
            print("PASS", name)
