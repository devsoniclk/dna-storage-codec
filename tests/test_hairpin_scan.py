"""The hairpin scan must match a direct window by window reference search."""

import random

import pytest

from dna_storage_codec.biochemical import has_hairpin, reverse_complement


def _reference_has_hairpin(seq: str, min_stem: int, max_loop: int) -> bool:
    """Compare every stem with every partner a loop of 3 to max_loop bases away."""
    seq = seq.upper()
    n = len(seq)
    for i in range(n):
        target = reverse_complement(seq[i : i + min_stem])
        if len(target) < min_stem:
            break
        for loop in range(3, max_loop + 1):
            j = i + min_stem + loop
            if j + min_stem > n:
                break
            if seq[j : j + min_stem] == target:
                return True
    return False


@pytest.mark.parametrize("min_stem, max_loop", [(6, 8), (4, 3), (3, 10), (8, 2), (5, 20)])
def test_hairpin_scan_matches_reference(min_stem: int, max_loop: int) -> None:
    prng = random.Random(min_stem * 100 + max_loop)
    alphabet = "ACGTacgtN"
    hits = 0
    for _ in range(400):
        n = prng.randint(0, 60)
        seq = "".join(prng.choice(alphabet) for _ in range(n))
        expected = _reference_has_hairpin(seq, min_stem, max_loop)
        hits += expected
        assert has_hairpin(seq, min_stem=min_stem, max_loop=max_loop) == expected, seq
    if max_loop >= 3:
        assert hits > 0


def test_hairpin_at_the_very_end_of_the_sequence_is_found() -> None:
    stem = "GACCTG"
    seq = "AAGCCCAATAAACCACTCTG" + stem + "TTA" + reverse_complement(stem)
    assert has_hairpin(seq)
    assert not has_hairpin(seq[:-1])
