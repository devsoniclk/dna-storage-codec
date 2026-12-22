"""Tests for biochemical constraint validation, 2-bit mapping, and secondary structure avoidance."""

import pytest

from dna_storage_codec.biochemical import (
    bytes_to_dna,
    dna_to_bytes,
    gc_content,
    has_hairpin,
    is_gc_valid,
    is_homopolymer_valid,
    max_homopolymer_run,
    reverse_complement,
    validate_oligo_constraints,
)


def test_dna_bytes_roundtrip() -> None:
    """Test 2-bit symbol mapping from raw bytes to DNA nucleotides and back."""
    data = bytes(range(256))
    dna = bytes_to_dna(data)
    assert len(dna) == len(data) * 4
    recovered = dna_to_bytes(dna)
    assert recovered == data


def test_dna_to_bytes_invalid_length() -> None:
    """Sequences whose length is not a multiple of 4 must raise ValueError."""
    with pytest.raises(ValueError):
        dna_to_bytes("ACGTACG")  # 7 nucleotides


def test_reverse_complement() -> None:
    """Test reverse complement generation."""
    assert reverse_complement("ACGT") == "ACGT"  # Self-complementary palindrome
    assert reverse_complement("AAAA") == "TTTT"
    assert reverse_complement("CCGG") == "CCGG"
    assert reverse_complement("ATGC") == "GCAT"


def test_reverse_complement_keeps_lowercase_bases() -> None:
    """Soft masked (lowercase) reads must not turn into runs of N."""
    assert reverse_complement("aacg") == "cgtt"
    assert reverse_complement("ACgtN") == "NacGT"
    assert reverse_complement("AXn") == "nNT"


def test_homopolymer_detection() -> None:
    """Validate calculation of max consecutive identical nucleotides."""
    assert max_homopolymer_run("") == 0
    assert max_homopolymer_run("A") == 1
    assert max_homopolymer_run("ACGT") == 1
    assert max_homopolymer_run("ACGGGT") == 3
    assert max_homopolymer_run("ACGGGGTA") == 4

    assert is_homopolymer_valid("ACGTACGT", max_run=3)
    assert not is_homopolymer_valid("ACGTTTTACGT", max_run=3)


def test_gc_content() -> None:
    """Validate GC percentage calculation and corridor validation."""
    assert gc_content("") == 0.0
    assert gc_content("AAAA") == 0.0
    assert gc_content("CCCC") == 100.0
    assert gc_content("ACGT") == 50.0

    assert is_gc_valid("ACGT", min_gc=40.0, max_gc=60.0)
    assert not is_gc_valid("AAAA", min_gc=40.0, max_gc=60.0)
    assert not is_gc_valid("GGGG", min_gc=40.0, max_gc=60.0)


def test_hairpin_detection() -> None:
    """Validate secondary structure inverted repeat detection."""
    # Stem: ACGT (4 nt), Loop: AAAA (4 nt), Reverse complement stem: ACGT
    hairpin_seq = "ACGTAAAAACGT"
    assert has_hairpin(hairpin_seq, min_stem=4, max_loop=8)

    no_hairpin = "ACGTACGTTGCA"
    assert not has_hairpin(no_hairpin, min_stem=4, max_loop=8)


def test_validate_oligo_constraints() -> None:
    """Audit comprehensive constraint report generation."""
    clean_seq = "AAGCCCAATAAACCACTCTGACTGGCCGAATAGGGATATAGGCAACGACATGTGCGGCGA"  # 60 nt, 51.7% GC, no hairpins
    report = validate_oligo_constraints(clean_seq)
    assert report.is_valid
    assert len(report.violations) == 0

    bad_seq = "AAAAAAAACCCCCCCCCCGGGGGGGG"
    bad_report = validate_oligo_constraints(bad_seq)
    assert not bad_report.is_valid
    assert len(bad_report.violations) >= 1


@pytest.mark.parametrize("bad", ["X", "N", "-", " ", "U"])
def test_validate_oligo_constraints_rejects_non_nucleotides(bad) -> None:
    """A character that is not a base can never be synthesized, whatever its GC content."""
    clean_seq = "AAGCCCAATAAACCACTCTGACTGGCCGAATAGGGATATAGGCAACGACATGTGCGGCGA"
    report = validate_oligo_constraints(clean_seq[:30] + bad + clean_seq[30:])
    assert not report.is_valid
    assert report.violations == [f"Non-nucleotide characters: {bad.upper()!r}"]


def test_validate_oligo_constraints_accepts_lowercase_bases() -> None:
    clean_seq = "AAGCCCAATAAACCACTCTGACTGGCCGAATAGGGATATAGGCAACGACATGTGCGGCGA"
    assert validate_oligo_constraints(clean_seq.lower()).is_valid
