"""Biochemical constraint validator and nucleotide mapping engine for DNA storage."""

from __future__ import annotations

from dataclasses import dataclass, field

# Universal orthogonal sequencing primers (Illumina TruSeq standard)
DEFAULT_FWD_PRIMER = "ACACGACGCTCTTCCGATCT"  # 20 nt, 50% GC
DEFAULT_REV_PRIMER = "AGATCGGAAGAGCACACGTC"  # 20 nt, 55% GC

# 2-bit symbol mapping
BITS_TO_BASE = {
    0b00: "A",
    0b01: "C",
    0b10: "G",
    0b11: "T",
}

BASE_TO_BITS = {
    "A": 0b00,
    "C": 0b01,
    "G": 0b10,
    "T": 0b11,
}

COMPLEMENT = {
    "A": "T",
    "T": "A",
    "C": "G",
    "G": "C",
    "N": "N",
    # Lowercase (soft masked) bases keep their case.
    "a": "t",
    "t": "a",
    "c": "g",
    "g": "c",
    "n": "n",
}


def reverse_complement(seq: str) -> str:
    """Compute the reverse complement of a nucleotide sequence.

    Case is preserved; any character other than A, C, G, T or N becomes ``N``.
    """
    return "".join(COMPLEMENT.get(base, "N") for base in reversed(seq))


def bytes_to_dna(data: bytes) -> str:
    """Convert raw bytes into a DNA nucleotide sequence (4 bases per byte)."""
    bases = []
    for byte in data:
        bases.append(BITS_TO_BASE[(byte >> 6) & 0x03])
        bases.append(BITS_TO_BASE[(byte >> 4) & 0x03])
        bases.append(BITS_TO_BASE[(byte >> 2) & 0x03])
        bases.append(BITS_TO_BASE[byte & 0x03])
    return "".join(bases)


def dna_to_bytes(seq: str) -> bytes:
    """Convert a DNA nucleotide sequence back into raw bytes (4 bases per byte)."""
    seq_upper = seq.upper()
    if len(seq_upper) % 4 != 0:
        raise ValueError(f"DNA sequence length ({len(seq_upper)}) must be a multiple of 4")
    out = bytearray(len(seq_upper) // 4)
    for i in range(0, len(seq_upper), 4):
        b0 = BASE_TO_BITS.get(seq_upper[i], 0)
        b1 = BASE_TO_BITS.get(seq_upper[i + 1], 0)
        b2 = BASE_TO_BITS.get(seq_upper[i + 2], 0)
        b3 = BASE_TO_BITS.get(seq_upper[i + 3], 0)
        out[i // 4] = (b0 << 6) | (b1 << 4) | (b2 << 2) | b3
    return bytes(out)


def max_homopolymer_run(seq: str) -> int:
    """Return the length of the longest consecutive run of identical nucleotides."""
    if not seq:
        return 0
    max_run = 1
    current_run = 1
    seq_upper = seq.upper()
    for i in range(1, len(seq_upper)):
        if seq_upper[i] == seq_upper[i - 1]:
            current_run += 1
            max_run = max(max_run, current_run)
        else:
            current_run = 1
    return max_run


def is_homopolymer_valid(seq: str, max_run: int = 3) -> bool:
    """Return True if no homopolymer run exceeds max_run."""
    return max_homopolymer_run(seq) <= max_run


def gc_content(seq: str) -> float:
    """Calculate the GC content percentage (0.0 to 100.0)."""
    if not seq:
        return 0.0
    seq_upper = seq.upper()
    gc_count = seq_upper.count("G") + seq_upper.count("C")
    return (gc_count / len(seq_upper)) * 100.0


def is_gc_valid(seq: str, min_gc: float = 40.0, max_gc: float = 60.0) -> bool:
    """Return True if GC content is within [min_gc, max_gc]."""
    gc = gc_content(seq)
    return min_gc <= gc <= max_gc


def has_hairpin(seq: str, min_stem: int = 6, max_loop: int = 8) -> bool:
    """Detect presence of potential secondary hairpin loops (inverted repeats)."""
    seq_upper = seq.upper()
    n = len(seq_upper)
    # The reverse complement of seq[i:i + k] is rc[n - i - k:n - i], so one pass
    # over the whole sequence replaces a reverse complement per window. This scan
    # runs on every candidate oligo during encoding and dominates its cost.
    rc = reverse_complement(seq_upper)
    for i in range(n - 2 * min_stem - 2):
        stem2_target = rc[n - i - min_stem : n - i]
        # The partner stem starts after a loop of 3 to max_loop bases.
        start_loop = i + min_stem + 3
        end = min(n, i + 2 * min_stem + max_loop)
        if seq_upper.find(stem2_target, start_loop, end) != -1:
            return True
    return False


@dataclass
class BiochemicalReport:
    """Audit report of physical DNA synthesis and sequencing constraints."""

    is_valid: bool
    length: int
    gc_percent: float
    max_homopolymer: int
    has_hairpins: bool
    violations: list[str] = field(default_factory=list)


def validate_oligo_constraints(
    seq: str,
    max_homopolymer: int = 3,
    min_gc: float = 40.0,
    max_gc: float = 60.0,
    check_hairpins: bool = True,
    min_stem: int = 6,
    max_loop: int = 8,
) -> BiochemicalReport:
    """Audit a DNA sequence against chemical synthesis constraints.

    Any character other than A, C, G or T (in either case) is a violation, since
    it cannot be synthesized as a defined base.
    """
    violations = []
    invalid = sorted(set(seq.upper()) - set(BASE_TO_BITS))
    if invalid:
        violations.append(
            "Non-nucleotide characters: " + ", ".join(repr(c) for c in invalid)
        )
    actual_max_hp = max_homopolymer_run(seq)
    if actual_max_hp > max_homopolymer:
        violations.append(
            f"Homopolymer run of {actual_max_hp} exceeds maximum limit of {max_homopolymer}"
        )

    actual_gc = gc_content(seq)
    if actual_gc < min_gc:
        violations.append(f"GC content {actual_gc:.1f}% is below minimum threshold of {min_gc:.1f}%")
    elif actual_gc > max_gc:
        violations.append(f"GC content {actual_gc:.1f}% exceeds maximum threshold of {max_gc:.1f}%")

    detected_hairpin = False
    if check_hairpins:
        detected_hairpin = has_hairpin(seq, min_stem=min_stem, max_loop=max_loop)
        if detected_hairpin:
            violations.append(
                f"Potential hairpin secondary structure detected (stem>={min_stem}bp, loop<={max_loop}bp)"
            )

    is_valid = len(violations) == 0
    return BiochemicalReport(
        is_valid=is_valid,
        length=len(seq),
        gc_percent=actual_gc,
        max_homopolymer=actual_max_hp,
        has_hairpins=detected_hairpin,
        violations=violations,
    )
