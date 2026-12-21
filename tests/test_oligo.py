"""Tests for physical oligonucleotide assembly and disassembly."""

from dna_storage_codec.fountain import Droplet
from dna_storage_codec.oligo import assemble_oligo, disassemble_oligo


def test_oligo_assembly_and_clean_disassembly() -> None:
    """Droplet assembled into oligo and disassembled cleanly."""
    payload = b"12345678901234567890123456789012"  # 32 bytes
    droplet = Droplet(seed=1337, degree=2, chunk_indices=[0, 1], payload=payload)

    oligo = assemble_oligo(droplet, rs_nsym=4)
    assert oligo.seed == 1337
    assert len(oligo.parity_bytes) == 4
    assert oligo.sequence.startswith(oligo.fwd_primer)
    assert oligo.sequence.endswith(oligo.rev_primer)

    recovered_droplet = disassemble_oligo(oligo.sequence, chunk_size=32, rs_nsym=4)
    assert recovered_droplet is not None
    assert recovered_droplet.seed == 1337
    assert recovered_droplet.payload == payload


def test_oligo_disassembly_error_correction() -> None:
    """Disassembly should correct sequencing substitution errors within RS budget."""
    payload = b"TEST_PAYLOAD_CHUNK_FOR_OLIGO_001"  # 32 bytes
    droplet = Droplet(seed=42, degree=1, chunk_indices=[0], payload=payload)

    oligo = assemble_oligo(droplet, rs_nsym=6)  # can correct up to 3 corrupted bytes
    seq_list = list(oligo.sequence)

    # Mutate a couple of nucleotides in internal region
    seq_list[25] = "A" if seq_list[25] != "A" else "C"
    seq_list[30] = "G" if seq_list[30] != "G" else "T"
    corrupted_seq = "".join(seq_list)

    recovered = disassemble_oligo(corrupted_seq, chunk_size=32, rs_nsym=6)
    assert recovered is not None
    assert recovered.payload == payload


def test_oligo_disassembly_truncated_or_severely_corrupted() -> None:
    """Disassembly returns None if read is truncated or uncorrectable."""
    payload = b"PAYLOAD_SAMPLE" * 2
    droplet = Droplet(seed=1, degree=1, chunk_indices=[0], payload=payload)
    oligo = assemble_oligo(droplet, rs_nsym=4)

    # Truncate
    truncated = oligo.sequence[:30]
    assert disassemble_oligo(truncated, chunk_size=len(payload), rs_nsym=4) is None


def _mutate(seq: str, pos: int) -> str:
    """Substitute the base at pos with a different one."""
    return seq[:pos] + ("A" if seq[pos] != "A" else "C") + seq[pos + 1 :]


def test_oligo_disassembly_with_damaged_forward_primer() -> None:
    """A sequencing error inside the forward primer must not throw the read away."""
    payload = b"FORWARD_PRIMER_DAMAGE_TEST_32B__"
    droplet = Droplet(seed=777, degree=1, chunk_indices=[0], payload=payload)
    oligo = assemble_oligo(droplet, rs_nsym=4)

    # Substitution inside the primer: payload is still anchored by the reverse primer.
    substituted = _mutate(oligo.sequence, 5)
    recovered = disassemble_oligo(substituted, chunk_size=32, rs_nsym=4)
    assert recovered is not None
    assert recovered.seed == 777
    assert recovered.payload == payload

    # A deletion inside the primer shifts the payload; the reverse primer still anchors it.
    deleted = oligo.sequence[:3] + oligo.sequence[4:]
    recovered = disassemble_oligo(deleted, chunk_size=32, rs_nsym=4)
    assert recovered is not None
    assert recovered.payload == payload


def test_oligo_disassembly_with_both_primers_damaged() -> None:
    """With both primers damaged, a full length read is parsed at the standard offset."""
    payload = b"BOTH_PRIMERS_DAMAGED_TEST_32B___"
    droplet = Droplet(seed=4242, degree=1, chunk_indices=[0], payload=payload)
    oligo = assemble_oligo(droplet, rs_nsym=4)

    damaged = _mutate(_mutate(oligo.sequence, 2), len(oligo.sequence) - 3)
    recovered = disassemble_oligo(damaged, chunk_size=32, rs_nsym=4)
    assert recovered is not None
    assert recovered.payload == payload


def test_oligo_disassembly_of_primer_trimmed_read() -> None:
    """Reads already trimmed of both primers still decode from offset zero."""
    payload = b"PRIMER_TRIMMED_READ_TEST_32B____"
    droplet = Droplet(seed=99, degree=1, chunk_indices=[0], payload=payload)
    oligo = assemble_oligo(droplet, rs_nsym=4)

    trimmed = oligo.sequence[len(oligo.fwd_primer) : -len(oligo.rev_primer)]
    recovered = disassemble_oligo(trimmed, chunk_size=32, rs_nsym=4)
    assert recovered is not None
    assert recovered.payload == payload
