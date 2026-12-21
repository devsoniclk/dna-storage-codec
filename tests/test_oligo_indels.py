"""Tests that reads damaged by insertions or deletions are rejected, not miscorrected."""

from dna_storage_codec.fountain import Droplet
from dna_storage_codec.oligo import assemble_oligo, disassemble_oligo

PAYLOAD = b"INDEL_MISCORRECTION_REGRESSION__"  # 32 bytes


def _oligo(seed: int):
    droplet = Droplet(seed=seed, degree=1, chunk_indices=[0], payload=PAYLOAD)
    return assemble_oligo(droplet, rs_nsym=4)


def test_insertion_in_payload_is_not_miscorrected() -> None:
    """This insertion shifts the tail into a word Reed-Solomon 'corrects' to the wrong data.

    The read keeps the right seed but would hand the fountain decoder a wrong payload,
    silently corrupting the whole file. Both primers are intact, so the length between
    them proves the read is damaged.
    """
    seq = _oligo(6).sequence
    read = seq[:150] + "A" + seq[150:]
    assert disassemble_oligo(read, chunk_size=32, rs_nsym=4) is None


def test_insertion_that_forges_a_seed_is_rejected() -> None:
    seq = _oligo(6).sequence
    read = seq[:115] + "T" + seq[115:]
    assert disassemble_oligo(read, chunk_size=32, rs_nsym=4) is None


def test_deletion_in_payload_is_rejected() -> None:
    seq = _oligo(6).sequence
    read = seq[:100] + seq[101:]
    assert disassemble_oligo(read, chunk_size=32, rs_nsym=4) is None


def test_intact_read_still_decodes() -> None:
    recovered = disassemble_oligo(_oligo(6).sequence, chunk_size=32, rs_nsym=4)
    assert recovered is not None
    assert recovered.seed == 6
    assert recovered.payload == PAYLOAD
