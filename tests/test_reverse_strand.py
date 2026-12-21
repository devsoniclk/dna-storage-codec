"""Tests for decoding reads sequenced from the reverse (complementary) strand."""

from dna_storage_codec.biochemical import reverse_complement
from dna_storage_codec.codec import DNAStorageCodec
from dna_storage_codec.fountain import Droplet
from dna_storage_codec.oligo import assemble_oligo, disassemble_read


def test_disassemble_read_accepts_reverse_complement() -> None:
    payload = b"REVERSE_STRAND_READ_TEST_32B____"
    droplet = Droplet(seed=31337, degree=1, chunk_indices=[0], payload=payload)
    oligo = assemble_oligo(droplet, rs_nsym=4)

    for read in (oligo.sequence, reverse_complement(oligo.sequence)):
        recovered = disassemble_read(read, chunk_size=32, rs_nsym=4)
        assert recovered is not None
        assert recovered.seed == 31337
        assert recovered.payload == payload


def test_disassemble_read_ignores_unanchored_garbage() -> None:
    """Without either primer orientation present, no reverse strand parse is attempted."""
    assert disassemble_read("ACGT" * 60, chunk_size=32, rs_nsym=4) is None


def test_codec_decodes_mixed_orientation_reads() -> None:
    """Sequencers report both strands; every read must count toward recovery."""
    payload = bytes(range(256)) * 2
    codec = DNAStorageCodec(chunk_size=32, rs_nsym=4)
    oligos, metadata = codec.encode(payload, redundancy=1.5)

    reads = [
        reverse_complement(o.sequence) if i % 2 else o.sequence for i, o in enumerate(oligos)
    ]
    assert codec.decode(reads, total_chunks=metadata.total_chunks) == payload

    all_reverse = [reverse_complement(o.sequence) for o in oligos]
    assert codec.decode(all_reverse, total_chunks=metadata.total_chunks) == payload
