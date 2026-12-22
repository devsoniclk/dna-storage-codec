"""Primers given in lowercase (soft masked) must still locate the payload."""

from dna_storage_codec.biochemical import DEFAULT_FWD_PRIMER, DEFAULT_REV_PRIMER, reverse_complement
from dna_storage_codec.codec import DNAStorageCodec
from dna_storage_codec.fountain import Droplet
from dna_storage_codec.oligo import assemble_oligo, disassemble_read

FWD = DEFAULT_FWD_PRIMER.lower()
REV = DEFAULT_REV_PRIMER.lower()


def test_disassemble_read_with_lowercase_primers() -> None:
    payload = bytes(range(32))
    droplet = Droplet(seed=77, degree=1, chunk_indices=[0], payload=payload)
    oligo = assemble_oligo(droplet, rs_nsym=4, fwd_primer=FWD, rev_primer=REV)

    # As synthesized, as a sequencer reports it (upper case) and from the other strand.
    for read in (oligo.sequence, oligo.sequence.upper(), reverse_complement(oligo.sequence)):
        recovered = disassemble_read(read, chunk_size=32, rs_nsym=4, fwd_primer=FWD, rev_primer=REV)
        assert recovered is not None
        assert recovered.seed == 77
        assert recovered.payload == payload


def test_codec_round_trip_with_lowercase_primers() -> None:
    codec = DNAStorageCodec(fwd_primer=FWD, rev_primer=REV)
    data = b"soft masked primers are still primers " * 4
    pool = codec.encode(data, redundancy=1.5)
    reads = [oligo.sequence.upper() for oligo in pool.oligos]
    assert codec.decode(reads, total_chunks=pool.metadata.total_chunks) == data
