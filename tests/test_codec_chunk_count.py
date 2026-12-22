"""decode() rejects chunk counts that no set of reads could satisfy."""

import pytest

from dna_storage_codec.codec import DNAStorageCodec

DATA = b"chunk count bounds " * 6


@pytest.fixture(scope="module")
def pool():
    codec = DNAStorageCodec()
    encoded = codec.encode(DATA, redundancy=1.5)
    return codec, [o.sequence for o in encoded.oligos], encoded.metadata.total_chunks


@pytest.mark.parametrize("total_chunks", [0, -3])
def test_decode_rejects_non_positive_chunk_count(pool, total_chunks: int) -> None:
    codec, reads, _ = pool
    with pytest.raises(ValueError, match="total_chunks must be at least 1"):
        codec.decode(reads, total_chunks=total_chunks)


def test_decode_rejects_more_chunks_than_reads(pool) -> None:
    """Each read gives at most one equation, so K chunks need at least K reads."""
    codec, reads, _ = pool
    with pytest.raises(ValueError, match="at least"):
        codec.decode(reads, total_chunks=len(reads) + 1)


def test_huge_chunk_count_fails_fast_without_allocating(pool) -> None:
    """A FASTA header claiming _K_ in the billions must not exhaust memory."""
    codec, reads, _ = pool
    with pytest.raises(ValueError, match="at least"):
        codec.decode(reads, total_chunks=10**12)


def test_exact_number_of_reads_is_still_accepted(pool) -> None:
    codec, reads, k = pool
    assert codec.decode(reads, total_chunks=k) == DATA
