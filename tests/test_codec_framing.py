"""Tests for length framing checks applied after fountain reconstruction."""

import pytest

from dna_storage_codec.codec import DNAStorageCodec


@pytest.mark.parametrize("k_offset", [-2, -1, 2])
def test_codec_decode_with_wrong_chunk_count_raises(k_offset: int) -> None:
    """A wrong K yields inconsistent length framing, which must not pass as success."""
    payload = bytes(range(256)) * 2
    codec = DNAStorageCodec(chunk_size=32, rs_nsym=4)
    oligos, metadata = codec.encode(payload, redundancy=2.0)
    reads = [o.sequence for o in oligos]

    with pytest.raises(ValueError):
        codec.decode(reads, total_chunks=metadata.total_chunks + k_offset)


def test_codec_roundtrip_sizes_on_chunk_boundaries() -> None:
    """Framing checks must accept every payload length, including exact chunk fits."""
    codec = DNAStorageCodec(chunk_size=16, rs_nsym=4)
    for size in (0, 1, 11, 12, 13, 28, 29):
        payload = bytes((i * 7 + 3) % 256 for i in range(size))
        oligos, metadata = codec.encode(payload, redundancy=1.5)
        reads = [o.sequence for o in oligos]
        assert codec.decode(reads, total_chunks=metadata.total_chunks) == payload
