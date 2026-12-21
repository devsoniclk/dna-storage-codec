"""Tests for DNAStorageCodec constructor parameter validation."""

import pytest

from dna_storage_codec.codec import DNAStorageCodec


@pytest.mark.parametrize(
    "kwargs",
    [
        {"chunk_size": 0},
        {"chunk_size": -8},
        {"rs_nsym": -1},
        # 4 seed bytes + 248 payload bytes + 4 parity bytes = 256 > 255 (GF(2^8) limit)
        {"chunk_size": 248, "rs_nsym": 4},
        {"max_homopolymer": 0},
        {"min_gc": 70.0, "max_gc": 30.0},
        {"min_gc": -5.0},
        {"max_gc": 120.0},
    ],
)
def test_codec_rejects_unusable_parameters(kwargs: dict) -> None:
    """Parameters that hang encoding or break Reed-Solomon must fail fast."""
    with pytest.raises(ValueError):
        DNAStorageCodec(**kwargs)


def test_codec_accepts_largest_reed_solomon_codeword() -> None:
    """A 255 byte codeword (4 + 247 + 4) is the largest GF(2^8) allows and is accepted."""
    codec = DNAStorageCodec(chunk_size=247, rs_nsym=4)
    assert codec.chunk_size == 247
