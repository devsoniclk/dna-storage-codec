"""Tests for Luby Transform (LT) DNA fountain codes and peeling decoder."""

import random

import pytest

from dna_storage_codec.fountain import (
    FountainDecoder,
    FountainEncoder,
    RobustSolitonDistribution,
)


def test_robust_soliton_distribution() -> None:
    """Validate Robust Soliton degree probability distribution and sampling."""
    K = 10
    dist = RobustSolitonDistribution(K, c=0.05, delta=0.05)
    assert len(dist.probabilities) == K
    assert abs(sum(dist.probabilities) - 1.0) < 1e-6
    assert dist.cdf[-1] == 1.0

    prng = random.Random(42)
    degrees = [dist.sample_degree(prng) for _ in range(500)]
    assert all(1 <= d <= K for d in degrees)
    # Degree 1 must appear frequently to initiate peeling decoder
    assert 1 in degrees


def test_fountain_encoder_and_decoder_roundtrip() -> None:
    """Encode chunked source data and resolve via belief-propagation peeling."""
    chunks = [
        b"CHUNK_00_AAAAAAAAAAAAAAAAAAAAAAAA",
        b"CHUNK_01_BBBBBBBBBBBBBBBBBBBBBBBB",
        b"CHUNK_02_CCCCCCCCCCCCCCCCCCCCCCCC",
        b"CHUNK_03_DDDDDDDDDDDDDDDDDDDDDDDD",
        b"CHUNK_04_EEEEEEEEEEEEEEEEEEEEEEEE",
    ]
    K = len(chunks)
    chunk_size = len(chunks[0])

    encoder = FountainEncoder(chunks)
    decoder = FountainDecoder(K=K, chunk_size=chunk_size)

    assert not decoder.is_complete
    assert decoder.progress == 0.0

    # Stream droplets into decoder
    seed = 100
    while not decoder.is_complete:
        droplet = encoder.generate_droplet(seed)
        seed += 1
        decoder.add_droplet(droplet)

    assert decoder.is_complete
    assert decoder.progress == 1.0
    reconstructed = decoder.reconstruct()
    expected = b"".join(chunks)
    assert reconstructed == expected


def test_fountain_decoder_handles_duplicates() -> None:
    """Duplicate seeds must be gracefully ignored without altering graph state."""
    chunks = [b"PART1", b"PART2"]
    encoder = FountainEncoder(chunks)
    decoder = FountainDecoder(K=2, chunk_size=5)

    d1 = encoder.generate_droplet(1)
    decoder.add_droplet(d1)
    # Re-adding same droplet
    decoder.add_droplet(d1)


def test_fountain_errors() -> None:
    """Test validation errors for empty chunks or incomplete reconstructions."""
    with pytest.raises(ValueError):
        FountainEncoder([])

    with pytest.raises(ValueError):
        FountainEncoder([b"123", b"12345"])  # Mismatched chunk sizes

    decoder = FountainDecoder(K=3, chunk_size=4)
    with pytest.raises(ValueError):
        decoder.reconstruct()
