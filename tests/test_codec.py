"""Tests for unified DNAStorageCodec end-to-end encoding and decoding."""

import hashlib
import os

import pytest

from dna_storage_codec.codec import DNAStorageCodec


def test_codec_encode_and_decode_roundtrip_small() -> None:
    """Test small payload round-trip encoding and bit-exact recovery."""
    data = b"Hello, Synthetic Molecular Archival Storage!"
    codec = DNAStorageCodec(chunk_size=16, rs_nsym=4)

    oligos, metadata = codec.encode(data, redundancy=1.5)
    assert len(oligos) > 0
    assert metadata.original_size_bytes == len(data)
    assert metadata.sha256_checksum == hashlib.sha256(data).hexdigest()
    assert metadata.screening_efficiency > 0.0

    reads = [o.sequence for o in oligos]
    recovered = codec.decode(reads, total_chunks=metadata.total_chunks)
    assert recovered == data


def test_codec_encode_and_decode_binary_payload() -> None:
    """Test random binary payload round-trip across multiple chunks."""
    payload = os.urandom(256)
    codec = DNAStorageCodec(chunk_size=32, rs_nsym=4)

    oligos, metadata = codec.encode(payload, redundancy=1.6)
    reads = [o.sequence for o in oligos]

    recovered = codec.decode(reads, total_chunks=metadata.total_chunks)
    assert recovered == payload


def test_codec_decode_without_chunk_count_raises() -> None:
    """K is not stored in the oligos, so decode must not guess it and return wrong bytes."""
    payload = bytes(range(256)) * 2
    codec = DNAStorageCodec(chunk_size=32, rs_nsym=4)
    oligos, _metadata = codec.encode(payload, redundancy=1.5)
    reads = [o.sequence for o in oligos]

    with pytest.raises(ValueError, match="total_chunks"):
        codec.decode(reads)


def test_codec_resilience_to_packet_loss() -> None:
    """Fountain codes allow exact recovery even when random oligos are dropped."""
    payload = b"Robust molecular data preservation across centuries." * 5
    codec = DNAStorageCodec(chunk_size=32, rs_nsym=4)

    oligos, metadata = codec.encode(payload, redundancy=2.5)
    # Drop 20% of the generated oligos
    retained_count = int(len(oligos) * 0.8)
    dropped_reads = [o.sequence for o in oligos[:retained_count]]

    recovered = codec.decode(dropped_reads, total_chunks=metadata.total_chunks)
    assert recovered == payload


def test_codec_insufficient_reads_raises() -> None:
    """Decoding with insufficient reads raises ValueError."""
    payload = os.urandom(128)
    codec = DNAStorageCodec(chunk_size=16, rs_nsym=4)

    oligos, metadata = codec.encode(payload, redundancy=1.3)
    # Give only 1 read
    with pytest.raises(ValueError, match="Decoding failed"):
        codec.decode([oligos[0].sequence], total_chunks=metadata.total_chunks)

def test_codec_to_fasta_and_unpacking() -> None:
    data = b"Testing fasta export"
    codec = DNAStorageCodec(chunk_size=16, rs_nsym=4)
    result = codec.encode(data, redundancy=1.5)
    oligos, _metadata = result
    assert len(oligos) > 0
    fasta = result.to_fasta()
    assert ">oligo_" in fasta
    assert oligos[0].sequence in fasta
