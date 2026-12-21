"""Tests for the biochemical screening loop inside DNAStorageCodec.encode."""

import pytest

from dna_storage_codec.codec import DNAStorageCodec


def test_encode_gives_up_on_unsatisfiable_constraints() -> None:
    """The default primers contain 'CC' and 'TT', so no oligo can meet max_homopolymer=1.

    Encoding used to spin forever here; it must raise instead.
    """
    codec = DNAStorageCodec(max_homopolymer=1)
    with pytest.raises(ValueError, match="consecutive attempts"):
        codec.encode(b"hello", max_consecutive_rejections=50)


def test_encode_rejection_counter_resets_on_success() -> None:
    """Isolated rejections in a normal run must not trip the guard."""
    codec = DNAStorageCodec(chunk_size=16)
    payload = bytes(range(200))
    oligos, metadata = codec.encode(payload, redundancy=1.5, max_consecutive_rejections=200)
    reads = [o.sequence for o in oligos]
    assert codec.decode(reads, total_chunks=metadata.total_chunks) == payload
