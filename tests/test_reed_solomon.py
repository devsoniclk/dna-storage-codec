"""Tests for systematic Reed-Solomon error correction codec over GF(2^8)."""

import pytest

from dna_storage_codec.reed_solomon import (
    ReedSolomonError,
    rs_calc_syndromes,
    rs_decode,
    rs_encode,
    rs_generator_poly,
)


def test_rs_generator_poly() -> None:
    """Test generation of RS generator polynomial."""
    g4 = rs_generator_poly(4)
    assert len(g4) == 5  # degree 4 polynomial has 5 coefficients
    assert g4[0] == 1


def test_rs_encode_and_clean_decode() -> None:
    """Uncorrupted message passes through encode/decode unaltered."""
    msg = b"Hello, molecular DNA storage!"
    nsym = 6
    encoded = rs_encode(msg, nsym)
    assert len(encoded) == len(msg) + nsym
    assert encoded.startswith(msg)

    syndromes = rs_calc_syndromes(list(encoded), nsym)
    assert max(syndromes) == 0

    decoded = rs_decode(encoded, nsym)
    assert decoded == msg


def test_rs_corrects_single_and_multiple_errors() -> None:
    """RS(N, K) should correct up to nsym // 2 byte errors."""
    msg = b"Crucial DNA payload addressing byte block"
    nsym = 6  # Can correct up to 3 corrupted bytes
    encoded = bytearray(rs_encode(msg, nsym))

    # Introduce 1 error in payload
    corrupted_1 = bytearray(encoded)
    corrupted_1[5] ^= 0x7F
    assert rs_decode(bytes(corrupted_1), nsym) == msg

    # Introduce 2 errors (one in payload, one in parity)
    corrupted_2 = bytearray(encoded)
    corrupted_2[2] ^= 0x33
    corrupted_2[-1] ^= 0x55
    assert rs_decode(bytes(corrupted_2), nsym) == msg

    # Introduce 3 errors (maximum capacity for nsym=6)
    corrupted_3 = bytearray(encoded)
    corrupted_3[0] ^= 0x11
    corrupted_3[10] ^= 0x22
    corrupted_3[20] ^= 0x44
    assert rs_decode(bytes(corrupted_3), nsym) == msg


def test_rs_fails_on_excessive_errors() -> None:
    """RS decoding fails when error count strictly exceeds nsym // 2."""
    msg = b"Short string"
    nsym = 4  # Capacity is 2 errors
    encoded = bytearray(rs_encode(msg, nsym))

    # Inject 3 errors (> 2)
    encoded[0] ^= 0x01
    encoded[1] ^= 0x02
    encoded[2] ^= 0x04

    with pytest.raises(ReedSolomonError):
        rs_decode(bytes(encoded), nsym)


def test_rs_edge_cases() -> None:
    """Test nsym=0 and empty message handling."""
    msg = b"Zero parity"
    assert rs_encode(msg, 0) == msg
    assert rs_decode(msg, 0) == msg

    with pytest.raises(ReedSolomonError):
        rs_decode(b"abc", 5)  # msg shorter than nsym
