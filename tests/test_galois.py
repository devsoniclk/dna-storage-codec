"""Tests for Galois Field GF(2^8) arithmetic operations."""

import pytest

from dna_storage_codec.galois import (
    gf_add,
    gf_div,
    gf_inv,
    gf_mul,
    gf_pow,
    gf_sub,
    poly_mul,
)


def test_gf_addition_and_subtraction() -> None:
    """GF(2^8) addition and subtraction are identical to bitwise XOR."""
    assert gf_add(0x57, 0x83) == 0x57 ^ 0x83
    assert gf_sub(0x57, 0x83) == 0x57 ^ 0x83
    assert gf_add(0, 0xFF) == 0xFF
    assert gf_add(0xAA, 0xAA) == 0


def test_gf_multiplication_properties() -> None:
    """Test multiplication identity, annihilator, and field consistency."""
    assert gf_mul(0, 42) == 0
    assert gf_mul(42, 0) == 0
    assert gf_mul(1, 42) == 42
    assert gf_mul(42, 1) == 42

    # Commutativity
    assert gf_mul(0x53, 0xCA) == gf_mul(0xCA, 0x53)


def test_gf_division_and_inverse() -> None:
    """Test division and multiplicative inverse in GF(2^8)."""
    with pytest.raises(ZeroDivisionError):
        gf_div(10, 0)

    assert gf_div(0, 10) == 0

    for a in range(1, 256):
        inv_a = gf_inv(a)
        assert gf_mul(a, inv_a) == 1
        assert gf_div(a, a) == 1


def test_gf_pow() -> None:
    """Test exponentiation in GF(2^8)."""
    assert gf_pow(2, 0) == 1
    assert gf_pow(2, 1) == 2
    assert gf_pow(2, 8) == 0x11D ^ 0x100  # x^8 mod P(x) = 0x1D = 29
    assert gf_pow(0, 5) == 0


def test_poly_mul() -> None:
    """Test polynomial multiplication over GF(2^8)."""
    # (x + 1) * (x + 2)
    p1 = [1, 1]
    p2 = [1, 2]
    # x^2 + (1^2)x + (1*2) = x^2 + 3x + 2
    res = poly_mul(p1, p2)
    assert res == [1, 3, 2]

from dna_storage_codec.galois import poly_scale, poly_add, poly_eval

def test_poly_scale_and_add_and_eval() -> None:
    poly = [1, 2, 3]
    scaled = poly_scale(poly, 2)
    assert len(scaled) == 3
    assert poly_eval(poly, 0) == 3
    added = poly_add([1, 2], [1, 3])
    assert added == [1]  # 2 ^ 3 = 1
