"""Galois Field GF(2^8) arithmetic implementation."""


# Primitive polynomial x^8 + x^4 + x^3 + x^2 + 1 (0x11D = 285)
PRIMITIVE_POLYNOMIAL = 0x11D
FIELD_SIZE = 256

EXP_TABLE = [0] * 512
LOG_TABLE = [0] * FIELD_SIZE


def _init_tables() -> None:
    x = 1
    for i in range(255):
        EXP_TABLE[i] = x
        LOG_TABLE[x] = i
        x <<= 1
        if x & 0x100:
            x ^= PRIMITIVE_POLYNOMIAL
    for i in range(255, 512):
        EXP_TABLE[i] = EXP_TABLE[i - 255]


_init_tables()


def gf_add(a: int, b: int) -> int:
    """Addition in GF(2^8) is bitwise XOR."""
    return a ^ b


def gf_sub(a: int, b: int) -> int:
    """Subtraction in GF(2^8) is bitwise XOR."""
    return a ^ b


def gf_mul(a: int, b: int) -> int:
    """Multiplication in GF(2^8) using log/exp tables."""
    if a == 0 or b == 0:
        return 0
    return EXP_TABLE[LOG_TABLE[a] + LOG_TABLE[b]]


def gf_div(a: int, b: int) -> int:
    """Division in GF(2^8)."""
    if b == 0:
        raise ZeroDivisionError("Division by zero in GF(2^8)")
    if a == 0:
        return 0
    return EXP_TABLE[(LOG_TABLE[a] - LOG_TABLE[b] + 255) % 255]


def gf_inv(a: int) -> int:
    """Multiplicative inverse in GF(2^8)."""
    if a == 0:
        raise ZeroDivisionError("Zero has no multiplicative inverse")
    return EXP_TABLE[255 - LOG_TABLE[a]]


def gf_pow(a: int, power: int) -> int:
    """Exponentiation in GF(2^8)."""
    if power == 0:
        return 1
    if a == 0:
        return 0
    return EXP_TABLE[(LOG_TABLE[a] * power) % 255]


def poly_scale(poly: list[int], scalar: int) -> list[int]:
    """Multiply a polynomial by a scalar in GF(2^8)."""
    return [gf_mul(coeff, scalar) for coeff in poly]


def poly_add(poly1: list[int], poly2: list[int]) -> list[int]:
    """Add two polynomials in GF(2^8)."""
    length = max(len(poly1), len(poly2))
    res = [0] * length
    p1_padded = [0] * (length - len(poly1)) + poly1
    p2_padded = [0] * (length - len(poly2)) + poly2
    for i in range(length):
        res[i] = gf_add(p1_padded[i], p2_padded[i])
    # strip leading zeros except single constant
    while len(res) > 1 and res[0] == 0:
        res.pop(0)
    return res


def poly_mul(poly1: list[int], poly2: list[int]) -> list[int]:
    """Multiply two polynomials in GF(2^8)."""
    res = [0] * (len(poly1) + len(poly2) - 1)
    for i, c1 in enumerate(poly1):
        for j, c2 in enumerate(poly2):
            res[i + j] = gf_add(res[i + j], gf_mul(c1, c2))
    return res


def poly_eval(poly: list[int], x: int) -> int:
    """Evaluate polynomial at x using Horner's method."""
    result = 0
    for coeff in poly:
        result = gf_add(gf_mul(result, x), coeff)
    return result
