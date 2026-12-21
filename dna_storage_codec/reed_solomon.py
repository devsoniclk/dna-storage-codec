"""Systematic Reed-Solomon error correction codec over GF(2^8)."""


from dna_storage_codec.galois import (
    gf_add,
    gf_div,
    gf_inv,
    gf_mul,
    gf_pow,
    poly_mul,
)

# Error positions are identified by powers of alpha, which repeat after 255 steps,
# so a GF(2^8) Reed-Solomon codeword can be at most 255 symbols long.
MAX_CODEWORD_LENGTH = 255


class ReedSolomonError(Exception):
    """Raised when Reed-Solomon decoding fails due to excessive errors."""


def rs_generator_poly(nsym: int) -> list[int]:
    """Generate generator polynomial g(x) = product_{i=0}^{nsym-1} (x - alpha^i)."""
    g = [1]
    for i in range(nsym):
        g = poly_mul(g, [1, gf_pow(2, i)])
    return g


def rs_encode(msg: bytes, nsym: int) -> bytes:
    """Systematically encode message bytes with nsym parity bytes."""
    if nsym <= 0:
        return msg
    if len(msg) + nsym > MAX_CODEWORD_LENGTH:
        raise ValueError(
            f"Codeword of {len(msg) + nsym} bytes ({len(msg)} message + {nsym} parity) "
            f"exceeds the GF(2^8) limit of {MAX_CODEWORD_LENGTH} bytes"
        )
    msg_list = list(msg)
    gen = rs_generator_poly(nsym)
    remainder = [0] * nsym
    for byte in msg_list:
        coef = gf_add(byte, remainder[0] if remainder else 0)
        remainder = remainder[1:] + [0]
        if coef != 0:
            for j in range(nsym):
                remainder[j] = gf_add(remainder[j], gf_mul(gen[j + 1], coef))
    return bytes(msg_list + remainder)


def rs_calc_syndromes(codeword: list[int], nsym: int) -> list[int]:
    """Calculate syndromes S_0 ... S_{nsym-1} where S_i = sum_j codeword[j]*(alpha^i)^(N-1-j)."""
    synd = []
    N = len(codeword)
    for i in range(nsym):
        alpha_i = gf_pow(2, i)
        val = 0
        for j in range(N):
            val = gf_add(gf_mul(val, alpha_i), codeword[j])
        synd.append(val)
    return synd


def rs_decode(msg: bytes, nsym: int) -> bytes:
    """Decode and correct up to nsym // 2 errors in message with parity."""
    if nsym <= 0:
        return msg
    codeword = list(msg)
    N = len(codeword)
    if N <= nsym:
        raise ReedSolomonError("Codeword length must exceed parity symbol count")
    if N > MAX_CODEWORD_LENGTH:
        raise ReedSolomonError(
            f"Codeword length {N} exceeds the GF(2^8) limit of {MAX_CODEWORD_LENGTH} bytes"
        )

    syndromes = rs_calc_syndromes(codeword, nsym)
    if max(syndromes) == 0:
        return bytes(codeword[:-nsym])

    # Berlekamp-Massey
    C = [1]
    B = [1]
    L = 0
    m = 1
    b = 1
    for n in range(nsym):
        d = syndromes[n]
        for i in range(1, L + 1):
            if i < len(C):
                d = gf_add(d, gf_mul(C[i], syndromes[n - i]))
        if d == 0:
            m += 1
        else:
            T = list(C)
            scale = gf_div(d, b)
            shifted_B = [0] * m + B
            max_len = max(len(C), len(shifted_B))
            new_C = [0] * max_len
            for i in range(len(C)):
                new_C[i] = gf_add(new_C[i], C[i])
            for i in range(len(shifted_B)):
                new_C[i] = gf_add(new_C[i], gf_mul(scale, shifted_B[i]))
            if 2 * L <= n:
                L = n + 1 - L
                B = T
                b = d
                m = 1
            else:
                m += 1
            C = new_C

    while len(C) > 1 and C[-1] == 0:
        C.pop()

    num_errs = len(C) - 1
    if num_errs > nsym // 2:
        raise ReedSolomonError(f"Too many errors to correct: {num_errs} > {nsym // 2}")

    # Chien search
    found_pos = []
    found_X = []
    for p in range(N):
        k = N - 1 - p
        X = gf_pow(2, k)
        x_inv = gf_inv(X)
        val = 0
        cur = 1
        for coeff in C:
            val = gf_add(val, gf_mul(coeff, cur))
            cur = gf_mul(cur, x_inv)
        if val == 0:
            found_pos.append(p)
            found_X.append(X)

    if len(found_pos) != num_errs:
        raise ReedSolomonError(f"Chien search located {len(found_pos)} roots, expected {num_errs}")

    # Forney algorithm: Omega(x) = S(x) * C(x) mod x^nsym
    omega = [0] * nsym
    for i in range(nsym):
        for j in range(len(C)):
            if i + j < nsym:
                omega[i + j] = gf_add(omega[i + j], gf_mul(syndromes[i], C[j]))

    for p, X in zip(found_pos, found_X):
        x_inv = gf_inv(X)
        omega_val = 0
        cur = 1
        for coeff in omega:
            omega_val = gf_add(omega_val, gf_mul(coeff, cur))
            cur = gf_mul(cur, x_inv)

        c_prime = 0
        for i in range(1, len(C), 2):
            c_prime = gf_add(c_prime, gf_mul(C[i], gf_pow(x_inv, i - 1)))

        if c_prime == 0:
            raise ReedSolomonError("Singular derivative encountered in Forney algorithm")

        mag = gf_mul(X, gf_div(omega_val, c_prime))
        codeword[p] ^= mag

    post_synd = rs_calc_syndromes(codeword, nsym)
    if max(post_synd) != 0:
        raise ReedSolomonError("Syndromes remain non-zero following correction")

    return bytes(codeword[:-nsym])
