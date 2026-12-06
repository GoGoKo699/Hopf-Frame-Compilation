"""Exact replay of the low-degree random translation and affine sign fixtures."""

from math import comb, isqrt


def bank_permutation(mask, offset):
    shifted = 0
    while mask:
        low = mask & -mask
        index = low.bit_length() - 1
        shifted |= 1 << (index ^ offset)
        mask ^= low
    return shifted


def verify_interpolation(p, r):
    size = 1 << p
    count = sum(comb(p, j) for j in range(r + 1))
    ball = [x for x in range(size) if x.bit_count() <= r]
    assert len(ball) == count
    coefficients = {}
    for x in ball:
        value = 1 << x
        for monomial, coefficient in coefficients.items():
            if monomial & x == monomial:
                value ^= coefficient
        coefficients[x] = value
    table = []
    for x in range(size):
        value = 0
        for monomial, coefficient in coefficients.items():
            if monomial & x == monomial:
                value ^= coefficient
        table.append(value)
        assert (value == 1 << x) == (x in ball)
    for x in range(size):
        matches = sum(
            bank_permutation(table[x ^ offset], offset) == 1 << x
            for offset in range(size)
        )
        assert matches == count


def verify_bent(p):
    size = 1 << p
    pair_mask = sum(1 << i for i in range(0, p, 2))
    spectrum = [
        (-1) ** ((x & (x >> 1) & pair_mask).bit_count() & 1)
        for x in range(size)
    ]
    for bit in range(p):
        step = 1 << bit
        for x in range(size):
            if x & step == 0:
                left, right = spectrum[x], spectrum[x | step]
                spectrum[x], spectrum[x | step] = left + right, left - right
    assert all(abs(value) == isqrt(size) for value in spectrum)


def verify_pauli(p):
    size = 1 << p
    preserving_pairs = 0
    for address_shift in range(size):
        possible_shifts = {
            (1 << x) ^ (1 << (x ^ address_shift)) for x in range(size)
        }
        for bank_z in range(1 << size):
            phases = [(bank_z >> x) & 1 for x in range(size)]
            affine = all(
                phases[x ^ y] == phases[x] ^ phases[y] ^ phases[0]
                for x in range(size) for y in range(size)
            )
            preserving_pairs += len(possible_shifts) == 1 and affine
    expected = 1 << (p + 1) if p >= 2 else 1 << (size + p)
    assert preserving_pairs == expected


if __name__ == "__main__":
    for arity in range(1, 7):
        for degree in range(arity + 1):
            verify_interpolation(arity, degree)
    for arity in range(2, 11, 2):
        verify_bent(arity)
    for arity in range(1, 4):
        verify_pauli(arity)
    print("Passed 27 interpolation tables, 5 flat Walsh spectra, 3 Pauli normalizers.")
