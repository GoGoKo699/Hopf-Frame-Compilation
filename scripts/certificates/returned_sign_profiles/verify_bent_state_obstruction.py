"""Replay the finite identities used by the bent-state obstruction."""

import itertools
import math

import numpy as np


OMEGA = np.exp(1j * np.pi / 4)


def pairing(left, right, width):
    mask = (1 << width) - 1
    return (((left & (right >> width)) ^ ((left >> width) & right)) & mask).bit_count() & 1


def rk(rows):
    basis = {}
    for row in rows:
        while row:
            pivot = row.bit_length()
            if pivot not in basis:
                basis[pivot] = row
                break
            row ^= basis[pivot]
    return len(basis)


def pauli(state, label, width):
    mask = (1 << width) - 1
    x, z = label & mask, label >> width
    out = np.empty_like(state, dtype=complex)
    out[np.arange(len(state)) ^ x] = (1j ** ((x & z).bit_count())) * np.array(
        [(-1) ** ((z & j).bit_count()) for j in range(len(state))]
    ) * state
    return out


def walsh(state):
    out = state.copy()
    for step in (1 << j for j in range(len(state).bit_length() - 1)):
        pairs = out.reshape((-1, 2, step))
        lo, hi = pairs[:, 0].copy(), pairs[:, 1].copy()
        pairs[:, 0], pairs[:, 1] = (lo + hi) / math.sqrt(2), (lo - hi) / math.sqrt(2)
    return out


def cubic_profile(monomials, data_bits):
    size = 1 << data_bits
    return np.array([
        (-1) ** sum((value & term) == term for term in monomials)
        for value in range(size)
    ])


def phase_monomials(quadratics, r):
    return [
        (1 << j) | (term << r)
        for j, terms in enumerate(quadratics)
        for term in terms
    ]


def make_quadratics(r, rng):
    terms = [(1 << i) | (1 << j) for i, j in itertools.combinations(range(r), 2)]
    return [[term for term in terms if rng.integers(2)] for _ in range(r)]


def bent_state(r, quadratics):
    data_bits = 4 * r
    data_half = 2 * r
    mask = (1 << data_half) - 1
    u_mask = (1 << r) - 1
    def phase(index):
        x, y = index & mask, index >> data_half
        u, v = y & u_mask, y >> r
        q = sum(((sum((u & term) == term for term in terms) & 1) << j)
                for j, terms in enumerate(quadratics))
        image = u | ((v ^ q) << r)
        return (-1) ** ((x & image).bit_count())
    return np.array([phase(index) for index in range(1 << data_bits)], dtype=complex) / (1 << data_half)


def apply_probe(state, r):
    data_half = 2 * r
    magic_bit = 1 << (2 * data_half)
    low = np.arange(magic_bit) & ((1 << data_half) - 1)
    high = np.arange(magic_bit) >> data_half
    swapped = (low << data_half) | high
    a, b = walsh(state[:magic_bit])[swapped], walsh(state[magic_bit:])[swapped]
    return np.concatenate((b / OMEGA, a * OMEGA))


def axes_for_probe(r):
    data_half = 2 * r
    width = 2 * data_half + 1
    axes = []
    singleton = 1 << (2 * width - 1)
    for j in range(data_half):
        u = (1 << j) | (1 << (width + data_half + j))
        v = (1 << (data_half + j)) | (1 << (width + j))
        axes.extend([u ^ singleton, v ^ singleton])
        singleton ^= u ^ v
    return axes + [singleton]


def expected_tableau(label, r):
    data_half = 2 * r
    data_mask = (1 << (2 * data_half)) - 1
    width = 2 * data_half + 1
    half_mask = (1 << data_half) - 1
    x, z = label & data_mask, (label >> width) & data_mask
    def swap(value):
        return ((value & half_mask) << data_half) | (value >> data_half)
    magic_x = label & (1 << (width - 1))
    magic_z = label & (1 << (2 * width - 1))
    return (swap(z) | (swap(x) << width) | magic_x | magic_z) ^ (magic_x << width)


def rotation_word(state, axes, width, direction=1):
    for axis in (axes if direction == 1 else reversed(axes)):
        state = np.exp(1j * direction * np.pi / 8) * (
            np.cos(np.pi / 8) * state - 1j * direction * np.sin(np.pi / 8) * pauli(state, axis, width)
        )
    return state


def check_literal_native_probe(r, rng):
    axes = axes_for_probe(r)
    width = 4 * r + 1
    witness = next(label for label in range(1 << (2 * width))
                   if all(pairing(label, axis, width) for axis in axes))
    def dressed(state):
        return rotation_word(pauli(rotation_word(state, axes, width), witness, width), axes, width, -1)
    def quotient(state):
        return apply_probe(dressed(state), r)
    basis = np.zeros(1 << width, dtype=complex)
    basis[0] = 1
    q0 = quotient(basis)
    x = int(np.argmax(np.abs(q0)))
    assert np.isclose(abs(q0[x]), 1)
    z = 0
    for bit in range(width):
        basis = np.zeros(1 << width, dtype=complex)
        basis[1 << bit] = 1
        result = quotient(basis)
        character = result[x ^ (1 << bit)] / q0[x]
        assert np.isclose(abs(character.real), 1)
        z |= int(character.real < 0) << bit
    q = x | (z << width)
    assert all(pairing(q, axis, width) == 0 for axis in axes)
    scalar = q0[x] / (1j ** ((x & z).bit_count()))
    for _ in range(3):
        a = rng.normal(size=1 << width) + 1j * rng.normal(size=1 << width)
        a /= np.linalg.norm(a)
        assert np.allclose(quotient(a), scalar * pauli(a, q, width))
        actual = rotation_word(
            scalar * pauli(pauli(rotation_word(a, axes, width), witness, width), q, width),
            axes, width, -1,
        )
        assert np.allclose(actual, apply_probe(a, r))


def polar_rows(function, n):
    return [sum((((int(function[0]) ^ int(function[1 << i]) ^ int(function[1 << j])
                   ^ int(function[(1 << i) ^ (1 << j)])) & 1) << j) for j in range(n))
            for i in range(n)]


def check_derivatives(r, rng):
    tested = 0
    for _ in range(6):
        quadratics = make_quadratics(r, rng)
        coefficients = cubic_profile(phase_monomials(quadratics, r), 2 * r)
        a_rows = []
        for terms in quadratics:
            binary = (1 - cubic_profile(terms, r)) // 2
            a_rows.append(polar_rows(binary, r))
        n = 2 * r
        dim = 1 << n
        for delta in range(1, dim):
            derivative = coefficients * coefficients[np.arange(dim) ^ delta]
            binary = (1 - derivative) // 2
            rows = polar_rows(binary, n)
            a, b = delta & ((1 << r) - 1), delta >> r
            if b == 0:
                expected = [0] * r
                for j, local in enumerate(a_rows):
                    if a & (1 << j):
                        expected = [x ^ y for x, y in zip(expected, local)]
                assert [row >> r for row in rows[r:]] == expected
            else:
                expected = [sum((((row & b).bit_count() & 1) << j) for j, row in enumerate(local))
                            for local in a_rows]
                assert [row >> r for row in rows[:r]] == expected
            coeff = np.abs(walsh(derivative.astype(float)) / math.sqrt(dim))
            assert np.all((coeff < 1e-12) | np.isclose(coeff, math.pow(2, -rk(rows) / 2)))
            tested += 1
    return tested


def main():
    rng = np.random.default_rng(271828)
    for r in (1, 2, 3):
        for _ in range(5):
            data = bent_state(r, make_quadratics(r, rng))
            state = np.concatenate((data, data * OMEGA)) / math.sqrt(2)
            assert np.allclose(apply_probe(state, r), state)
    for r in (1, 2, 4, 8, 16, 32):
        axes = axes_for_probe(r)
        width = 4 * r + 1
        assert len(axes) == width == rk(axes)
        assert all(pairing(a, b, width) == 0 for a, b in itertools.combinations(axes, 2))
        for j in range(2 * width):
            label = 1 << j
            image = label
            for axis in axes:
                if pairing(image, axis, width):
                    image ^= axis
            assert image == expected_tableau(label, r)
    for r in (1, 2):
        check_literal_native_probe(r, rng)
    tested = sum(check_derivatives(r, rng) for r in (2, 3, 4))
    print(f"Passed 15 bent identities, 6 native tableaux, 6 literal dressed-Pauli checks, {tested} derivative/Walsh checks.")


if __name__ == '__main__':
    main()
