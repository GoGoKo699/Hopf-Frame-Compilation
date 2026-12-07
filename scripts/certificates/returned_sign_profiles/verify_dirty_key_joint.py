"""Finite checks for the native basis-transition and affine key-cover bounds."""

from functools import reduce
from itertools import product
from operator import xor
import random

import numpy as np


OMEGA = np.exp(1j * np.pi / 4)


def coefficients(values, modulus):
    result = list(map(int, values))
    pivots = len(result).bit_length() - 1
    for bit in range(pivots):
        for word in range(len(result)):
            if (word >> bit) & 1:
                result[word] = (result[word] - result[word ^ (1 << bit)]) % modulus
    return result


def degree(values, modulus):
    return max((i.bit_count() for i, c in enumerate(coefficients(values, modulus)) if c), default=0)


def test_one_stage(labels, phases):
    assert len(set(labels)) == len(labels)
    width = len(labels).bit_length() - 1
    for bit in range(width):
        assert degree((int(label) >> bit & 1 for label in labels), 2) <= 2
    for modulus, bound in ((2, 1), (4, 3), (8, 5)):
        assert degree(phases, modulus) <= bound


def apply_clifford(matrix, gate, a, b):
    words = np.arange(matrix.shape[0])
    if gate == "H":
        zero = words[(words >> a & 1) == 0]
        one = zero ^ (1 << a)
        old_zero, old_one = matrix[zero].copy(), matrix[one].copy()
        matrix[zero] = (old_zero + old_one) / np.sqrt(2)
        matrix[one] = (old_zero - old_one) / np.sqrt(2)
    elif gate == "S":
        matrix[words >> a & 1 == 1] *= 1j
    else:
        matrix[:] = matrix[words ^ ((words >> a & 1) << b)]


def clifford_gates(rng, width, length, monomial=False):
    kinds = ("S", "CNOT") if monomial else ("H", "S", "CNOT")
    for _ in range(length):
        a, b = rng.sample(range(width), 2)
        yield rng.choice(kinds), a, b


def monomial_data(matrix):
    columns = np.arange(matrix.shape[1])
    labels = np.argmax(np.abs(matrix), axis=0)
    amplitudes = matrix[labels, columns]
    if not np.allclose(np.abs(amplitudes), 1, atol=2e-13):
        return None
    phases = np.rint(np.angle(amplitudes / amplitudes[0]) * 4 / np.pi).astype(int) % 8
    assert np.allclose(amplitudes / amplitudes[0], OMEGA ** phases, atol=2e-13)
    return labels, phases


def native_one_bands(rng):
    width = 3
    words = np.arange(1 << width)
    checked = 0
    for run in range(900):
        matrix = np.eye(1 << width, dtype=complex)
        for gate in clifford_gates(rng, width, 6, monomial=(run % 5 == 0)):
            apply_clifford(matrix, *gate)
        phase = sum(rng.choice((1, -1, 0)) * (words >> bit & 1) for bit in range(width))
        matrix *= (OMEGA ** phase)[:, None]
        for gate in clifford_gates(rng, width, 6, monomial=(run % 5 == 0)):
            apply_clifford(matrix, *gate)
        data = monomial_data(matrix)
        if data is not None:
            test_one_stage(*data)
            checked += 1
    assert checked >= 180
    return checked


def exact_clean_toffoli():
    """Realize the seven CCZ parities on distinct physical wires in one T layer."""
    width = 7
    matrix = np.eye(1 << width, 8, dtype=complex)
    apply_clifford(matrix, "H", 2, 0)
    masks = ((0, 1), (0, 2), (1, 2), (0, 1, 2))
    writes = [("CNOT", bit, 3 + i) for i, mask in enumerate(masks) for bit in mask]
    for gate in writes:
        apply_clifford(matrix, *gate)
    words = np.arange(1 << width)
    signs = (1, 1, 1, -1, -1, -1, 1)
    phase = sum(sign * (words >> bit & 1) for bit, sign in enumerate(signs))
    matrix *= (OMEGA ** phase)[:, None]
    for gate in reversed(writes):
        apply_clifford(matrix, *gate)
    apply_clifford(matrix, "H", 2, 0)
    assert np.max(np.abs(matrix[8:])) < 2e-13
    labels, phases = monomial_data(matrix[:8])
    assert list(labels) == [word ^ (4 if word & 3 == 3 else 0) for word in range(8)]
    assert not np.any(phases)
    test_one_stage(labels, phases)


def tested_stage_composition(rng):
    width = 9
    words = tuple(range(1 << width))
    checked = 0
    for _ in range(40):
        labels = list(words)
        phases = [0] * len(words)
        for depth in range(1, 6):
            a, b, c = rng.sample(range(width), 3)
            terms = [(rng.choice((1, -1)), rng.randrange(1, 1 << width)) for _ in range(12)]
            stage_labels = [word ^ (((word >> a & 1) & (word >> b & 1)) << c) for word in words]
            stage_phases = [sum(sign * ((mask & word).bit_count() % 2) for sign, mask in terms) % 8 for word in words]
            test_one_stage(stage_labels, stage_phases)
            phases = [(old + stage_phases[label]) % 8 for old, label in zip(phases, labels)]
            labels = [stage_labels[label] for label in labels]
            for bit in range(width):
                assert degree((label >> bit & 1 for label in labels), 2) <= 2 ** depth
            for modulus, factor in ((2, 1), (4, 3), (8, 5)):
                assert degree(phases, modulus) <= factor * 2 ** (depth - 1)
            checked += 1
    return checked


def affine_fixture(rng, width):
    rows = [1 << bit for bit in range(width)]
    for _ in range(7 * width):
        a, b = rng.sample(range(width), 2)
        rows[a] ^= rows[b]
    return tuple(rows), rng.randrange(1 << width)


def image(word, rows, offset):
    return reduce(xor, (((word & row).bit_count() % 2) << bit for bit, row in enumerate(rows)), offset)


def test_covers(rng):
    checks = 0
    for key_bits, keys in product((2, 3, 4), (1, 2, 3)):
        width = key_bits * keys
        mask = (1 << key_bits) - 1
        for charts in range(1, key_bits + 1):
            t = key_bits // charts
            for _ in range(5):
                frames = [affine_fixture(rng, width) for _ in range(charts)]
                common_count = 0
                for word in range(1 << width):
                    outputs = [image(word, *frame) for frame in frames]
                    if all(out >> (key_bits * key) & mask for key in range(keys) for out in outputs):
                        common_count += 1
                assert common_count * (1 << t) ** (keys * charts) >= (1 << width) * ((1 << t) - 1) ** (keys * charts)
                checks += 1
    return checks


def main():
    rng = random.Random(20261207)
    print(f"{native_one_bands(rng)} exact monomial one-band fixtures")
    exact_clean_toffoli()
    print("One physical T layer with four returned clean cells checked on all eight Toffoli columns")
    print(f"{tested_stage_composition(rng)} randomized composition bounds")
    print(f"{test_covers(rng)} affine no-hit counts")


if __name__ == "__main__":
    main()
