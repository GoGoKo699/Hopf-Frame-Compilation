"""Finite graph-basis tests for cubic feedback, with every input column."""

from itertools import combinations

import numpy as np


def walsh(m):
    matrix = np.ones((1, 1))
    for _ in range(m):
        matrix = np.kron(matrix, [[1, 1], [1, -1]])
    return matrix / np.sqrt(1 << m)


def cubic_sign(x):
    return 1 - 2 * ((x & 7) == 7)


def check_columns(word, graph, phases, signs, offset):
    x = np.arange(len(signs))
    np.testing.assert_allclose(word @ graph, graph * phases, atol=1e-12)
    derivative = signs * signs[x ^ offset]
    np.testing.assert_allclose(signs[:, None] * word * signs, word * derivative, atol=1e-12)


def pauli_peak(word, bit, fourier):
    """Largest absolute normalized Pauli coefficient of K Z_bit K†."""
    x = np.arange(len(word))
    z = 1 - 2 * ((x >> bit) & 1)
    image = (word * z) @ word.conj().T
    diagonals = image[x[:, None] ^ x, x]
    return np.max(np.abs(diagonals @ fourier)) / np.sqrt(len(x))


def check_radical():
    # h = x0 x1 x2. The third polar radical is span(e3, e4).
    x = np.arange(32)
    signs = cubic_sign(x)
    fourier = walsh(5)
    graph = signs[:, None] * fourier
    characters = np.sign(fourier)
    shifts = [signs[:, None] * np.eye(32)[x ^ t] * signs for t in x]
    passed = rejected = 0
    for t, u in combinations(range(32), 2):
        word = (shifts[t] + 1j * shifts[u]) / np.sqrt(2)
        phases = (characters[t] + 1j * characters[u]) / np.sqrt(2)
        bit = (t ^ u).bit_length() - 1
        peak = pauli_peak(word, bit, fourier)
        if (t ^ u) & 7:
            # The word is graph-diagonal but sends this Z outside the Pauli group.
            np.testing.assert_allclose(word @ graph, graph * phases, atol=1e-12)
            assert abs(peak - 0.5) < 1e-12
            rejected += 1
        else:
            # A Clifford shift times a pi/4 Pauli rotation.
            check_columns(word, graph, phases, signs, t)
            assert abs(peak - 1) < 1e-12
            passed += 1
    assert (passed, rejected) == (48, 448)

    # A Hermitian Clifford readout, with four nonzero shifts in each column.
    cz = 1 - 2 * ((x & 24) == 24)
    mixer = (fourier * cz) @ fourier
    for t in range(8):
        word = shifts[t] @ mixer
        np.testing.assert_allclose(word, word.conj().T, atol=1e-12)
        rows, cols = np.nonzero(np.abs(word) > 1e-12)
        assert set(rows ^ cols) == {t ^ r for r in (0, 8, 16, 24)}
        check_columns(word, graph, characters[t] * cz, signs, t)
    print(f"Two-shift supports: {passed} Clifford, {rejected} excluded. Dense radical cosets: 8.")


def check_two_banks():
    x = np.arange(64)
    signs = cubic_sign(x) * cubic_sign(x >> 3)
    fourier = walsh(6)
    graph = signs[:, None] * fourier
    d = 1 | 16 | 32  # One bit in the first bank and two in the second.
    eye = np.eye(64)
    mixer = (eye + 1j * eye[x ^ d]) / np.sqrt(2)
    overlaps = np.diag(graph.T @ mixer @ graph)
    leakage = mixer @ graph - graph * overlaps
    np.testing.assert_allclose(np.sum(abs(leakage) ** 2, axis=0), 15 / 32, atol=1e-12)

    # Forcing graph diagonality by conjugation loses the Clifford property.
    dressed = signs[:, None] * mixer * signs
    phases = (1 + 1j * np.sign(fourier[d])) / np.sqrt(2)
    np.testing.assert_allclose(dressed @ graph, graph * phases, atol=1e-12)
    assert abs(pauli_peak(dressed, 0, fourier) - 0.25) < 1e-12
    print("Asymmetric two-bank mixing: squared leakage 15/32 on all 64 columns.")


if __name__ == "__main__":
    check_radical()
    check_two_banks()
