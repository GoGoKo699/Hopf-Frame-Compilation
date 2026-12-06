"""Finite checks for borrowed-mask convolution and compensated dirty sharpening."""

from itertools import product

import numpy as np
from numpy.polynomial import Chebyshev, Polynomial


def diff3_mask(mask, a, b, c):
    return sum(
        (-1) ** (3 - sum(selected))
        * (mask ^ (selected[0] * a) ^ (selected[1] * b) ^ (selected[2] * c))
        for selected in product(range(2), repeat=3)
    )


def unitary(rng, dimension):
    matrix = rng.standard_normal((dimension, dimension))
    matrix = matrix + 1j * rng.standard_normal(matrix.shape)
    return np.linalg.qr(matrix)[0]


def block_diagonal(a, b):
    return np.block([[a, np.zeros((a.shape[0], b.shape[1]))],
                     [np.zeros((b.shape[0], a.shape[1])), b]])


def controlled(matrix):
    return block_diagonal(np.eye(len(matrix)), matrix)


def opnorm(matrix):
    return np.linalg.norm(matrix, ord=2)


def rotation(angle, h):
    return np.cos(angle) * np.eye(len(h)) + 1j * np.sin(angle) * h


def verify_compensation(rng, delta, spectator, x):
    maximum = 0.0
    fixtures = 0
    for sign, trial in product([1, -1], range(48)):
        # Basis for four arbitrary old work columns. The unoccupied action
        # is independent and can differ by a full-scale unitary.
        old_x = np.kron(x, np.eye(2))
        target = np.eye(4) if sign == 1 else old_x
        old_z = np.diag([1, 1, -1, -1])
        selector = block_diagonal(old_z, np.eye(4))
        flip_c = np.kron(x, np.eye(8))
        incoming = block_diagonal(target, unitary(rng, 4))
        noise_frame = unitary(rng, 8)
        slopes = rng.uniform(-1, 1, size=8)
        if trial % 2 == 0:
            # All occupied directions participate in leakage.
            side = unitary(rng, 4)
            zero = np.zeros((4, 4), complex)
            off = np.block([[zero, side], [side.conj().T, zero]])
            perturb = rotation(delta, off)
        else:
            perturb = (noise_frame * np.exp(1j * delta * slopes)) @ noise_frame.conj().T
        source = perturb @ incoming
        assert opnorm(source[:, :4] - incoming[:, :4]) <= delta + 1e-13

        echo = source.conj().T @ selector @ source @ selector
        assert opnorm(echo[:4, :4] - sign * np.eye(4)) <= 2 * delta + 1e-13
        assert opnorm(echo[4:, 4:] - np.eye(4)) <= 2 * delta**2 + 1e-13
        assert opnorm(echo[:4, 4:]) <= 2 * delta + 1e-13
        actual_control = np.kron(np.eye(2), source.conj().T) @ controlled(selector)
        actual_control = actual_control @ np.kron(np.eye(2), source) @ controlled(selector)
        assert opnorm(actual_control - controlled(echo)) < 1e-13

        expanded_echo = np.kron(echo, np.eye(2))
        conjugates = []
        for power in range(3):
            gauge = block_diagonal(np.eye(8), np.kron(np.eye(4), np.linalg.matrix_power(spectator, power)))
            conjugates.append(gauge @ expanded_echo @ gauge.conj().T)
        l0, l1, l2 = conjugates
        diagonal = np.kron(block_diagonal(echo[:4, :4], echo[4:, 4:]), np.eye(2))
        assert opnorm(l2 - l1 + l0 - diagonal) < 1e-13
        lifted = l2 @ l1.conj().T @ l0
        assert opnorm(lifted - diagonal) <= 4 * delta**2 + 1e-13
        assembled = flip_c @ lifted @ flip_c @ lifted
        error = opnorm(assembled - sign * np.eye(16))
        assert error <= 2 * delta + 10 * delta**2 + 1e-13
        maximum = max(maximum, error)
        fixtures += 1
    return fixtures, maximum


def verify_spectral_sharpener(x):
    q = Polynomial([0.5, -0.5])
    majority = np.pi * (10 * q**3 - 15 * q**4 + 6 * q**5)
    coeffs = majority.convert(kind=Chebyshev).coef
    steps = 256
    trotter_bound = sum(coeffs[1:] ** 2) / (4 * steps)
    half_band = 2 * np.arcsin(21 / 256)
    angle_bound = np.pi * 10 * ((21 / 128) ** 2 / 4) ** 3
    print(f"uniform analytic spectral budgets before rotation synthesis: {trotter_bound:.9g} + {angle_bound:.9g}")

    maximum = 0.0
    samples = 0
    for sign, offset in product([1, -1], np.linspace(-half_band, half_band, 257)):
        theta = offset if sign == 1 else np.pi + offset
        received = rotation(coeffs[0], x)
        ideal_poly = rotation(majority(np.cos(theta)), x)
        for j, coeff in enumerate(coeffs[1:], 1):
            phase = np.diag([1, np.exp(1j * j * theta)])
            forward = phase @ x @ phase.conj().T
            reverse = phase.conj().T @ x @ phase
            term = rotation(coeff / (2 * steps), forward) @ rotation(coeff / (2 * steps), reverse)
            received = received @ np.linalg.matrix_power(term, steps)
        assert opnorm(received - ideal_poly) <= trotter_bound + 1e-11
        error = opnorm(received - sign * np.eye(2))
        assert error <= trotter_bound + angle_bound + 1e-11
        maximum = max(maximum, error)
        samples += 1
    return samples, maximum


def main():
    for mask, a, b, c in product(range(2), repeat=4):
        assert (diff3_mask(mask, a, b, c) - 4 * a * b * c) % 8 == 0
    x = np.array([[0, 1], [1, 0]], complex)
    h = np.array([[1, 1], [1, -1]], complex) / np.sqrt(2)
    spectator = np.exp(1j * np.pi / 4) * h @ np.diag([1, 1j])
    assert opnorm(np.eye(2) - spectator + spectator @ spectator) < 1e-13
    rng = np.random.default_rng(5122026)
    for delta in (0.0, 1 / 16):
        fixtures, error = verify_compensation(rng, delta, spectator, x)
        print(f"compensation with delta={delta}: {fixtures} fixtures, max error {error:.9g}")
    samples, error = verify_spectral_sharpener(x)
    print(f"borrowed-signal spectral sharpening: {samples} eigenphase samples, max error {error:.9g}")


if __name__ == "__main__":
    main()
