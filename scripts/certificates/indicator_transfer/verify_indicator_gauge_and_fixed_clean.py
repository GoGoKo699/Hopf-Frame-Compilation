"""Replay ideal gauge erasure and repeated clean-code compensation."""

from itertools import product
from random import Random

import numpy as np

from verify_read_only_indicator_sharpening import (
    block_diagonal,
    opnorm,
    unitary,
)


def verify_gauge_erasure():
    rng = Random(51220262202)
    phase_modulus = 8
    gauge_size = 4
    checked = 0
    for p in range(3):
        addresses = 1 << p
        banks = 1 << addresses
        for _ in range(12):
            moves = []
            for _ in range(banks):
                row = list(product(range(addresses), range(gauge_size)))
                rng.shuffle(row)
                moves.append(row)
            entries = {}
            inverses = {}
            for x, a, gauge in product(range(addresses), range(banks), range(gauge_size)):
                a_out = a ^ (1 << x)
                x_out, gauge_out = moves[a_out][x * gauge_size + gauge]
                phase = rng.randrange(phase_modulus)
                before, after = (x, a, gauge), (x_out, a_out, gauge_out)
                entries[before] = (after, phase)
                inverses[after] = (before, -phase)
            assert len(entries) == len(inverses)
            for (x, a, gauge), y in product(entries, range(banks)):
                y_out = y ^ a
                (x_out, a_out, gauge_out), phase = entries[x, a, gauge]
                y_out ^= a_out
                restored, inverse_phase = inverses[x_out, a_out, gauge_out]
                assert y_out == (y ^ (1 << x))
                assert restored == (x, a, gauge)
                assert (phase + inverse_phase) % phase_modulus == 0
                checked += 1
    print(f"Essential lookup repair: {checked} exact phased columns with moved address/gauge.")


def off_diagonal_blocks(matrix, split):
    output = matrix.copy()
    output[:split, :split] = 0
    output[split:, split:] = 0
    return output


def polar_unitary(matrix):
    left, _, right_adjoint = np.linalg.svd(matrix)
    return left @ right_adjoint


def verify_fixed_clean():
    rng = np.random.default_rng(202612052202)
    delta = 1 / 8
    h = np.array([[1, 1], [1, -1]], complex) / np.sqrt(2)
    spectator = np.exp(1j * np.pi / 4) * h @ np.diag([1, 1j])
    fixtures = 0
    maximum_off = 0.0
    for clean_count, sign, _ in product([1, 2, 3], [1, -1], range(16)):
        width = 2 << clean_count
        occupied, complement = 2, width - 2
        standard_x = np.array([[0, 1], [1, 0]], complex)
        target = np.eye(2) if sign == 1 else standard_x
        source = block_diagonal(target, unitary(rng, complement))
        noise_labels = unitary(rng, width)
        slopes = rng.uniform(-1, 1, size=width)
        source = (noise_labels * np.exp(1j * delta * slopes)) @ noise_labels.conj().T @ source
        gate = block_diagonal(np.diag([1, -1]), np.eye(complement))
        echo = np.kron(source.conj().T @ gate @ source @ gate, np.eye(2))
        split = 2 * occupied
        gauges = [block_diagonal(np.eye(split), np.kron(np.eye(complement), np.linalg.matrix_power(spectator, j)))
                  for j in range(3)]
        off_bound = 2 * delta
        diagonals = echo - off_diagonal_blocks(echo, split)
        drift = 0.0
        for _ in range(4):
            l0, l1, l2 = [gauge @ echo @ gauge.conj().T for gauge in gauges]
            assert opnorm(l2 - l1 + l0 - (echo - off_diagonal_blocks(echo, split))) < 1e-12
            echo = l2 @ l1.conj().T @ l0
            off_bound *= off_bound
            drift += off_bound
            assert opnorm(off_diagonal_blocks(echo, split)) <= off_bound + 1e-12
        off_norm = opnorm(off_diagonal_blocks(echo, split))
        maximum_off = max(maximum_off, off_norm)
        updated = echo - off_diagonal_blocks(echo, split)
        assert opnorm(updated - diagonals) <= drift + 1e-12
        polar = block_diagonal(polar_unitary(echo[:split, :split]), polar_unitary(echo[split:, split:]))
        assert opnorm(polar - echo) <= off_norm + off_norm**2 + 1e-12
        ideal = block_diagonal(sign * np.eye(split), np.eye(2 * complement))
        assert opnorm(polar - ideal) <= 2 * delta + drift + off_norm**2 + 1e-12
        fixtures += 1
    print(f"Repeated clean-sector compensation: {fixtures} coherent fixtures, final off-block norm ≤ {maximum_off:.3g} observed.")


if __name__ == "__main__":
    verify_gauge_erasure()
    verify_fixed_clean()
