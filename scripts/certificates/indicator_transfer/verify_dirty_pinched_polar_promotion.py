"""Independent numerical replay of the dormant-signal square-root and polar bound."""

from itertools import product

import numpy as np

from verify_read_only_indicator_sharpening import block_diagonal, opnorm, rotation, unitary
from verify_indicator_gauge_and_fixed_clean import polar_unitary


def replay_polar_blocks():
    rng = np.random.default_rng(51220262209)
    maximum = 0.0
    for size, epsilon, _ in product([2, 4, 8], [1 / 64, 1 / 8], range(16)):
        frame = unitary(rng, size)
        target = (frame * (2 * rng.integers(0, 2, size=size) - 1)) @ frame.conj().T
        source = block_diagonal(target, unitary(rng, size))
        noise = unitary(rng, 2 * size)
        angles = epsilon * rng.uniform(-1, 1, size=2 * size)
        source = (noise * np.exp(1j * angles)) @ noise.conj().T @ source
        z = block_diagonal(np.eye(size), -np.eye(size))
        flipped = z @ source @ z
        f = source.conj().T @ flipped
        relative_polar = polar_unitary((np.eye(2 * size) + f) / 2)
        assert opnorm(relative_polar @ relative_polar - f) < 1e-12
        actual_polar = source @ relative_polar
        direct_polar = polar_unitary((source + flipped) / 2)
        assert opnorm(actual_polar - direct_polar) < 1e-12
        discrepancy = opnorm(direct_polar[:size, :size] - target)
        assert discrepancy <= epsilon + 1e-12
        maximum = max(maximum, discrepancy / epsilon)
    print(f"Pinched polar: 96 coherent matrices, max occupied-error ratio {maximum:.9g}.")


def replay_dirty_square_root():
    x = np.array([[0, 1], [1, 0]], dtype=complex)
    s = np.diag([1, 1j])
    h = np.array([[1, 1], [1, -1]]) / np.sqrt(2)
    y_to_z = h @ s.conj().T
    theta_max = 2 * np.arcsin(1 / 64)
    schedule = {1: 9 / 16, 3: -1 / 48}
    steps = 1 << 17
    lie_bound = sum(coefficient ** 2 for coefficient in schedule.values()) / (4 * steps)
    maximum = 0.0
    for theta in np.linspace(-theta_max, theta_max, 513):
        undo = np.eye(2, dtype=complex)
        for j, coefficient in schedule.items():
            phase = np.diag([1, np.exp(1j * j * theta)])
            positive = y_to_z @ phase @ x @ phase.conj().T @ y_to_z.conj().T
            negative = y_to_z @ phase.conj().T @ x @ phase @ y_to_z.conj().T
            combined = rotation(coefficient / (2 * steps), positive) @ rotation(-coefficient / (2 * steps), negative)
            undo = undo @ np.linalg.matrix_power(combined, steps)
        actual = undo @ np.diag([1, np.exp(1j * theta)])
        ideal = np.exp(0.5j * theta) * np.eye(2)
        error = opnorm(actual - ideal)
        polynomial_error = abs(sum(c * np.sin(j * theta) for j, c in schedule.items()) - theta / 2)
        assert error <= lie_bound + polynomial_error + 1e-9
        maximum = max(maximum, error)
    print(f"Borrowed-signal square root: 513 eigenphases, max error {maximum:.9g}, Lie bound {lie_bound:.9g}.")


if __name__ == "__main__":
    replay_polar_blocks()
    replay_dirty_square_root()
