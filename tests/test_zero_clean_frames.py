"""Operator checks for docs/ZERO_CLEAN_FRAMES.md.

The tables model completed queries. Perturbations tilt the rotation axis.
These checks do not simulate the asymptotic native synthesis.
"""
from fractions import Fraction
from itertools import product
from math import pi
import unittest

import numpy as np

from compiler_robust_hopf.frames import complex_magnitude_frame_matrix, real_frame_matrix

I = np.eye(2, dtype=complex)
X = np.array([[0, 1], [1, 0]], dtype=complex)
Y = np.array([[0, -1j], [1j, 0]])
Z = np.diag([1, -1])


def rotation(axis, angle):
    return np.cos(angle) * I - 1j * np.sin(angle) * axis


def split(axis, pair, h, error):
    """Both tables drop the low control bit h."""
    mean, delta = (pair[0] + pair[1]) / 2, (pair[0] - pair[1]) / 2
    flip = X if h else I
    tilt = rotation(X, error)
    return flip @ tilt @ rotation(axis, delta) @ flip @ tilt @ rotation(axis, mean)


def echo(theta, z, s, root, error):
    h = z >> (s - 1) if root else 0
    rest = z % (1 << (s - 1)) if root else z
    flip = X if rest == 0 else I
    word = I if h else rotation(X, error) @ rotation(Y, theta / 2)
    return word @ flip @ word.conj().T @ flip


def leaf_phase(n, h):
    """One positive eighth-, quarter- or half-turn on leaf zero, on all inputs."""
    rows = np.arange(1 << (n + h))
    out = np.eye(len(rows), dtype=complex)

    def mcx(controls, target, spare):
        # Wires are disjoint one-bit masks. Reuse idle controls as spares.
        if len(controls) <= 2:
            mask = sum(controls)
            out[:] = out[rows ^ (target * ((rows & mask) == mask))]
            return
        cut = (len(controls) + 1) // 2
        left, right = controls[:cut], controls[cut:]
        for _ in range(2):
            mcx(left, spare, target)
            mcx(right + [spare], target, left[0])

    def hadamard(target):
        lo = rows[(rows & target) == 0]
        hi = lo ^ target
        out[lo], out[hi] = ((out[lo] + out[hi]) / np.sqrt(2),
                            (out[lo] - out[hi]) / np.sqrt(2))

    def mark(controls, work):
        d = work[0]
        if len(work) == 1:
            target = controls[-1]
            hadamard(target)
            mcx(controls[:-1], target, d)
            hadamard(target)
            return
        phase = np.exp(2j * pi / (1 << len(work)))
        mcx(controls, d, work[1])
        out[(rows & d) != 0] *= phase
        mcx(controls, d, work[1])
        out[(rows & d) != 0] *= phase.conjugate()
        mark(controls + [d], work[1:])

    wires = [1 << i for i in range(n + h)]
    complement = rows ^ sum(wires[h:])
    out[:] = out[complement]
    mark(wires[h:], wires[:h])
    return out[complement]


def layer_product(theta, phase, *, perturb=False, lift=None, precision=6):
    """Act on every column, including those with zero incoming weight."""
    size = len(phase)
    n = size.bit_length() - 1
    out = np.eye(size, dtype=complex)
    lifted = phase.copy()
    if lift is None:
        lift = round(sum(phase) / (2 * pi))
    lifted[0] -= 2 * pi * lift
    for axis in (Y, Z):
        for p in range(n):
            s = n - 1 - p
            error = 2.0**(-precision - 6) / (s + 1)**2 if perturb else 0.0
            if axis is Y:
                angles = theta[(1 << p) - 1:(2 << p) - 1]
            else:
                means = lifted.reshape(1 << p, 2, -1).mean(axis=2)
                angles = (means[:, 1] - means[:, 0]) / 2
            for x, angle in enumerate(angles):
                for z in range(1 << s):
                    if not s:
                        block = split(axis, angles[x & ~1:(x | 1) + 1], x & 1, error)
                    elif axis is Y:
                        block = echo(angle, z, s, p == 0, error)
                    else:
                        block = rotation(X, error) @ rotation(Z, angle)
                    left = (x << (s + 1)) + z
                    rows = [left, left + (1 << s)]
                    out[rows] = block @ out[rows]
    out[0] *= np.exp(2j * pi * (lift % 1))
    return out, lifted.mean()


class ZeroCleanFrameTests(unittest.TestCase):
    def test_all_columns_including_singular_charts(self):
        rng = np.random.default_rng(20864)
        for n in (2, 3, 5, 8):
            size = 1 << n
            for root in (0, 0.61):
                angles = rng.uniform(0, pi / 2, size - 1)
                angles[0] = root
                phase = rng.uniform(-20, 20, size)
                phase[-1] = 11 * pi - sum(phase[:-1])
                target = complex_magnitude_frame_matrix(angles, phase)
                actual, common = layer_product(angles, phase)
                np.testing.assert_allclose(
                    actual, np.exp(-1j * common) * target, atol=2e-12, rtol=0
                )
                if n == 8:
                    tilted, _ = layer_product(angles, phase, perturb=True)
                    # Literal operator comparison, with no scalar alignment.
                    self.assertLess(np.linalg.norm(tilted - target, 2), 1 / 64)

    def test_inactive_suffixes_with_inexact_half_angles(self):
        for s in range(1, 8):
            for root in (False, True):
                for z in range(1, 1 << s):
                    np.testing.assert_allclose(
                        echo(0.37, z, s, root, 0.21), I, atol=1e-14, rtol=0
                    )

    def test_phase_rounding_ties_and_threshold(self):
        # Work in turns. At a tie either adjacent integer is allowed.
        for k in (-17, 0, 21):
            estimate = Fraction(2 * k + 1, 2)
            for shift in (Fraction(-1, 64), Fraction(1, 64)):
                for m in (k, k + 1):
                    self.assertLessEqual(abs(estimate + shift - m), Fraction(33, 64))
        self.assertLess(Fraction(8, 4096) + Fraction(33 * 22, 32 * 256 * 7),
                        Fraction(1, 64))
        envelope = Fraction(1, 8) + Fraction(22, 7) * (Fraction(1, 4) + Fraction(6, 512))
        self.assertLess(envelope, 1)
        for h in range(4):
            size = 1 << (7 - h)
            angle = pi / (size << h)
            target = complex_magnitude_frame_matrix(np.zeros(size - 1), np.full(size, angle))
            np.testing.assert_allclose(target, np.exp(1j * angle) * np.eye(size))
            self.assertAlmostEqual(abs(np.linalg.det(target)**(1 << h) + 1), 0, places=12)
            self.assertGreater(2 * np.sin(angle / 2), 1 / 64)

    def test_recursive_phase_returns_every_borrowed_input(self):
        for h in range(1, 4):
            expected = np.eye(256, dtype=complex)
            expected[:1 << h] *= np.exp(2j * pi / (1 << h))
            np.testing.assert_allclose(leaf_phase(8 - h, h), expected, atol=1e-14, rtol=0)

    def test_quantized_angles_at_each_threshold(self):
        rng = np.random.default_rng(8192)
        for precision, h in ((6, 0), (6, 1), (6, 2), (6, 3), (9, 3)):
            n = precision + 2 - h
            size = 1 << n
            # Each node has a grid in turns determined by its suffix.
            tick = 2.0**(-precision - 9)
            steps = np.repeat([tick / 4**s.bit_length() for s in reversed(range(n))],
                              1 << np.arange(n))
            sample = np.floor(rng.uniform(0, 0.25, size - 1) / steps) * steps
            # The scaled phase sum is exactly 1/2, so either lift is legal.
            phases = np.full(size, 64 * tick)
            target = complex_magnitude_frame_matrix(
                2 * pi * (sample + 0.75 * steps), 2 * pi * (phases - tick)
            )
            for m in (0, 1):
                actual, _ = layer_product(2 * pi * sample, 2 * pi * phases,
                                          perturb=True, lift=m / (1 << h), precision=precision)
                self.assertLess(np.linalg.norm(actual - target, 2), 2.0**-precision)

    def test_positive_packing_at_varying_precision(self):
        for precision in (6, 9, 16):
            tolerance = 2.0**-precision
            angles = np.full(7, pi / 4)
            angles[3:] = np.arange(4) * (16 * tolerance)
            neighbor = angles.copy()
            neighbor[-1] -= 16 * tolerance
            first = real_frame_matrix(angles)
            np.testing.assert_allclose(first, complex_magnitude_frame_matrix(angles, np.zeros(8)))
            overlap = first[:, 0] @ real_frame_matrix(neighbor)[:, 0]
            self.assertAlmostEqual(overlap, (3 + np.cos(16 * tolerance)) / 4)
            self.assertGreater(np.sqrt(1 - overlap**2), 2 * tolerance)

    def test_sign_packing_in_both_charts(self):
        for signs in product((-1, 1), repeat=4):
            sign = np.array(signs)
            desired = np.ones(8)
            desired[1::2] = sign
            real_angles = np.full(7, pi / 4)
            real_angles[3:] = np.where(sign > 0, pi / 4, 7 * pi / 4)
            real = real_frame_matrix(real_angles)
            complex_frame = complex_magnitude_frame_matrix(
                np.full(7, pi / 4), np.where(desired > 0, 0, pi)
            )
            for frame in (real, complex_frame):
                np.testing.assert_allclose(frame[:, 0], desired / np.sqrt(8), atol=1e-14)

    def test_native_letter_and_its_inactive_row(self):
        # Address, target and borrowed bit. Check the full matrix, including
        # relative phases between the two values of the unknown spare.
        def permutation(update):
            return np.eye(8)[:, [update(i) for i in range(8)]]

        copy = permutation(lambda i: i ^ (i >> 2))
        read = permutation(lambda i: i ^ ((i & 1) << 1))
        query = read @ copy @ read @ copy
        h = (X + Z) / np.sqrt(2)
        t = np.diag([1, np.exp(1j * pi / 4)])
        r = t @ h @ t
        local = np.kron(I, np.kron(r, I))
        computed = local @ query @ local.conj().T @ query
        expected = np.eye(8, dtype=complex)
        expected[4:, 4:] = np.kron(r @ X @ r.conj().T @ X, I)
        np.testing.assert_allclose(computed, expected, atol=1e-14, rtol=0)
