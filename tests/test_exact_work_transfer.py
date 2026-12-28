"""Full-column identities for fixed-precision transfer with arbitrary work.

Use exact scalar rotations and arbitrary completions on occupied flag inputs.
The controlled shifts and layouts here test the completed operators.
"""
import unittest

import numpy as np

from compiler_robust_hopf.frames import hopf_ry, real_frame_matrix


def _blocks(*matrices):
    size = sum(map(len, matrices))
    result = np.zeros((size, size), complex)
    offset = 0
    for matrix in matrices:
        stop = offset + len(matrix)
        result[offset:stop, offset:stop] = matrix
        offset = stop
    return result


def _logical_shift(c):
    """Controlled cyclic bit rotation and wrap additions for x^c + x + 1."""
    size = 1 << c
    h, i = np.indices((2, size))
    v = i ^ (1-h)
    wrap = v >> (c-1)
    rotated = ((2*v) % size) ^ wrap
    out = np.where(h, v, rotated ^ (wrap << 1)) ^ (1-h)
    np.testing.assert_array_equal(out[1], i[1])
    np.testing.assert_array_equal(out[0], 1 ^ ((2*(i[0] ^ 1)) % size) ^ (3*wrap[0]))
    return out[0]


class ExactWorkTransferTests(unittest.TestCase):
    def test_logical_and_paired_clocks_under_flag_leakage(self):
        # Bit order h, clock (three bits), layer data (two bits), retained bit.
        # The first layer acts only with a zero trailing data bit.
        advance = _logical_shift(3)
        orbit = [0]
        for _ in range(6):
            orbit.append(advance[orbit[-1]])
        self.assertEqual(set(orbit), set(range(8)) - {1})
        self.assertEqual((advance[1], advance[orbit[-1]]), (1, 0))

        def retained(g):
            return np.kron(g, np.diag([1, 0])) + np.kron(np.eye(4), np.diag([0, 1]))

        def layers(scale):
            first = np.eye(4, dtype=complex)
            first[np.ix_([0, 2], [0, 2])] = hopf_ry(scale*.57)
            return retained(first), retained(_blocks(hopf_ry(-scale*.89), hopf_ry(scale*.23)))

        first, second = layers(1.)
        self.assertGreater(np.linalg.norm(first @ second - second @ first, 2), .1)
        prefix = [np.eye(8)]*8
        prefix[orbit[1]] = first
        for j in orbit[2:]:
            prefix[j] = second @ first
        roots = [np.eye(8)]*8
        roots[orbit[1]], roots[orbit[2]] = layers(.5)
        rng = np.random.default_rng(9001)

        def extend(blocks):
            completion = np.linalg.qr(rng.normal(size=(64, 64))+1j*rng.normal(size=(64, 64)))[0]
            return _blocks(*blocks, completion)

        v, r = extend(prefix), extend(roots)
        h, c, x, s = np.indices((2, 8, 4, 2)).reshape(4, -1)
        marked = ((c == orbit[1]) & (x >= 2)) | ((c == orbit[2]) & (x % 2 == 1))
        sign = np.diag(1-2*(marked & (s == 0) & (h == 0)))
        target = _blocks(second @ first, np.eye(120))
        step = np.kron(np.eye(8)[:, advance], np.eye(8))
        for tilt in (0., .002):
            mix = np.kron(hopf_ry(tilt), np.eye(64))
            u, w = mix @ v, mix.T @ r

            def transfer(phase, d):
                shift = _blocks(phase*step, np.eye(64))
                commutator = u @ shift @ u.conj().T @ shift.conj().T
                return commutator.conj().T @ w @ d @ w.conj().T @ d

            # The direct shift is independent of every external wire. Pairing
            # it with an inverse borrowed clock introduces one phase per sector.
            direct = transfer(1, sign)
            nu = 2*np.sin(tilt/2)
            self.assertLess(np.linalg.norm(direct-target, 2), 8*nu+1e-12)
            tilted_sign = mix.T @ sign @ mix
            paired = transfer(np.exp(-2j*np.pi/7), sign)
            if tilt:
                self.assertGreater(np.linalg.norm(paired-direct, 2), nu/5)
            else:
                np.testing.assert_allclose(paired, direct, atol=1e-12, rtol=0)
                missing_guard = np.diag(1-2*(marked & (s == 0)))
                self.assertGreater(np.linalg.norm(transfer(1, missing_guard)-target, 2), 1.)
            for k in range(7):
                local = transfer(np.exp(-2j*np.pi*k/7), tilted_sign)
                self.assertLess(np.linalg.norm(local-target, 2), 12*nu+1e-12)

    def test_compact_layout_and_parked_phase(self):
        # Low/high banks start dirty. Include every out-of-range split code.
        q = 4
        labels = np.arange(1 << (3*q))
        for code in range(8):
            k = min(code, q)
            low, high = (1 << k)-1, (1 << (q-k))-1
            order = labels.copy()
            for j in range(q):
                dst = q+j if j < k else 2*q+j-k
                flip = ((order >> j) ^ (order >> dst)) & 1
                order ^= (flip << j) | (flip << dst)
            np.testing.assert_array_equal(order[order], labels)
            # First shear modifies Low. High depends on the new Low.
            left, right = (order >> q) & low, (order >> (2*q)) & high
            a = (right**2+5*right+code) & low
            b = ((left ^ a)**3+code+1) & high
            actual = order[order ^ (a << q) ^ (b << (2*q))]
            data = np.arange(1 << q)
            new_low = (data & low) ^ (((data >> k)**2 + 5*(data >> k) + code) & low)
            logical = new_low | (((data >> k) ^ ((new_low**3+code+1) & high)) << k)
            ideal = (labels & ~15) | logical[labels & 15]
            np.testing.assert_array_equal(actual, ideal)
            if code == 1:
                # A sign on a parked value preserves every basis probability.
                # The two selected columns form a borrowed |+> input.
                sign = 1-2*(order & 1)
                np.testing.assert_array_equal(abs(sign), 1)
                self.assertEqual(sign[[0, 1 << q]].sum(), 0)
                self.assertEqual(np.max(abs(sign-1)), 2)

    def test_finite_real_walsh_completion(self):
        rng = np.random.default_rng(281204)
        for n in range(1, 5):
            size = 1 << n
            labels = np.arange(size)
            angles = rng.uniform(-np.pi, np.pi, size-1)
            angles[0] = 0  # Continue through every dormant descendant.
            result = np.eye(size)
            for j in reversed(range(n)):
                controls = labels[(labels & (1 << j)) == 0]
                prefix = controls >> (j+1)
                row = angles[(size >> (j+1))-1 + prefix]
                enabled = (controls & ((1 << j)-1)) == 0
                for mask in controls:
                    parity = np.array([int(x & mask).bit_count() % 2 for x in labels])
                    angle = (1-2*parity[controls]) @ (row*enabled) / len(controls)
                    order = labels ^ (parity << j)
                    gate = np.kron(np.eye(size >> (j+1)), np.kron(hopf_ry(angle), np.eye(1 << j)))
                    result = gate[np.ix_(order, order)] @ result
            np.testing.assert_allclose(result, real_frame_matrix(angles), atol=1e-13, rtol=0)

    def test_independent_block_phase_centering(self):
        # Opposite windings and half-grid offsets require separate means.
        p = 12
        size = 1 << p
        turns = np.array([-size//5, 0, size//3])
        phases = np.repeat((2*np.pi*(turns+.5)/size)[:, None], size, axis=1)
        adjusted = phases.copy()
        adjusted[:, 0] -= 2*np.pi*turns
        output = np.zeros_like(phases)
        for j in reversed(range(p)):
            means = adjusted.reshape(3, -1, 2, 1 << j).mean(axis=-1)
            angle = (means[:, :, 1]-means[:, :, 0])/2
            increment = np.stack([-angle, angle], axis=-1).reshape(3, -1)
            output += np.repeat(increment, 1 << j, axis=1)
        defect = np.max(abs(np.exp(1j*output)-np.exp(1j*phases)))
        self.assertAlmostEqual(defect, 2*np.sin(np.pi/(2*size)), places=10)
