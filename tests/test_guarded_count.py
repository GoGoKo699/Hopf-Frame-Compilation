"""Finite interfaces of the guarded counter and four-pass indicator.

The small exterior forces a non-base count with two signed clocks. Arithmetic
and lower guarded calls are modeled at their completed boundaries.
"""
from fractions import Fraction
import unittest

import numpy as np

from scripts.certificates.indicator_transfer import verify_four_pass


def _word(*operations):
    def run(reverse=False):
        for op in (reversed(operations) if reverse else operations):
            op(reverse)
    return run


def _inverse(op):
    return lambda reverse: op(not reverse)


def _xor(target, displacement):
    def run(reverse):
        target[:] ^= displacement()
    return run


def _corners(center, a, b):
    return _word(center, a, center, b, center, _inverse(a), center, _inverse(b))


class GuardedCountTests(unittest.TestCase):
    def test_paused_observer_needs_the_original_label(self):
        # A mask in an eigenbasis, private scratch, a dirty target and output.
        # The paused word may rotate its scratch conditionally on the mask.
        h = np.array([[1., 1.], [1., -1.]]) / np.sqrt(2)
        basis = np.kron(np.diag([1, 1j]) @ h, np.eye(8))
        m, _, t, _ = np.indices((2,)*4).reshape(4, -1)
        ids = np.arange(16)
        segment = np.eye(16)
        segment[8:, 8:] = np.kron(h, np.eye(4))
        copy = np.eye(16)[:, ids ^ (m*t)]
        supply = np.eye(16)[:, ids ^ (m << 1)]
        wanted = basis @ np.eye(16)[:, ids ^ m] @ basis.conj().T
        for disturbed in (False, True):
            pause = np.eye(16)[:, ids ^ (8*disturbed)] @ segment
            first = pause.T @ supply @ pause
            result = basis @ supply @ copy @ first @ copy @ basis.conj().T
            if disturbed:
                self.assertGreater(np.linalg.norm(result-wanted, 2), 1.)
            else:
                np.testing.assert_allclose(result, wanted, atol=1e-13, rtol=0)

    def test_signed_power_and_bank_validator(self):
        rng = np.random.default_rng(452828)
        # Two vertices, Q = 16. Exhaust the input, vertex flags, signed
        # eigenlabels and ordinary counter coordinate. Old words are arbitrary.
        x, flags, r, s, j = np.indices((4, 4, 8, 8, 16)).reshape(5, -1)
        n = len(j)
        beta = 2*np.column_stack([r, s])+1
        live = (flags[:, None] >> np.arange(2)) & 1
        bits = (x[:, None] >> np.arange(2)) & 1
        ratio = beta[:, 0]*np.array([pow(i, -1, 16) for i in range(1, 16, 2)])[s]
        root, child = live.T
        zero = np.column_stack([3*(1-child)*j*root, np.zeros_like(j)]) % 16
        one = (zero + j[:, None]*np.column_stack([root, ratio*root*child])) % 16
        pos = np.arange(4)
        scale = 1 << pos
        accum = rng.integers(16, size=(n, 2))
        high = rng.integers(16, size=(n, 2, 4))
        addend = rng.integers(16, size=high.shape) % (16 >> pos)
        target = rng.integers(2, size=bits.shape)
        option = rng.integers(2, size=high.shape)
        phase = np.zeros(n, dtype=int)
        work = [accum, high, addend, target, option]
        before = [a.copy() for a in work]
        visits = []

        def external(reverse):
            visits.append(-1 if reverse else 1)
            target[:] ^= bits

        mix = _corners(_xor(addend, lambda: target[:, :, None]*option),
                       external, _xor(option, lambda: ((one ^ zero)[:, :, None] >> pos) & 1))
        choose = _word(_xor(addend, lambda: (zero[:, :, None] >> pos) & 1), mix)

        def complement(reverse):
            # The sign comes from the low bit of the old addend.
            high[:] ^= (addend & 1)*live[:, :, None]*(16-scale)

        def add(reverse):
            high[:] = (high + (-1 if reverse else 1)*scale*addend*live[:, :, None]) % 16

        def total(reverse):
            accum[:] = (accum + (-1 if reverse else 1)*high.sum(axis=2)*live) % 16

        def signed(reverse):
            phase[:] = (phase + (-1 if reverse else 1)*(accum*beta*live).sum(axis=1)) % 16

        increment = _word(complement, _inverse(add), choose, add, _inverse(choose), complement)
        shift = _word(_inverse(total), increment, total, _inverse(increment))
        power = _word(_inverse(signed), shift, signed, _inverse(shift))
        power()
        count = root*(bits[:, 0]+child*bits[:, 1]+3*(1-child))
        np.testing.assert_array_equal(phase, beta[:, 0]*j*count % 16)
        # Convert the signed phases to the actual counter translation.
        labels = np.arange(16)
        fourier = np.exp(-2j*np.pi*np.outer(labels, labels)/16)/4
        values = np.exp(2j*np.pi*phase.reshape(-1, 16)/16)
        operator = fourier.conj().T @ (values[:, :, None]*fourier)
        slope = phase.reshape(-1, 16)[:, 1].copy()
        rows = (labels-slope[:, None]) % 16
        np.testing.assert_allclose(operator, np.eye(16)[rows].transpose(0, 2, 1),
                                   atol=1e-13, rtol=0)
        for a, b in zip(work, before):
            np.testing.assert_array_equal(a, b)
        trace = visits.copy()
        power(True)
        self.assertFalse(phase.any())
        self.assertEqual(visits, trace + [-i for i in reversed(trace)])

        # Force each single hole as well as a complete main bank. The second
        # bank toggles at the translated label. Test all old output bits.
        u, hole, x, flags, z = np.indices((16, 17, 4, 4, 2)).reshape(5, -1)
        count = slope.reshape(4, 4, 8, 8)[x, flags, 0, 0]
        available = 65535 & ~(1 << hole)
        y, w = rng.integers(65536, size=(2, len(u)))
        left, right = rng.integers(4, size=(2, len(u)))
        status, pre, root_bit, valid, answer = rng.integers(16, size=(5, len(u)))
        work = [y, w, status, pre, root_bit, valid, u, left, right]
        before = [a.copy() for a in work]
        initial = answer.copy()
        parity = np.array([i.bit_count() % 2 for i in range(65536)])

        def translate(reverse):
            visits.extend([-i for i in reversed(trace)] if reverse else trace)
            u[:] = (u + (1 if reverse else -1)*count) % 16

        def bank():
            return available & (1 << u)

        def center(reverse):
            # Packed outputs are success, full count, low and high weight bits.
            for d, code in enumerate((1, 5, 11)):
                rotated = ((w << d) | (w >> (16-d))) & 65535
                pre[:] ^= parity[y & rotated]*code

        pair = _corners(center, _xor(y, bank), _word(translate, _xor(w, bank), _inverse(translate)))
        provisional = _corners(_xor(status, lambda: pre*(root_bit & 1)),
                               pair, _xor(root_bit, lambda: flags & 1))
        # A second provisional counter tests for zero missing entries. Its
        # relative label is 2+z, with availability at positions 1 and 2.
        # Only the two potentially toggled positions affect the mixed sum.
        missing = np.array([16-int(mask).bit_count() for mask in available])
        translated = 2+z-missing
        validate = _corners(_xor(valid, lambda: parity[left & right]),
                            _xor(left, lambda: 1-z),
                            _xor(right, lambda: (translated <= 2) << missing))
        complete = _corners(_xor(answer, lambda: status*(valid & 1)), provisional, validate)
        visits.clear()
        complete()
        self.assertEqual((visits.count(1), visits.count(-1)), (128, 128))
        guard = (flags == 3)*(hole == 16)*(1-z)
        np.testing.assert_array_equal(answer ^ initial, guard*np.array([1, 5, 5, 11])[x])
        for a, b in zip(work, before):
            np.testing.assert_array_equal(a, b)
        # Fresh main clocks and zero input must give the same success bit.
        observed = answer.copy()
        count = slope.reshape(4, 4, 8, 8)[0, flags, 6, 5]
        u[:] = rng.integers(16, size=len(u))
        complete()
        np.testing.assert_array_equal((observed ^ answer) & 1, guard)
        count = slope.reshape(4, 4, 8, 8)[x, flags, 0, 0]
        u[:] = before[6]
        provisional()
        raw = ((status ^ before[2]) & 1).reshape(16, 17, 4, 4, 2)
        self.assertTrue(np.any(raw[:, :, 0] != raw[:, :, 1]))

    def test_principal_plane_polynomial_identities(self):
        verify_four_pass.verify_all()

    def test_four_pass_indicator_on_walsh_failures(self):
        x, z = np.eye(2)[::-1], np.diag([1., -1.])
        h = np.array([[1., 1.], [1., -1.]])/np.sqrt(2)
        basis = np.kron(np.kron(h, h), np.kron(h, h))
        hx, hz = np.kron(x, np.eye(16)), np.kron(z, np.eye(16))
        identity = np.eye(32)
        for bad in ([], [0], [2, 7], [1, 4, 11], list(range(16))):
            p = np.zeros((16, 16))
            p[bad, bad] = 1
            q = basis @ p @ basis.T
            overlap = np.linalg.norm(p @ q, 2)
            for f in (0, 1):
                a, b = f*(np.eye(16)-p), f*(np.eye(16)-q)
                first = identity + np.kron(x-np.eye(2), a)
                second = identity + np.kron(z-np.eye(2), b)
                word = (hx @ second @ hx) @ (hz @ first @ hz) @ second @ first
                error = word - (-1)**f*identity
                self.assertAlmostEqual(np.linalg.norm(error, 2),
                                       f*2*overlap*np.sqrt(2-overlap**2), places=12)
                if f and 0 < len(bad) < 4:
                    old = np.kron(np.eye(2), (np.eye(16)-2*b) @ (np.eye(16)-2*a))
                    old = old @ second @ first @ second @ first
                    self.assertLess(np.linalg.norm(error, 2), np.linalg.norm(old+identity, 2))

    def test_recursive_indicator_budget(self):
        # Four sweeps of three layers, with an inverse in each layer.
        raw = 4*3*2
        visits = 4*2*2  # four passes, two shifts, indicator and inverse
        self.assertEqual(raw*visits, 384)
        for u in (1, 6, 31, 128):
            v = u+5
            bound = Fraction(3, 1 << (16+v)) + Fraction(visits, 1 << (v+5))
            self.assertLess(bound, Fraction(1, 1 << v))
            self.assertLess(raw*bound, Fraction(1, 1 << u))
