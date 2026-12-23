"""Check the signed real frame reduction on all columns, including a live helper.

The short frame compilers are modeled by unitary extensions. This checks the
clock and cancellation identities, not the cost of native synthesis.
"""
import unittest

import numpy as np

from compiler_robust_hopf.frames import real_frame_matrix


def translated_clock(c):
    """Translate the nonzero orbit of multiplication by x to start at zero."""
    assert c in (3, 4)  # x^c + x + 1 is primitive for both sizes.
    size = 1 << c
    companion = np.eye(c, k=-1, dtype=int)
    companion[:2, -1] = 1
    powers = 1 << np.arange(c)
    bits = ((np.arange(size)[:, None] ^ 1) & powers) != 0
    advance = ((bits @ companion.T % 2) @ powers) ^ 1
    orbit = [0]
    for _ in range(size - 2):
        orbit.append(advance[orbit[-1]])
    assert set(orbit) == set(range(size)) - {1}
    assert advance[orbit[-1]] == 0 and advance[1] == 1

    # Test the swap-conjugated shift for every initial borrowed word.
    x, y = np.indices((size, size))
    inverse = np.argsort(advance)
    for enabled in (False, True):
        u, v = x, inverse[y]
        if enabled:
            u, v = v, u
        v = advance[v]
        if enabled:
            u, v = v, u
        assert np.array_equal(u, advance[x] if enabled else x)
        assert np.array_equal(v, inverse[y] if enabled else y)
    return advance, orbit


def check_strip(n, m, rng):
    """Compare a complete n-bit strip against the original tree in wire order."""
    c = m.bit_length()
    t, prefix = m - c - 1, n - m
    assert t > 0
    size, width = 1 << n, n - c - 1
    angles = np.zeros(size - 1)
    start, stop = (1 << prefix) - 1, (1 << width) - 1
    angles[start:stop] = rng.uniform(-2*np.pi, 2*np.pi, stop-start)
    if n == m:
        angles[0] = 0.  # Full continuation in a branch of zero state weight.
    target = real_frame_matrix(angles)
    advance, orbit = translated_clock(c)
    # The embedded frames put the clock first and preserve the original
    # prefix by setting its rotation angles to zero on every clock branch.
    v = np.zeros(size//2 - 1)
    r = np.zeros_like(v)
    sign = np.ones(size)
    data = np.arange(1 << width)
    shift = np.arange(size)
    for j, x in enumerate(orbit):
        indices = (data << (c+1)) | (x << 1)
        shift[indices] = (data << (c+1)) | (advance[x] << 1)
        for layer in range(1, min(j, t)+1):
            count = 1 << (prefix + layer - 1)
            offset = ((1 << c) + x)*count - 1
            v[offset:offset+count] = angles[count-1:2*count-1]
            if layer == j:
                r[offset:offset+count] = v[offset:offset+count]/2
                sign[indices] = 1 - 2*((data >> (t-j)) & 1)

    def extend(params):
        # Dense, unrelated completions may mix every clock label at h=1.
        half = size//2
        order = np.arange(half).reshape(1 << width, 1 << c).T.ravel()*2
        out = np.zeros((size, size), complex)
        out[np.ix_(order, order)] = real_frame_matrix(params)
        noise = rng.normal(size=(half, half)) + 1j*rng.normal(size=(half, half))
        out[1::2, 1::2] = np.linalg.qr(noise)[0]
        return out

    D = np.diag(sign)
    V, R = extend(v), extend(r)
    errors = []
    for tilt in (0., 1e-4):
        # A small rotation across the helper sectors tests actual inverse use.
        turn = np.array([[np.cos(tilt), -np.sin(tilt)], [np.sin(tilt), np.cos(tilt)]])
        mix = np.kron(np.eye(size//2), turn)
        A, B = mix @ V, mix.T @ R
        correction = B @ D @ B.conj().T @ D
        # The borrowed inverse shift cancels exactly at zero tilt. With
        # leakage, test every eigenvalue of that shift on the h=0 sector.
        error = 0.
        for k in range(len(orbit) if tilt else 1):
            S = np.eye(size, dtype=complex)[:, shift]
            S[:, ::2] *= np.exp(-2j*np.pi*k/len(orbit))
            C = A @ S @ A.conj().T @ S.conj().T
            result = C.conj().T @ correction
            error = max(error, np.linalg.norm(result-target, 2))
        assert error <= 8*(2*np.sin(tilt/2)) + 1e-11
        errors.append(error)
    return errors


class JointReturnTests(unittest.TestCase):
    def test_all_columns_and_helper_leakage(self):
        rng = np.random.default_rng(80317)
        for n in range(5, 9):
            for m in range(5, n+1):
                with self.subTest(n=n, remaining=m):
                    exact, tilted = check_strip(n, m, rng)
                    self.assertLess(exact, 1e-11)
                    self.assertGreater(tilted, 1e-6)

    def test_selected_digit_on_both_borrowed_values(self):
        # Bit order: predicate f, suffix test z, unknown b, rotation target.
        labels = np.arange(16)
        f, z = labels >> 3, (labels >> 2) & 1
        out = labels.copy()
        for _ in range(2):
            out ^= f << 1
            out ^= ((out >> 1) & 1) & z
        np.testing.assert_array_equal(out, labels ^ (f & z))
        flip = np.eye(16)[:, out]
        for digit in range(1, 14):
            a = np.pi / (1 << digit)
            half = np.exp(0.73j) * np.kron(np.eye(8), real_frame_matrix([a]))
            actual = flip @ half.conj().T @ flip @ half
            target = np.eye(16)
            target[12:, 12:] = np.kron(np.eye(2), real_frame_matrix([2*a]))
            np.testing.assert_allclose(actual, target, atol=1e-13, rtol=0)

    def test_literal_phase_on_arbitrary_borrowed_words(self):
        # Every carry and wrap, including common phases and negative turns.
        for q in range(1, 6):
            size = 1 << q
            j = np.arange(size)
            root = np.exp(2j*np.pi/size)
            P = np.diag(root**j) * np.exp(0.47j)
            for k in range(-size, size):
                out = j.copy()
                for a in reversed(range(q)):
                    low = out & ((1 << a)-1)
                    out ^= (k+low) & (1 << a)
                np.testing.assert_array_equal(out, (j+k) % size)
                S = np.eye(size)[:, out]
                for tilt in (0., 1e-4):
                    U = P @ np.kron(np.eye(size//2), real_frame_matrix([tilt]))
                    C = U @ S @ U.conj().T @ S.T
                    err = np.linalg.norm(C-root**k*np.eye(size), 2)
                    self.assertLessEqual(err, 4*np.sin(tilt/2)+1e-12)


if __name__ == "__main__":
    unittest.main()
