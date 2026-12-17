"""Replay relative Fourier windows with the small ratio XOR supplied as an oracle."""

from itertools import product

import numpy as np


def bases(m):
    """Ordinary and signed Fourier columns at the same modulus."""
    indices = np.arange(m)
    ordinary = np.exp((-2j * np.pi / m) * np.outer(indices, indices)) / np.sqrt(m)
    signed = np.sqrt(2) * ordinary[:m // 2, 1::2]
    return ordinary, signed


def high_xor(x):
    """Act on just the b high residual bits, b-1 reference bits and b scratch bits."""
    local = np.moveaxis(x, (1, 3, 6), (0, 1, 2))
    d = local.shape[0]
    basis = np.kron(*bases(d))
    labels = [(a * pow(t, -1, d)) % d for a, t in product(range(d), range(1, d, 2))]
    block = basis.conj().T @ local.reshape(len(labels), -1)
    block = block.reshape(len(labels), d, -1)
    dest = np.array(labels)[:, None] ^ np.arange(d)
    block = block[np.arange(len(labels))[:, None], dest]
    out = basis @ block.reshape(len(labels), -1)
    return np.moveaxis(out.reshape(local.shape), (0, 1, 2), (1, 3, 6))


def apply_windows(state, widths, inverse=False):
    """Index by counter, reference, scratch, XOR target and input column."""
    k = sum(widths)
    starts = list(zip(np.cumsum((0,) + widths[:-1]), widths))
    for used, b in reversed(starts) if inverse else starts:
        d, n = 1 << b, k - used
        shape = (1 << used, d, 1 << (n - b), d // 2, 1 << (k - b),
                 state.shape[2] // d, d, *state.shape[3:])
        h = np.ones((1, 1))
        for _ in range(b):
            h = np.kron(h, [[1, 1], [1, -1]]) / np.sqrt(2)
        x = state.reshape(shape)
        if inverse:
            x = x.swapaxes(1, 6)
            x = np.moveaxis(np.tensordot(h, x, axes=(1, 1)), 0, 1)
        else:
            x = high_xor(x)

        # Signed shift on the *whole* reference, including wraps and prefix scaling.
        z, r, s = np.ogrid[:state.shape[0], :state.shape[1], :state.shape[2]]
        power = ((s % d) * (z % (1 << n))) << used
        wraps, dst = np.divmod(r - power if inverse else r + power, state.shape[1])
        out = np.empty_like(state)
        out[z, dst, s] = x.reshape(state.shape) * (1 - 2 * (wraps % 2))[..., None, None]
        x = out.reshape(shape)
        if inverse:
            x = high_xor(x)
        else:
            x = np.moveaxis(np.tensordot(h, x, axes=(1, 1)), 0, 1)
            x = x.swapaxes(1, 6)
        state = x.reshape(state.shape)
    return state


def stored(value, widths):
    """The least significant digit occupies the first high window."""
    result = 0
    for b in widths:
        value, digit = divmod(value, 1 << b)
        result = (result << b) | digit
    return result


def check(widths):
    m = 1 << sum(widths)
    ordinary, signed = bases(m)
    # The odd columns also test the signed numerator lifted by a high minus bit.
    minus = np.array([[1], [-1]]) / np.sqrt(2)
    np.testing.assert_allclose(ordinary[:, 1::2], np.kron(minus, signed), atol=1e-13, rtol=0)
    targets = m if m <= 8 else 1
    cols = m * (m // 2) * targets
    initial = np.zeros((m, m // 2, 1 << max(widths), targets, cols), complex)
    initial[:, :, 0] = np.kron(np.kron(ordinary, signed), np.eye(targets)).reshape(
        m, m // 2, targets, cols)
    expected = np.zeros_like(initial)
    returned = np.zeros_like(initial)
    for col, (a, t, old) in enumerate(product(range(m), range(1, m, 2), range(targets))):
        ratio = (a * pow(t, -1, m)) % m
        expected[stored(ratio, widths), :, 0, old, col] = signed[:, t // 2]
        returned[:, :, 0, (old ^ ratio) % targets, col] = initial[:, :, 0, old, col]
    output = apply_windows(initial, widths)
    np.testing.assert_allclose(output, expected, atol=1e-13, rtol=0)
    # Copy to all old target values through three bits, then run the physical reverse.
    for value in range(m):
        row = output[stored(value, widths)]
        row[:] = row[:, :, np.arange(targets) ^ (value % targets)]
    actual = apply_windows(output, widths, inverse=True)
    np.testing.assert_allclose(actual, returned, atol=1e-13, rtol=0)
    return cols


if __name__ == "__main__":
    cases = [(1,), (1, 1), (2,), (1, 1, 1), (1, 2), (2, 1), (3,),
             (2, 2), (3, 1), (1, 3), (2, 1, 1)]
    print("Window schedules:", len(cases))
    print("Forward and reversed columns:", sum(map(check, cases)))
