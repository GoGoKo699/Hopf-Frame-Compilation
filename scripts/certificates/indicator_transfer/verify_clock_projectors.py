"""Check the completed ratio XOR and comparison with scaled integer matrices.

No Fourier basis, amplitude tolerances or roots of unity. This tests the
operator interfaces, leaving synthesis of the ratio XOR to the separate
extraction and window arguments. Every matrix below has dimension at most
256. In the largest Gram product an entry is bounded by 256 * 64**2.
"""

import numpy as np


def eye(size):
    return np.eye(size, dtype=np.int64)


def shift(size, power, signed=True):
    wraps, dest = np.divmod(np.arange(size) + power, size)
    out = eye(size)[:, dest]
    return out * (1 - 2 * (wraps % 2)) if signed else out


def projectors(Q, signed):
    """Return Q times each projector, built from the physical cycles."""
    q = Q // 2
    n = q if signed else Q
    blocks = [sum(np.kron(shift(n, j, signed), shift(q, -j*u))
                  for j in range(Q)) for u in range(Q)]
    assert np.array_equal(sum(blocks), Q * eye(n*q))
    for u, left in enumerate(blocks):
        assert np.array_equal(left, left.T)
        assert not (signed and u % 2 == 0 and left.any())
        for v, right in enumerate(blocks):
            assert np.array_equal(left @ right, Q * (u == v) * left)
    return blocks


def path(Q):
    """Two consecutive edges. Each projector pair is scaled by Q**2."""
    q = Q // 2
    edge = projectors(Q, True)
    root = np.kron(shift(q, 1), eye(q*q))
    total = np.zeros_like(root)
    for u, first in enumerate(edge):
        for v, second in enumerate(edge):
            left, right = np.kron(first, eye(q)), np.kron(eye(q), second)
            branch = left @ right
            assert np.array_equal(branch, right @ left)
            last = np.kron(eye(q*q), shift(q, u*v))
            assert np.array_equal(last @ branch, root @ branch)
            total += branch
    assert np.array_equal(total, Q**2 * eye(q**3))


def comparison(Q):
    """All computational columns on counter, reference and old XOR output."""
    q = Q // 2
    blocks = projectors(Q, False)
    xor = [eye(Q)[:, np.arange(Q) ^ u] for u in range(Q)]
    read = sum(np.kron(p, x) for p, x in zip(blocks, xor))
    size = Q*q*Q
    assert np.array_equal(read.T @ read, Q**2 * eye(size))
    for m in range(Q):
        aligned = sum(np.kron(np.kron(np.diag(eye(Q)[j]), shift(q, j*m)), eye(Q))
                      for j in range(Q))
        # Each of the two visits to read contributes a factor Q.
        actual = aligned.T @ read.T @ aligned @ read
        expected = Q * sum(np.kron(p, xor[u ^ ((u-m) % Q)]) for u, p in enumerate(blocks))
        assert np.array_equal(actual, expected)
        assert np.array_equal(actual.T @ actual, Q**4 * eye(size))
        if m == 0:
            assert np.array_equal(actual, Q**2 * eye(size))
        else:
            # No overlap with any old output, even across different clock inputs.
            for z in range(Q):
                assert not actual[z::Q, z::Q].any()
    return Q * size


if __name__ == "__main__":
    for modulus in (2, 4, 8):
        path(modulus)
        print(f"Q={modulus}: path and {comparison(modulus)} comparison columns passed")
