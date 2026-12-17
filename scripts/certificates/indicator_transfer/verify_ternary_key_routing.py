"""Check ternary key compression, reversible routing and two-sector XOR recovery."""

from itertools import product
from random import Random

import numpy as np


def check_mixing_leaf():
    """All columns of a selective copy with a dense, noninvolutive complement."""
    # Order: two key bits, data, internal target t, private work, copy y.
    # On key zero the data basis is the X basis. The minus state toggles t.
    def eye(n):
        return np.eye(n, dtype=np.int64)

    x = eye(2)[::-1]
    plus, minus = eye(2) + x, eye(2) - x  # Twice the two projectors.
    scaled = np.zeros((32, 32), dtype=np.int64)
    scaled[:8, :8] = -6 * (np.kron(plus, eye(4)) + np.kron(minus, np.kron(x, eye(2))))
    # On the 24-dimensional complement use a scaled reflection followed by
    # a cyclic permutation. This mixes all nonzero keys and private work.
    scaled[8:, 8:] = np.roll(12 * eye(24) - 1, 1, axis=0)
    v = np.kron(scaled, eye(2))
    assert np.array_equal(v.T @ v, 144 * eye(64))
    copy = eye(64)
    cols = np.arange(16)
    copy[:, cols] = copy[:, cols ^ ((cols >> 2) & 1)]
    expected = 144 * eye(64)
    expected[:16, :16] = 72 * (np.kron(plus, eye(8)) + np.kron(minus, np.kron(eye(4), x)))
    assert np.array_equal(v.T @ copy @ v @ copy, expected)
    assert not np.array_equal(v @ copy @ v @ copy, expected)


def exchange(a, b, enabled, old):
    b ^= int(b >= 2)
    flag = old
    for _ in range(2):
        flag ^= enabled and ((a == 1 and b >= 2) or (a >= 2 and b == 0))
        if flag:
            a, b = b ^ 1, a ^ 1
    assert flag == old
    return a, b ^ int(b >= 2)


def shuffle(a, b, c, old=0):
    a, b = exchange(a, b, c >= 1, old)
    a, c = exchange(a, c, b == 1, old)
    flag = old
    for _ in range(2):
        flag ^= (a, b, c) in ((1, 1, 1), (2, 2, 0))
        if flag:
            a, b, c = a ^ 3, b ^ 3, c ^ 1
    assert flag == old
    return a, b, c


def route(keys, data, k, inverse=False):
    levels = range(k - 1)
    for level in reversed(levels) if inverse else levels:
        stride = 3 ** level
        for first in range(0, len(keys), 3 * stride):
            children = range(first, first + 3 * stride, stride)
            labels = tuple(keys[i] >> level for i in children)
            source = shuffle(*labels) if inverse else labels
            if 0 in source:
                i = children[source.index(0)]
                data[first], data[i] = data[i], data[first]
            for i, label in zip(children, shuffle(*labels)):
                keys[i] = (label << level) | (keys[i] % (1 << level))


def query(keys, data, k):
    route(keys, data, k, inverse=True)
    for i, key in enumerate(keys):
        for _ in range(2):
            if key == 0:
                data[i] ^= (data[i] >> 1) & 1  # Copy t to y.
            # Off code, V flips the data and t and still leaves y alone.
            data[i] ^= 2 * int(data[i] >> 2 == 3) if key == 0 else 14
    route(keys, data, k)


def check_tree(row, k, rng):
    keys, ids = list(row), list(range(len(row)))
    mask = 1 << (k - 1)
    route(keys, ids, k)
    if not keys[0] & mask:
        assert row[ids[0]] == 0
    route(keys, ids, k, inverse=True)
    assert keys == list(row) and ids == list(range(len(row)))

    # Treat the original key tuple as arbitrary packed input, even off the hit sector.
    data = [rng.randrange(16) for _ in keys]
    data[0] = rng.choice([0, 12]) + rng.randrange(4)
    initial = data[:]
    old = target = rng.randrange(2)
    for _ in range(2):
        start = keys[:]
        for _ in range(2):
            if not keys[0] & mask:
                target ^= data[0] & 1
            query(keys, data, k)
        assert keys == start and data == initial
        keys[0] ^= mask
    assert keys == list(row) and target == old ^ int(initial[0] >> 2 == 3)


if __name__ == "__main__":
    check_mixing_leaf()
    print("Selective copy with dense off-code mixing: 64 columns")
    rng = Random(739)
    triples = trees = 0
    for k in range(1, 7):
        if k >= 2:
            for row in product(range(1 << k), repeat=3):
                out = shuffle(*row)
                assert shuffle(*row, old=1) == out
                assert shuffle(*out) == row and (out[0] >= 2 or 0 in row)
                triples += 1
        count = 3 ** (k - 1)
        rows = (product(range(1 << k), repeat=count) if k <= 2 else
                ([rng.randrange(1 << k) for _ in range(count)] for _ in range(128)))
        for row in rows:
            check_tree(row, k, rng)
            trees += 1
    print("Ternary key triples:", triples)
    print("Trees with full two-sector echoes:", trees)
