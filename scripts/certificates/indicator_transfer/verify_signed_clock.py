"""Finite checks for the signed-clock word on arbitrary Fourier sectors."""

from itertools import combinations, product

import numpy as np


def shift(q, step):
    """Two Z gates around a full addition, its inverse, then a low addition."""
    result = np.zeros((q, q), dtype=int)
    for z in range(q):
        for old in range(2):
            value = z + old * q
            after = (value + step) % (2 * q)
            phase = (-1) ** (old + after // q)
            restored = (after - step) % (2 * q)
            assert restored == value
            dest = (restored % q + step) % q
            assert phase == (-1) ** ((z + step) // q)
            result[dest, z] = phase
    return result


def fourier(size, labels, modulus):
    return np.exp(-2j * np.pi * np.outer(np.arange(size), labels) / modulus) / np.sqrt(size)


def tensor(pieces):
    out = np.eye(1)
    for piece in pieces:
        out = np.kron(out, piece)
    return out


def check_operator(modulus):
    p, q = modulus - 1, modulus // 2
    keys = list(range(1, modulus, 2))
    sector = tensor([fourier(modulus, range(modulus), modulus)]
                    + [fourier(q, keys, modulus)] * p)
    labels = list(product(range(modulus), *([keys] * p)))
    dim = len(labels)
    eye = np.eye(dim)
    plus = np.kron(np.ones((modulus, modulus)) / modulus, np.eye(q ** p))
    flip = np.array([[0, 1], [1, 0]])
    do_test = np.kron(eye - plus, np.eye(2)) + np.kron(plus, flip)
    basis = np.kron(sector, np.eye(2))
    for x in product(range(2), repeat=p):
        visit = np.zeros_like(eye)
        for j in range(modulus):
            block = slice(j * q ** p, (j + 1) * q ** p)
            visit[block, block] = tensor(shift(q, j * bit) for bit in x)
        toggle = np.kron(visit, np.eye(2))
        observed = basis.conj().T @ toggle.T @ do_test @ toggle @ basis
        expected = np.zeros_like(observed)
        wall = tensor([np.eye(modulus)] + [np.eye(q)[::-1] if b else np.eye(q) for b in x])
        action = sector.conj().T @ wall @ visit @ sector
        target = np.zeros_like(action)
        for col, (c, *theta) in enumerate(labels):
            w = sum(t * b for t, b in zip(theta, x))
            new = ((c - w) % modulus,) + tuple((-t if b else t) % modulus
                                              for t, b in zip(theta, x))
            target[labels.index(new), col] = np.exp(-2j * np.pi * w * (q - 1) / modulus)
            for old in range(2):
                expected[2 * col + (old ^ (new[0] == 0)), 2 * col + old] = 1
        np.testing.assert_allclose(observed, expected, atol=2e-13, rtol=0)
        np.testing.assert_allclose(action, target, atol=2e-13, rtol=0)
    return (1 << p) * 2 * dim


def check_parity(modulus):
    keys = range(1, modulus, 2)
    mask = (1 << modulus) - 1
    count = 0
    for theta in product(keys, repeat=modulus - 1):
        row = 1
        for t in theta:
            row ^= ((row << t) & mask) | (row >> (modulus - t))
        assert row == mask
        count += modulus
    return count


def blocks(p):
    for a in range(p.bit_length()):
        if (p >> a) & 1:
            if a:
                yield (1 << a) - 1
            yield 1


def check_points(p):
    offsets = [0]
    for b in blocks(p):
        offsets.append(offsets[-1] + b)
    assert offsets[-1] == p
    for d in range(1 << p):
        theta = [(-1) ** ((d >> i) & 1) for i in range(p)]
        codes = [(range(i, j), -sum((d >> h) & 1 for h in range(i, j)), j - i + 1)
                 for i, j in zip(offsets, offsets[1:])]
        for x in range(1 << p):
            same = all((c - sum(theta[i] * ((x >> i) & 1) for i in group)) % q == 0
                       for group, c, q in codes)
            assert same == (x == d)
    return 1 << (2 * p)


def check_translate():
    count = 0
    for theta in product((1, 3), repeat=3):
        weights = [sum(t * ((x >> i) & 1) for i, t in enumerate(theta)) for x in range(8)]
        for c, x in product(range(4), range(8)):
            moved = [(-t if (x >> i) & 1 else t) for i, t in enumerate(theta)]
            for v in range(8):
                w = sum(t * ((v >> i) & 1) for i, t in enumerate(moved))
                assert ((c - weights[x] - w) % 4 == 0) == (weights[x ^ v] % 4 == c)
                count += 1
    for queries in combinations(range(8), 3):
        for x, y in combinations(range(8), 2):
            assert any(all(d != (z ^ v) for z in (x, y) for v in queries) for d in range(8))
    return count


if __name__ == "__main__":
    for size in (1, 2, 4, 8, 16):
        for step in range(2 * size):
            np.testing.assert_array_equal(shift(size, step), np.linalg.matrix_power(shift(size, 1), step))
    print("Operator columns:", sum(map(check_operator, (2, 4))))
    print("Odd-parity sectors:", sum(map(check_parity, (2, 4, 8))))
    print("Point predicates on inputs:", sum(map(check_points, range(1, 9))))
    print("Translation coordinates:", check_translate())
