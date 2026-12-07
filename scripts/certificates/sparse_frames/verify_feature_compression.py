#!/usr/bin/env python3
"""Finite checks for degree-bounded compression and its sharpness controls."""

from itertools import combinations
from math import comb
import random


def monomials(n, d):
    return [
        sum(1 << i for i in bits)
        for weight in range(min(n, d) + 1)
        for bits in combinations(range(n), weight)
    ]


def restrict(mask, support):
    return sum((point & mask == mask) << i for i, point in enumerate(support))


def add_basis(basis, vector, coefficient=0):
    while vector:
        index = vector.bit_length() - 1
        if index not in basis:
            basis[index] = (vector, coefficient)
            return True
        previous, old = basis[index]
        vector ^= previous
        coefficient ^= old
    return False


def express(basis, vector):
    coefficient = 0
    while vector:
        index = vector.bit_length() - 1
        if index not in basis:
            return None
        previous, old = basis[index]
        vector ^= previous
        coefficient ^= old
    return coefficient


def orthogonal_rows(n, kernel):
    basis = {}
    result = []
    for row in range(1, 1 << n):
        if all((row & direction).bit_count() % 2 == 0 for direction in kernel):
            if add_basis(basis, row):
                result.append(row)
    return result


def projected(point, rows):
    return sum(((point & row).bit_count() % 2) << j for j, row in enumerate(rows))


def recovers(support, n, d, rows):
    labels = [projected(point, rows) for point in support]
    quots = monomials(len(rows), d)
    basis = {}
    for j, mask in enumerate(quots):
        add_basis(basis, restrict(mask, labels), 1 << j)
    coefficients = []
    for source in range(n):
        choice = express(basis, restrict(1 << source, support))
        coefficients.append(choice)
    return coefficients, labels, quots


def verify_partition_identity(rng):
    for d in (1, 2, 4, 8, 16, 32, 64):
        assert all(comb(2 * d - 1 - j, d - j) % 2 == (j == 0) for j in range(d))
    for d in (1, 2, 4, 8):
        n = 2 * d - 1
        full = (1 << n) - 1
        slices = [mask for mask in monomials(n, d) if mask.bit_count() == d]
        for _ in range(18):
            v = rng.randrange(1 << n)
            odd_pairs = [rng.randrange(1 << n) for _ in range(5)]
            total = 0
            for mon in slices:
                if v & (full ^ mon) != (full ^ mon):
                    continue
                for y in odd_pairs:
                    total ^= ((y ^ v) & mon == mon) ^ (y & mon == mon)
            assert total == (v == full)


def verify_bad_direction_controls():
    for n in range(2, 7):
        for d in (1, 2, 4):
            support = monomials(n, d)
            for v in range(1, 1 << n):
                rows = orthogonal_rows(n, [v])
                coefficients, _, _ = recovers(support, n, d, rows)
                assert any(coeff is None for coeff in coefficients), (n, d, v)


def verify_random_pushforward(rng):
    count = 0
    recovered = 0
    failures = 0
    for n in range(3, 9):
        for _ in range(90):
            support = rng.sample(range(1 << n), rng.randint(2, min(1 << n, 2 * n + 2)))
            d = rng.choice((2, 4))
            kernel_basis = {}
            directions = []
            k = rng.randint(1, n - 1)
            while len(directions) < k:
                direction = rng.randrange(1, 1 << n)
                if add_basis(kernel_basis, direction):
                    directions.append(direction)
            rows = orthogonal_rows(n, directions)
            choices, labels, quots = recovers(support, n, d, rows)
            count += 1
            if all(choice is not None for choice in choices):
                recovered += 1
                for point, label in zip(support, labels):
                    rebuilt = 0
                    for j, choice in enumerate(choices):
                        bit = sum(
                            (choice >> i & 1) * (label & mask == mask)
                            for i, mask in enumerate(quots)
                        ) % 2
                        rebuilt |= bit << j
                    assert rebuilt == point
                continue
            failures += 1
            checked = False
            for i, v in enumerate(directions):
                quotient = orthogonal_rows(n, directions[:i] + directions[i + 1:])
                image = sorted({projected(point, quotient) for point in support})
                vn = projected(v, quotient)
                retained = orthogonal_rows(len(quotient), [vn])
                smaller, _, _ = recovers(image, len(quotient), d, retained)
                checked |= any(choice is None for choice in smaller)
            assert checked
    assert recovered and failures
    print(f"checked {count} quotients, {recovered} recoveries and {failures} bad-direction witnesses")


def main():
    rng = random.Random(51846)
    verify_partition_identity(rng)
    verify_bad_direction_controls()
    verify_random_pushforward(rng)
    print("power-of-two feature compression checks passed")


if __name__ == "__main__":
    main()
