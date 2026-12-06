"""Replay the bilinear read-only adapter on exact arbitrary dirty columns."""

from itertools import product
from random import Random


def convolution(a, b):
    output = [0] * len(a)
    for i, left in enumerate(a):
        for j, right in enumerate(b):
            output[i ^ j] ^= left & right
    return output


def add(target, source):
    target[:] = [x ^ y for x, y in zip(target, source)]


def check(x, z, a, b, output):
    first, second, target = list(a), list(b), list(output)
    address = z

    add(target, convolution(first, second))
    first[address] ^= 1
    add(target, convolution(first, second))
    address ^= x
    second[address] ^= 1
    address ^= x
    add(target, convolution(first, second))
    first[address] ^= 1
    add(target, convolution(first, second))
    address ^= x
    second[address] ^= 1
    address ^= x

    expected = list(output)
    expected[x] ^= 1
    assert first == list(a) and second == list(b) and address == z
    assert target == expected


def main():
    randomizer = Random(551028)
    count = 0
    for p in range(6):
        width = 1 << p
        if p <= 1:
            states = list(product(range(2), repeat=width))
            for x, z, a, b, output in product(range(width), range(width), states, states, states):
                check(x, z, a, b, output)
                count += 1
        else:
            for _ in range(100):
                x, z = (randomizer.randrange(width) for _ in range(2))
                a, b, output = ([randomizer.randrange(2) for _ in range(width)] for _ in range(3))
                check(x, z, a, b, output)
                count += 1
    print(f"four-call read-only indicator verified on {count} arbitrary columns")


if __name__ == "__main__":
    main()
