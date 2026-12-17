"""Exact replay of the alternate clock adder's logical table batches.

An update is (target, read-only controls). Words act on A then B, low bit
first. This checks the schedule at the returned Boolean table interface.
"""

from itertools import zip_longest

import numpy as np


def ladder(lo, hi, bits):
    """Ascending ladder on A[lo:hi] with stable B controls."""
    if hi - lo <= 1:
        return []
    mid = (lo + hi) // 2
    left = ladder(lo, mid, bits)
    right = ladder(mid, hi, bits)
    levels = [x + y for x, y in zip_longest(left, right, fillvalue=[])]
    last = mid - 1
    levels.append([(j, (last, *range(bits + last, bits + j))) for j in range(mid, hi)])
    return levels


def adder(bits):
    wall = [(bits + i, (i,)) for i in range(1, bits)]
    differences = [[(i, (i - 1,))] for i in reversed(range(2, bits))]
    carry = ladder(0, bits, bits)
    assert len(carry) == (bits - 1).bit_length()
    flip = [(bits + i, ()) for i in range(1, bits - 1)]
    final = [(bits, (0,)), *wall]
    return [[*wall], *differences, *carry, wall, flip, *reversed(carry), flip,
            *reversed(differences), final]


def apply(layers, wires):
    for layer in layers:
        targets = {dst for dst, _ in layer}
        assert len(targets) == len(layer)
        for dst, controls in layer:
            assert targets.isdisjoint(controls)
            value = np.ones_like(wires[dst])
            for source in controls:
                value &= wires[source]
            wires[dst] ^= value


def check(bits):
    n = 1 << bits
    columns = np.arange(n*n, dtype=np.uint32)
    a, b = columns % n, columns // n

    def split(values):
        return np.array([(values >> i) & 1 for i in range(bits)], dtype=np.uint8)

    before = np.vstack((split(a), split(b)))
    wires = before.copy()
    layers = adder(bits)
    apply(layers, wires)
    np.testing.assert_array_equal(wires[:bits], before[:bits])
    np.testing.assert_array_equal(wires[bits:], split((a + b) % n))
    apply(reversed(layers), wires)
    np.testing.assert_array_equal(wires, before)
    return n*n


if __name__ == "__main__":
    print("Operand pairs with forward and actual inverse checks:", sum(check(m) for m in range(1, 10)))
