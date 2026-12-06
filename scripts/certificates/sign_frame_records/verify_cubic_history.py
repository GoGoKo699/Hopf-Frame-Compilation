"""Compare tagged path contraction, cubic radical elimination and dense gates.

Python 3.10+ with NumPy. The seed is fixed. No network or input files.
"""
from collections import defaultdict
from itertools import product
import random

import numpy as np


OMEGA = np.exp(1j * np.pi / 4)


def independent_basis(points):
    pivots = {}
    basis = []
    for value in points:
        remainder = value
        while remainder:
            pos = remainder.bit_length() - 1
            if pos not in pivots:
                pivots[pos] = remainder
                basis.append(value)
                break
            remainder ^= pivots[pos]
    return basis


def span(basis):
    result = [0]
    for label in basis:
        result += [point ^ label for point in result]
    return result


def matrix_and_tags(q, gates):
    dim = 1 << q
    word = np.eye(dim, dtype=complex)
    # A single integer labels input below output below tags.
    paths = {x | (x << q): 1.0 for x in range(dim)}
    signs = []
    for name, a, b in gates:
        next_paths = defaultdict(complex)
        gate = np.zeros((dim, dim), dtype=complex)
        for z in range(dim):
            bit = (z >> a) & 1
            if name == "H":
                gate[z ^ (bit << a), z] = 2**-0.5
                gate[z ^ ((bit ^ 1) << a), z] = (-1)**bit * 2**-0.5
            elif name == "CX":
                gate[z ^ (bit << b), z] = 1
            elif name == "X":
                gate[z ^ (1 << a), z] = 1
            else:
                gate[z, z] = OMEGA ** ({"T": 1, "t": -1, "S": 2}[name] * bit)
        for key, amp in paths.items():
            out = (key >> q) % dim
            if name in ("T", "t"):
                tag = (out >> a) & 1
                next_paths[key | (tag << (2*q + len(signs)))] += amp
            else:
                for dest in np.flatnonzero(gate[:, out]):
                    next_paths[key ^ (int(dest) ^ out) << q] += amp * gate[dest, out]
        if name in ("T", "t"):
            signs.append(1 if name == "T" else -1)
        paths = {key: value for key, value in next_paths.items() if abs(value) > 1e-10}
        word = gate @ word
    return word, paths, signs


def check(q, gates):
    unitary, amplitude, signs = matrix_and_tags(q, gates)
    base = min(amplitude)
    directions = independent_basis(key ^ base for key in amplitude)
    assert {base ^ v for v in span(directions)} == set(amplitude)
    tag_offset = 2*q
    external_mask = (1 << tag_offset) - 1
    history = [v for v in span(directions) if not (v & external_mask)]
    radical = [v for v in history if all(
        (((v & a & b) >> tag_offset).bit_count() % 2 == 0)
        for a, b in product(directions, repeat=2))]
    f_basis = independent_basis(radical)
    # In this basis the final coordinates parametrize cosets of F in S.
    adapted = independent_basis(f_basis + directions)
    assert adapted[:len(f_basis)] == f_basis
    section = span(adapted[len(f_basis):])

    def phase(key):
        return sum(sign * ((key >> (tag_offset+i)) & 1) for i, sign in enumerate(signs))

    reduced, amplitudes_no_parities = {}, {}
    for point in section:
        summed = sum(amplitude[base ^ point ^ v] * OMEGA**phase(base ^ point ^ v)
                     for v in radical)
        if abs(summed) > 1e-9:
            reduced[point] = summed
            amplitudes_no_parities[point] = summed * OMEGA**(-phase(base ^ point))
    anchor = min(reduced)
    supported_basis = independent_basis(v ^ anchor for v in reduced)
    assert {anchor ^ v for v in span(supported_basis)} == set(reduced)
    assert max(abs(abs(value) - abs(reduced[anchor])) for value in reduced.values()) < 1e-9
    # Each ratio under a support translation is a constant times a +/-1 character.
    def ratio(point, shift):
        return amplitudes_no_parities[point ^ shift] / amplitudes_no_parities[point]

    for shift in supported_basis:
        ref = ratio(anchor, shift)
        assert min(abs(ref - (1j)**j) for j in range(4)) < 1e-9
        slopes = [ratio(anchor ^ w, shift)/ref for w in supported_basis]
        assert all(min(abs(a-1), abs(a+1)) < 1e-9 for a in slopes)
        for mask, delta in enumerate(span(supported_basis)):
            prediction = ref
            for j, slope in enumerate(slopes):
                if mask & (1 << j):
                    prediction *= slope
            assert abs(ratio(anchor ^ delta, shift) - prediction) < 1e-8
    dim = 1 << q
    restored = np.zeros_like(unitary)
    column_norms = np.zeros(dim)
    multiplicity = defaultdict(int)
    for point, value in reduced.items():
        key = base ^ point
        x, z = key % dim, (key >> q) % dim
        restored[z, x] += value
        column_norms[x] += abs(value)**2
        multiplicity[x,z] += 1
    assert np.max(np.abs(column_norms - 1)) < 1e-9
    assert len(set(multiplicity.values())) == 1
    fibers = max(multiplicity.values())
    assert fibers <= len(history)//len(radical)
    err = np.max(np.abs(restored - unitary))
    assert err < 1e-9
    return len(history).bit_length()-1, len(f_basis), fibers.bit_length()-1, err


if __name__ == "__main__":
    rng = random.Random(71401)
    fixtures = []
    for q in (1, 2, 3):
        # A genuine cubic tag, exact opposite phases, and duplicate equal phases.
        had = [("H", a, 0) for a in range(q)]
        ts = [("T", a, 0) for a in range(q)]
        adj = [("t", a, 0) for a in range(q)]
        fixtures.extend([(q, had+ts+had), (q, had+ts+adj+had), (q, had+ts+ts+had)])
        for _ in range(42):
            gates = []
            for j in range(11):
                op = rng.choice(["H","H","T","t","S","X"] + (["CX","CX"] if q>1 else []))
                bit = rng.randrange(q)
                other = (bit + rng.randrange(1, q)) % q if q>1 else 0
                gates.append((op, bit, other))
            fixtures.append((q, gates))
    data = [check(q, w) for q, w in fixtures]
    for index, (hist, rad, kept, _) in enumerate(data):
        local = index % 45
        if local < 3:
            q = 1 + index//45
            assert hist == q
            assert rad == (0 if local == 0 else q)
            assert kept == (q if local == 0 else 0)
    print(f"{len(data)} native words; {sum(r>0 for _,r,_,_ in data)} with a nonzero removed radical; "
          f"max conditioned tag rank {max(h for h,_,_,_ in data)}; "
          f"maximum dense reconstruction error {max(e for *_,e in data):.3g}")
