"""Exact sector replay of signed-clock alignment, assuming the two ratio XORs.

All phases are exponents modulo Q.  The edge and ordinary ratio words are
oracles.  We evaluate the path decoder on its displacement; the four-visit
implementation of polynomial decoding has its own replay.
"""

from itertools import product
from random import Random


def check_power(Q):
    """Check the physical signed power on every Fourier column and both high bits."""
    q = Q // 2
    for z, a, h in product(range(q), range(Q), range(2)):
        before = z + q * h
        after = (before + a) % Q
        assert (after - a) % Q == before
        sign = (h ^ (after // q)) * q
        dest = (z + a) % q
        for key in range(1, Q, 2):
            assert (-key * z + sign) % Q == (-key * dest + key * a) % Q


def tree(p):
    """One-based heap labels.  Edge i goes from i//2 to i."""
    color = {1: None}
    for parent in range(1, p // 2 + 1):
        choices = iter(c for c in range(3) if c != color[parent])
        for i in (2 * parent, 2 * parent + 1):
            if i <= p:
                color[i] = next(choices)
    stages = [[i for i in color if color[i] == c] for c in range(3)]
    for edges in stages:
        assert len({v for i in edges for v in (i, i // 2)}) == 2 * len(edges)
    return stages


def path_ratios(keys, stages, Q, rng):
    """Use XOR displacements on initially arbitrary edge words."""
    words = [rng.randrange(Q) for _ in keys]
    old = words[:]

    def query(i):
        words[i] ^= keys[i // 2] * pow(keys[i], -1, Q) % Q

    for edges in stages:
        for i in edges:
            query(i)
    ratios = []
    for i in range(1, len(keys)):
        ratio, v = 1, i
        while v > 1:
            ratio = ratio * (words[v] ^ old[v]) % Q
            v //= 2
        assert ratio * keys[i] % Q == keys[1]
        ratios.append(ratio)
    for edges in reversed(stages):
        for i in edges:
            query(i)
    assert words == old
    return ratios


def increment(b, f, r, bit, Q, direction):
    """The K, P inverse, U, P, U inverse, K echo or its actual reverse."""
    high, low = divmod(b, 1 << r)
    modulus = Q >> r
    mask = (modulus - 1) * (f & 1)
    high ^= mask
    if direction < 0:
        f ^= bit
    high = (high - f) % modulus
    f ^= bit
    high = (high + f) % modulus
    if direction > 0:
        f ^= bit
    return ((high ^ mask) << r) + low, f


def visit(keys, ratios, mismatch, j, Q, rng):
    """Replay W inverse, B, W, B inverse, retaining all modular wrap phases."""
    phase = 0
    for i, ratio in enumerate(ratios):
        g = j * ((mismatch >> i) & 1) * ratio % Q
        a = rng.randrange(Q)
        b = [rng.randrange(Q) for _ in range(Q.bit_length() - 1)]
        f = [rng.randrange(Q >> r) for r in range(len(b))]
        old = a, b[:], f[:]
        phase -= keys[i + 1] * a
        for direction in (1, -1):
            # B = L inverse, J, L, J inverse.  Reverse the whole word on exit.
            for op in (("L-", "J+", "L+", "J-") if direction > 0
                       else ("J+", "L-", "J-", "L+")):
                sign = 1 if op[1] == "+" else -1
                if op[0] == "L":
                    a = (a + sign * sum(b)) % Q
                else:
                    for r in range(len(b)):
                        b[r], f[r] = increment(b[r], f[r], r, (g >> r) & 1, Q, sign)
            if direction > 0:
                assert a == (old[0] + g) % Q
                phase += keys[i + 1] * a
        assert (a, b, f) == old
    return phase % Q


def row(keys, mismatch, Q, stages, rng):
    ratios = path_ratios(keys, stages, Q, rng)
    phases = [visit(keys, ratios, mismatch, j, Q, rng) for j in range(Q)]
    step = phases[1]
    assert phases == [(j * keys[1] * mismatch.bit_count()) % Q for j in range(Q)]
    inverse = pow(keys[1], -1, Q)
    for c in range(Q):
        # Evaluate the visit on the full counter Fourier column, including j=0.
        moved = (c - step) % Q
        assert all((-j * c + value + j * moved) % Q == 0 for j, value in enumerate(phases))
        for initial in range(Q):
            # A and B are one-hot XORs, B conjugated by the displacement word.
            u, v = rng.getrandbits(Q), rng.getrandbits(Q)
            for target in (0, 1):
                t, y = initial, target
                start = u, v, c, t
                for displaced in (False, True, False, True):
                    y ^= (u & v).bit_count() & 1
                    if not displaced:
                        u ^= 1 << t
                        continue
                    t ^= c * inverse % Q
                    c = (c - step) % Q
                    t ^= c * inverse % Q
                    c = (c + step) % Q
                    v ^= 1 << t
                    c = (c - step) % Q
                    t ^= c * inverse % Q
                    c = (c + step) % Q
                    t ^= c * inverse % Q
                assert (u, v, c, t) == start
                assert y == target ^ (mismatch == 0)
    return 2 * Q * Q


if __name__ == "__main__":
    rng = Random(78121)
    for k in range(1, 7):
        check_power(1 << k)
    complete = sampled = 0
    for p in (1, 2, 3, 4, 7, 8, 15, 31):
        Q = 1 << p.bit_length()
        stages = tree(p)
        odd = range(1, Q, 2)
        if p <= 4:
            for beta in product(odd, repeat=p):
                for e in range(1 << p):
                    complete += row((0,) + beta, e, Q, stages, rng)
        else:
            for _ in range(4):
                keys = (0,) + tuple(rng.choice(odd) for _ in range(p))
                for e in (0, 1, (1 << p) - 1, rng.getrandbits(p)):
                    sampled += row(keys, e, Q, stages, rng)
    print("All key tuples and mismatches through four clocks, row columns:", complete)
    print("Sampled tuples and mismatches through 31 clocks, row columns:", sampled)
