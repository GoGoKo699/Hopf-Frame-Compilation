"""Exact binary quotient, split HRT sources and dirty four-corner recovery."""

from itertools import product
from random import Random


def support(word):
    while word:
        low = word & -word
        yield low.bit_length() - 1
        word ^= low


def decoder(rows):
    """Rows indexed by address, then work. Extend the quotient decoder by zeros."""
    pivots = {}

    def reduce_word(word):
        label = 0
        for i in sorted(pivots, reverse=True):
            if word >> i & 1:
                column, image = pivots[i]
                word ^= column
                label ^= image
        return word, label

    constraints = [(row[0] ^ h, 0) for row in rows for h in row[1:]]
    constraints.extend((row[0], 1 << x) for x, row in enumerate(rows))
    for word, desired in constraints:
        rest, label = reduce_word(word)
        if rest:
            pivots[rest.bit_length() - 1] = rest, label ^ desired
        elif label != desired:
            return None
    return lambda word: reduce_word(word)[1]


def tensor(a, b, width):
    return sum(b << (i * width) for i in support(a))


def multiply(a, b):
    """Bit S stores the coefficient of the squarefree monomial t_S."""
    out = 0
    for i in support(a):
        for j in support(b):
            if not i & j:
                out ^= 1 << (i | j)
    return out


def check_corners(a, b, y, u, v, shear, x):
    expected = a, b, y ^ (1 << x)
    for da, db in ((u, 0), (0, v), (u, 0), (0, v)):
        y ^= shear(a, b)
        a ^= da
        b ^= db
    assert (a, b, y) == expected


def check_noise():
    rows = [[tensor((1 << (x % 2)) ^ (w << 2), 1 << (x // 2), 2)
             for w in range(2)] for x in range(4)]
    decode = decoder(rows)
    assert decode is not None
    assert all(decode(h) == 1 << x for x, row in enumerate(rows) for h in row)
    rows[0][1] = tensor(3, 1, 2)
    assert len({h for row in rows for h in row}) == 8
    assert rows[0][0] ^ rows[0][1] == rows[1][0]
    assert decoder(rows) is None


def check_split(k, rng):
    # Each arm sees k of 2k bits. Both use the same disjoint quadratic
    # monomials, so multiplying across arms would lose the split.
    width = 1 << (2 * k)
    size = 1 << k
    top = 1
    units = [1]
    for i in range(k):
        term = 1 << (3 << (2 * i))
        top = multiply(top, term)
        units += [multiply(u, 1 ^ term) for u in units]
    assert top == 1 << (width - 1)
    unpack = decoder([[u] for u in units])
    assert unpack is not None

    def arm(x, w, side):
        index = (x >> (k * side)) % size
        return multiply(units[index], 1 ^ (w << (1 << side)))

    def pair(x, w):
        return tensor(arm(x, w, 0), arm(x, w, 1), width)

    decode = decoder([[pair(x, w) for w in range(2)] for x in range(width)])
    assert decode is not None
    for x in (0, size + 1):
        assert multiply(arm(x, 0, 0), arm(x, 0, 1)) == 1

    def pair_shear(a, b):
        return decode(tensor(a, b, width))

    def single_shear(a, b):
        return unpack(multiply(a, b))

    for x, w in product(range(width), range(2)):
        check_corners(rng.getrandbits(width), rng.getrandbits(width), rng.getrandbits(width),
                      arm(x, w, 0), arm(x, w, 1), pair_shear, x)

    count = 0
    for side, x, z, w in product(range(2), range(size), range(width), range(2)):
        left = arm(z ^ (x << (side * k)), w, side)
        right = arm(z, w, side)
        if k == 1:
            banks = product(range(1 << width), range(1 << width), range(1 << size))
        else:
            banks = [(rng.getrandbits(width), rng.getrandbits(width), rng.getrandbits(size))]
        for a, b, y in banks:
            check_corners(a, b, y, left, right, single_shear, x)
            count += 1
    return 2 * width, count


def main():
    check_noise()
    randomizer = Random(20261217)
    pairs, singles = zip(*(check_split(k, randomizer) for k in range(1, 4)))
    print(f"Bilinear quotient and noncollision rejection verified. "
          f"{sum(pairs)} split and {sum(singles)} single-arm dirty columns passed.")


if __name__ == "__main__":
    main()
