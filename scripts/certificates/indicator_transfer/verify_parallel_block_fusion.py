"""Replay polynomial postprocessing of one returned XOR, with arbitrary old banks."""

from random import Random


def displaced_test(source, monomials, t, y, rng):
    """Each monomial pairs an output index with a tuple of source-bank indices."""
    def index(bits):
        return sum(((t >> j) & 1) << i for i, j in enumerate(bits))

    a = [rng.getrandbits(1 << len(bits)) for _, bits in monomials]
    b = [rng.getrandbits(1 << len(bits)) for _, bits in monomials]
    old = t, y, a[:], b[:]
    visits = 0

    # Each B is source, simultaneous dirty indicators, actual source inverse.
    for displaced in (False, True, False, True):
        for j, (out, bits) in enumerate(monomials):
            mask = (1 << len(bits)) - 1
            for v in range(mask + 1):
                y ^= ((a[j] >> v) & (b[j] >> (mask ^ v)) & 1) << out
        if displaced:
            t ^= source
            visits += 1
        for j, (_, bits) in enumerate(monomials):
            (b if displaced else a)[j] ^= 1 << index(bits)
        if displaced:
            t ^= source
            visits += 1

    expected = old[1]
    for out, bits in monomials:
        if all((source >> j) & 1 for j in bits):
            expected ^= 1 << out
    assert visits == 4
    assert (t, y, a, b) == (old[0], expected, old[2], old[3])
    return y


def check_blocks(p, width, rng):
    blocks = (p + width - 1) // width
    radix = 1 << width
    last = 1 << (p - (blocks - 1) * width)
    monomials = [
        (v, tuple(i * radix + ((v >> (i * width)) % radix) for i in range(blocks)))
        for v in range(1 << p)
    ]
    for padded in range(radix ** blocks):
        # Change to prefix parity coordinates on the last old bank.
        shift = 0
        for i in range(blocks):
            digit = (padded >> (width * i)) % radix
            shift ^= 1 << (i * radix + digit)
            if i == blocks - 1 and digit >= last:
                shift ^= 1 << (i * radix + digit % last)
        t = rng.getrandbits(radix * blocks)
        old = rng.getrandbits(1 << p)
        result = displaced_test(shift, monomials, t, old, rng)
        assert result == old ^ (1 << (padded % (1 << p)))
    return radix ** blocks


def check_translates():
    count = 0
    for k in range(1, 4):
        size = 1 << k
        for row in range(1 << size):
            for offset in range(size):
                shifted = sum(((row >> (v ^ offset)) & 1) << v for v in range(size))
                for u in range(size):
                    value = sum(((row >> v) & (shifted >> (v ^ u))) & 1
                                for v in range(size)) % 2
                    assert value == (row.bit_count() % 2 if offset == u else 0)
                    count += 1
    return count


def main():
    rng = Random(160817)
    # Reused inputs, several terms per output and different monomial degrees.
    terms = [(0, (0,)), (1, (1, 2)), (0, (1, 2, 0)), (1, (0, 2)), (2, (1, 0))]
    for source in range(8):
        for t in range(8):
            for y in range(8):
                displaced_test(source, terms, t, y, rng)
    cases = sum(check_blocks(p, b, rng)
                for p, b in ((1, 1), (3, 2), (4, 2), (5, 2), (5, 3), (6, 1), (7, 3)))
    print(f"Odd and even translate identities verified on {check_translates()} coordinates.")
    print(f"Four visits verified on 512 overlapping polynomial cases and {cases} block inputs.")


if __name__ == "__main__":
    main()
