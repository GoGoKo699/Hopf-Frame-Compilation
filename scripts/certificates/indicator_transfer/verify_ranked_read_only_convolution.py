"""Exact replay of the ranked convolution shear with arbitrary dirty banks."""

from random import Random


def zeta(values, p, *, containing):
    for bit in range(p):
        stride = 1 << bit
        for index in range(1 << p):
            if index & stride:
                lower, upper = index ^ stride, index
                if containing:
                    values[lower] ^= values[upper]
                else:
                    values[upper] ^= values[lower]


def ranked_injection(bank, data, p):
    for row in bank:
        zeta(row, p, containing=False)
    for index, value in enumerate(data):
        bank[index.bit_count()][index] ^= value
    for row in bank:
        zeta(row, p, containing=False)


def coordinate_product(destination, left, right, p):
    for rank in range(p + 1):
        for first in range(rank + 1):
            for index in range(1 << p):
                destination[rank][index] ^= left[first][index] & right[rank - first][index]


def ranked_shear(a, b, y, left, right, destination, p):
    for row in (a, b, y):
        zeta(row, p, containing=True)

    def product_toggle():
        coordinate_product(destination, left, right, p)
        ranked_injection(left, a, p)
        coordinate_product(destination, left, right, p)
        ranked_injection(right, b, p)
        coordinate_product(destination, left, right, p)
        ranked_injection(left, a, p)
        coordinate_product(destination, left, right, p)
        ranked_injection(right, b, p)

    def extract():
        for row in destination:
            zeta(row, p, containing=False)
        for index in range(1 << p):
            y[index] ^= destination[index.bit_count()][index]
        for row in destination:
            zeta(row, p, containing=False)

    extract()
    product_toggle()
    extract()
    product_toggle()
    for row in (a, b, y):
        zeta(row, p, containing=True)


def verify_case(a, b, y, left, right, destination, p):
    a0, b0, y0 = a.copy(), b.copy(), y.copy()
    left0 = [row.copy() for row in left]
    right0 = [row.copy() for row in right]
    dest0 = [row.copy() for row in destination]
    for i, a_value in enumerate(a0):
        for j, b_value in enumerate(b0):
            y0[i ^ j] ^= a_value & b_value
    ranked_shear(a, b, y, left, right, destination, p)
    assert (a, b, y, left, right, destination) == (a0, b0, y0, left0, right0, dest0)


def main():
    rng = Random(202612052148)
    fixtures = 0
    for p in range(9):
        width = 1 << p
        for _ in range(48):
            def word():
                return [rng.getrandbits(1) for _ in range(width)]

            a, b, y = word(), word(), word()
            banks = [[word() for _ in range(p + 1)] for _ in range(3)]
            verify_case(a, b, y, *banks, p)
            fixtures += 1
    print(f"Ranked convolution verification: {fixtures} exact arbitrary-work columns through p=8.")


if __name__ == "__main__":
    main()
