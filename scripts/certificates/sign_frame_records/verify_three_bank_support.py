"""Verify the two feasible X paths of the inverse-in-support control."""

import random


def image(columns, word):
    answer = 0
    for j, column in enumerate(columns):
        if (word >> j) & 1:
            answer ^= column
    return answer


def inverse_transpose(columns):
    q = len(columns)
    rows = [sum(((columns[j] >> i) & 1) << j for j in range(q)) | (1 << (q + i)) for i in range(q)]
    for j in range(q):
        pivot = next(i for i in range(j, q) if (rows[i] >> j) & 1)
        rows[j], rows[pivot] = rows[pivot], rows[j]
        for i in range(q):
            if i != j and (rows[i] >> j) & 1:
                rows[i] ^= rows[j]
    return [row >> q for row in rows]



def graph_fixture(p, table):
    rows = []
    activation = []

    def vertex(literal=None):
        new = len(rows)
        rows.append(1 << new)
        activation.append(literal)
        return new

    def arc(source, target):
        assert source < target
        rows[target] ^= 1 << source

    source = vertex()
    left = [source]
    split = p // 2
    for bit in range(split):
        children = []
        for parent in left:
            for value in (0, 1):
                middle = vertex((bit, value))
                child = vertex()
                arc(parent, middle)
                arc(middle, child)
                children.append(child)
        left = children

    # Output leaves are ordered by their binary s suffix value.
    right = [vertex() for _ in range(1 << (p - split))]
    for a, first in enumerate(left):
        for b, second in enumerate(right):
            if table[(a << (p - split)) + b]:
                arc(first, second)
    current = right
    for bit in range(p - 1, split - 1, -1):
        parents = []
        for index in range(0, len(current), 2):
            switches = [vertex((bit, value)) for value in range(2)]
            parent = vertex()
            for j, switch in enumerate(switches):
                arc(current[index + j], switch)
                arc(switch, parent)
            parents.append(parent)
        current = parents
    sink = current[0]
    dummy = vertex((-1, 0))
    for old in range(dummy):
        arc(old, dummy)
    return rows, activation, source, sink


def columns_of(rows):
    n = len(rows)
    return [sum(((rows[i] >> j) & 1) << i for i in range(n)) for j in range(n)]


def control_fixture(p, table):
    rows, activation, source, sink = graph_fixture(p, table)
    r = len(rows)
    full = (1 << r) - 1
    tau, g = 2 * r, 2 * r + 1
    q = 2 * r + 2
    extended = rows + [(1 << j) | (1 << (r + j)) for j in range(r)]
    extended += [(1 << sink) | (1 << tau), (full << r) | (1 << g)]
    matrix = columns_of(extended)
    inverse = inverse_transpose(matrix)
    for s, expected in enumerate(table):
        w1 = 0
        for j, literal in enumerate(activation):
            if literal is None:
                w1 |= 1 << j
            elif literal[0] >= 0 and (s >> (p - 1 - literal[0])) & 1 == literal[1]:
                w1 |= 1 << j
        a1 = full ^ w1
        a2 = image(rows, a1) ^ w1
        w2 = full ^ a2
        a = a1 | (a2 << r) | (1 << tau) | (1 << g)
        w = w1 | (w2 << r) | (1 << g)
        assert a ^ image(inverse, w) == 1 << tau
        assert a.bit_count() + w.bit_count() == q + 1

        v = 0
        for j in range(r):
            if not ((w1 >> j) & 1):
                continue
            value = int(j == source) ^ ((rows[j] & v).bit_count() & 1)
            v ^= value << j
        assert ((v >> sink) & 1) == expected
        v |= ((v & w2) << r)
        assert v & ~w == 0
        x = image(matrix, v)
        x_other = image(matrix, v | (1 << g))
        assert (x ^ (1 << source)) & ~a == 0
        assert (x_other ^ (1 << source)) & ~a == 0
        assert x ^ x_other == 1 << g
        assert ((x >> tau) & 1) == expected
        assert ((x_other >> tau) & 1) == expected
        assert abs(x.bit_count() - x_other.bit_count()) == 1
    return len(table), q


def main():
    rng = random.Random(803147)
    total = 0
    max_width = 0
    for p in range(1, 9):
        for case in range(4):
            if case == 0:
                table = [0] * (1 << p)
            elif case == 1:
                table = [1] * (1 << p)
            elif case == 2:
                mark = rng.randrange(1 << p)
                table = [int(s == mark) for s in range(1 << p)]
            else:
                table = [rng.getrandbits(1) for _ in range(1 << p)]
            entries, width = control_fixture(p, table)
            total += entries
            max_width = max(max_width, width)
    print(f"{total} tagged two-path supports passed (max native width {max_width})")


if __name__ == "__main__":
    main()
