"""Check exact signed frame bookkeeping and all-column numerical replay."""

import itertools
import math
import random
from dataclasses import dataclass

import numpy as np


@dataclass(frozen=True)
class Pauli:
    """The literal operator i**phase X**x Z**z, stored as integer masks."""

    x: int
    z: int
    phase: int = 0

    def times(self, other):
        crossing = (self.z & other.x).bit_count() % 2
        return Pauli(self.x ^ other.x, self.z ^ other.z,
                     (self.phase + other.phase + 2 * crossing) % 4)


def h(site):
    return ("H", site, -1)


def s(site):
    return ("S", site, -1)


def cx(control, target):
    return ("CX", control, target)


def cz(control, target):
    return [h(target), cx(control, target), h(target)]


def reverse_word(word):
    negatives = {"S": "SD", "SD": "S", "T": "TD", "TD": "T"}
    return [(negatives.get(name, name), a, b) for name, a, b in reversed(word)]


def transform(pauli, word):
    x, z, phase = pauli.x, pauli.z, pauli.phase
    for name, a, b in word:
        bit_x, bit_z = (x >> a) & 1, (z >> a) & 1
        if name == "H":
            phase += 2 * bit_x * bit_z
            x ^= (bit_x ^ bit_z) << a
            z ^= (bit_x ^ bit_z) << a
        elif name in {"S", "SD"}:
            phase += bit_x if name == "S" else -bit_x
            z ^= bit_x << a
        elif name == "X":
            phase += 2 * bit_z
        elif name == "CX":
            x ^= bit_x << b
            z ^= ((z >> b) & 1) << a
        else:
            raise ValueError(name)
    return Pauli(x, z, phase % 4)


def binary_basis(vectors):
    pivots = {}
    for vec in vectors:
        while vec:
            high = vec.bit_length() - 1
            if high not in pivots:
                pivots[high] = vec
                break
            vec ^= pivots[high]
    return tuple(pivots.values())


def pauli_x_basis(paulis):
    pivots = {}
    pure_z = []
    for operator in paulis:
        while operator.x:
            high = operator.x.bit_length() - 1
            if high not in pivots:
                pivots[high] = operator
                break
            operator = operator.times(pivots[high])
        else:
            pure_z.append(operator)
    return tuple(pivots.values()), tuple(pure_z)


def row_reduce(columns, width, *, start=0, dual=False):
    """Duplicate elimination followed by a small Gaussian cleanup.

    The fallback back-substitution in this fixture checks functionality.
    The count proof uses full CNOT synthesis on the top square block.
    """
    columns = list(columns)
    word = []
    block_size = max(1, int(math.log2(max(width, 2))) // 2)

    def add(src, dst):
        for index, column in enumerate(columns):
            columns[index] ^= ((column >> src) & 1) << dst
        control, target = (dst, src) if dual else (src, dst)
        word.append(cx(start + control, start + target))

    for offset in range(0, len(columns), block_size):
        end = min(offset + block_size, len(columns))
        representatives = {}
        for row in range(offset, width):
            pattern = tuple((columns[col] >> row) & 1 for col in range(offset, end))
            if any(pattern):
                if pattern in representatives:
                    add(representatives[pattern], row)
                else:
                    representatives[pattern] = row
        for col in range(offset, end):
            pivot = next(row for row in range(col, width) if (columns[col] >> row) & 1)
            if pivot != col:
                add(pivot, col)
                add(col, pivot)
                add(pivot, col)
            for row in range(col + 1, width):
                if (columns[col] >> row) & 1:
                    add(col, row)
    for col in reversed(range(len(columns))):
        for row in range(col):
            if (columns[col] >> row) & 1:
                add(col, row)
    assert columns == [1 << index for index in range(len(columns))]
    return word


def rectangular_shear(rows, control_width):
    width = control_width + len(rows)
    block_size = max(1, int(math.log2(max(width, 2))) // 2)
    word = []
    for offset in range(0, control_width, block_size):
        end = min(offset + block_size, control_width)
        groups = {}
        for site, row in enumerate(rows, control_width):
            pattern = (row >> offset) & ((1 << (end - offset)) - 1)
            if pattern:
                groups.setdefault(pattern, []).append(site)
        for pattern, (representative, *targets) in groups.items():
            fanout = [cx(representative, target) for target in targets]
            word += fanout
            word += [cx(site, representative) for site in range(offset, end)
                     if (pattern >> (site - offset)) & 1]
            word += fanout
    return word


def normalize_band(paulis, width):
    x_basis, pure_z = pauli_x_basis(paulis)
    rank = len(x_basis)
    word = row_reduce([pauli.x for pauli in x_basis], width)
    pure_z_tail = [transform(pauli, word).z >> rank for pauli in pure_z]
    word += row_reduce(pure_z_tail, width - rank, start=rank, dual=True)
    transformed = [transform(pauli, word) for pauli in x_basis]

    for col, pauli in enumerate(transformed):
        assert pauli.x == 1 << col
        for row in range(col):
            assert ((pauli.z >> row) ^ (transformed[row].z >> col)) & 1 == 0
        if (pauli.z >> col) & 1:
            word.append(s(col))
        for row in range(col + 1, rank):
            if (pauli.z >> row) & 1:
                word += cz(col, row)
    cross_rows = [sum(((pauli.z >> row) & 1) << col
                      for col, pauli in enumerate(transformed))
                  for row in range(rank, width)]
    if any(cross_rows):
        outer = [h(site) for site in range(rank, width)]
        word += outer + rectangular_shear(cross_rows, rank) + outer
    word += [h(site) for site in range(rank)]
    all_z = [transform(pauli, word) for pauli in paulis]
    count = len(paulis)
    assert all(pauli.x == 0 and pauli.z >> count == 0 for pauli in all_z)
    word += row_reduce([pauli.z for pauli in all_z], count, dual=True)
    for site, pauli in enumerate(paulis):
        corrected = transform(pauli, word)
        assert corrected.x == 0 and corrected.z == 1 << site
        assert corrected.phase % 2 == 0
        if corrected.phase == 2:
            word.append(("X", site, -1))
    assert [transform(pauli, word) for pauli in paulis] == [
        Pauli(0, 1 << site) for site in range(count)
    ]
    return word


def localize_block(paulis, width):
    x_basis = binary_basis(pauli.x for pauli in paulis)
    rank = len(x_basis)
    word = row_reduce(x_basis, width)
    z_basis = binary_basis(transform(pauli, word).z >> rank for pauli in paulis)
    word += row_reduce(z_basis, width - rank, start=rank, dual=True)
    active = rank + len(z_basis)
    assert active <= 2 * len(paulis)
    for pauli in paulis:
        output = transform(pauli, word)
        assert (output.x | output.z) >> active == 0
    return word, active


def random_band(randomness, width, count, x_rank):
    chart = [h(site) for site in range(x_rank)]
    for _ in range(2 * width):
        chart.append(s(randomness.randrange(width)))
        if width > 1:
            chart += cz(*randomness.sample(range(width), 2))
    for _ in range(3 * width):
        if width > 1:
            chart.append(cx(*randomness.sample(range(width), 2)))
    output = [transform(Pauli(0, 1 << site, 2 * randomness.randrange(2)), chart)
              for site in range(count)]
    if count > 1:
        for _ in range(2 * count):
            src, dst = randomness.sample(range(count), 2)
            output[dst] = output[dst].times(output[src])
    return output


def group_bands(bands, limit):
    blocks = []
    current = []
    occupied = 0
    for band in bands:
        if current and occupied + len(band) > limit:
            blocks.append(current)
            current = []
            occupied = 0
        if len(band) > limit:
            blocks.append([band])
        else:
            current.append(band)
            occupied += len(band)
    if current:
        blocks.append(current)
    return blocks


def exact_word(bands, width):
    word = []
    limit = max(1, int(width / math.log2(width + 2)))
    for block in group_bands(bands, limit):
        if sum(map(len, block)) > limit:
            assert len(block) == 1
            chart, active = [], width
        else:
            chart, active = localize_block(
                [pauli for band in block for pauli, _ in band], width
            )
        word += chart
        for band in block:
            normalization = normalize_band([transform(pauli, chart) for pauli, _ in band], active)
            word += normalization
            word += [("T" if sign == 1 else "TD", site, -1)
                     for site, (_, sign) in enumerate(band)]
            word += reverse_word(normalization)
        word += reverse_word(chart)
    return word


def dense_word(word, width):
    dimension = 1 << width
    arena = np.arange(dimension)
    output = np.eye(dimension, dtype=complex)
    for name, a, b in word:
        if name == "CX":
            output = output[arena ^ (((arena >> a) & 1) << b)]
        elif name == "X":
            output = output[arena ^ (1 << a)]
        elif name == "H":
            signs = 1 - 2 * ((arena >> a) & 1)
            output = (signs[:, None] * output + output[arena ^ (1 << a)]) / math.sqrt(2)
        else:
            angles = {"S": math.pi / 2, "SD": -math.pi / 2,
                      "T": math.pi / 4, "TD": -math.pi / 4}
            output = np.exp(1j * angles[name] * ((arena >> a) & 1))[:, None] * output
    return output


def dense_pauli(pauli, width):
    dimension = 1 << width
    matrix = np.zeros((dimension, dimension), dtype=complex)
    for col in range(dimension):
        sign = (-1) ** ((col & pauli.z).bit_count() % 2)
        matrix[col ^ pauli.x, col] = (1j ** pauli.phase) * sign
    return matrix


def dense_bands(bands, width):
    identity = np.eye(1 << width)
    output = identity
    for pauli, sign in itertools.chain.from_iterable(bands):
        phase = np.exp(1j * sign * math.pi / 4)
        local = ((1 + phase) * identity + (1 - phase) * dense_pauli(pauli, width)) / 2
        output = local @ output
    return output


def run():
    randomness = random.Random(304)
    signed_cases = 0
    for width in range(1, 13):
        for count in range(1, width + 1):
            for rank in range(count + 1):
                normalize_band(random_band(randomness, width, count, rank), width)
                signed_cases += 1

    local_cases = 0
    for width in range(2, 33, 2):
        for count in range(1, min(8, width) + 1):
            paulilist = []
            for _ in range(count):
                x, z = (randomness.getrandbits(width) for _ in range(2))
                phase = ((x & z).bit_count() + 2 * randomness.randrange(2)) % 4
                paulilist.append(Pauli(x, z, phase))
            localize_block(paulilist, width)
            local_cases += 1

    shear_cases = 0
    for control_width in range(1, 5):
        for targets in range(1, 5):
            rows = [randomness.getrandbits(control_width) for _ in range(targets)]
            rows[-1] = rows[0]
            word = rectangular_shear(rows, control_width)
            for value in range(1 << (control_width + targets)):
                action = value
                for _, control, target in word:
                    action ^= ((action >> control) & 1) << target
                expected = value
                for site, row in enumerate(rows, control_width):
                    expected ^= ((value & row).bit_count() % 2) << site
                assert action == expected
                shear_cases += 1

    literal_cases = 0
    max_error = 0.0
    for width in range(2, 7):
        for _ in range(12):
            bands = []
            for _ in range(4):
                count = randomness.randint(1, width)
                rank = randomness.randint(0, count)
                bands.append([(pauli, randomness.choice([-1, 1])) for pauli in
                              random_band(randomness, width, count, rank)])
            word = exact_word(bands, width)
            assert sum(name in {"T", "TD"} for name, _, _ in word) == sum(map(len, bands))
            literal = dense_word(word, width)
            direct = dense_bands(bands, width)
            error = np.linalg.norm(literal - direct, ord=2)
            assert error < 1e-11
            assert np.linalg.norm(dense_word(reverse_word(word), width) - direct.conj().T,
                                  ord=2) < 1e-11
            max_error = max(error, max_error)
            literal_cases += 1

    scalar = dense_word([(kind, 0, -1) for kind in ("S", "H") * 3], 1)
    assert np.max(np.abs(scalar - np.exp(1j * math.pi / 4) * np.eye(2))) < 1e-14
    negative_axis = dense_bands([[(Pauli(0, 1, 2), 1)]], 1)
    assert np.max(np.abs(negative_axis - np.exp(1j * math.pi / 4)
                         * dense_word([("TD", 0, -1)], 1))) < 1e-14
    translate = [cx(0, 2), cx(1, 2)]
    echoed = [s(2)] + translate + [("SD", 2, -1)] + translate
    echoed += cz(0, 2) + cz(1, 2) + [s(0), s(1)]
    assert np.max(np.abs(dense_word(echoed, 3) - dense_word(cz(0, 1), 3))) < 1e-14
    print(f"Checked {signed_cases} exact signed bands, {local_cases} noncommuting localizations, "
          f"{shear_cases} classical shear inputs, and {literal_cases} all-column word/inverse pairs.")
    print(f"Maximum forward operator-norm numerical error: {max_error:.3e}")


if __name__ == "__main__":
    run()
