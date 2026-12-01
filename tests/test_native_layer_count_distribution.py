"""Finite layer-count bounds and correlated native Pauli-packet checks."""

from fractions import Fraction
from itertools import combinations, product
from random import Random
import unittest

import numpy as np

from tests.exact_matrices import (
    CI, CO, CQ2, CZ, Q2, add, adjoint, eye, multiply, native_columns, scale,
)
from tests.test_clifford_orbit_query_rank import _rank
from tests.test_operator_source_compiler import _adjoint, _word_matrix


def _pair(left, right, width):
    mask = (1 << width) - 1
    return (((left & mask) & (right >> width))
            ^ ((right & mask) & (left >> width))).bit_count() % 2


def _gram_rank(axes, width):
    return _rank(sum(_pair(a, b, width) << i for i, b in enumerate(axes))
                 for a in axes)


def _pauli_cone(axes, width, probes, *, backward=False):
    order = range(len(axes) - 1, -1, -1) if backward else range(len(axes))
    reached = set()
    for i in order:
        if (any(_pair(axes[i], probe, width) for probe in probes)
                or any(_pair(axes[i], axes[j], width) for j in reached)):
            reached.add(i)
    return reached


def _profiles(total, maximum):
    if total == 0:
        yield ()
    for k in range(min(total, maximum), 0, -1):
        for rest in _profiles(total - k, k):
            yield (k, *rest)


class NativeLayerCountDistributionTests(unittest.TestCase):
    def test_native_prefix_packet_packing_and_relative_overlap(self):
        # A 2-by-2 binary matrix, four physical wires. Native gate
        # matrices are compared with the independently derived Pauli expansion
        # and relative-matrix contraction, including every physical column.
        q = 2
        size = 1 << (2 * q)
        matrices = [cols for cols in product(range(1 << q), repeat=q)
                    if _rank(cols) == q]

        def apply(cols, word):
            value = 0
            for j, col in enumerate(cols):
                if word >> j & 1:
                    value ^= col
            return value

        def transpose(cols):
            return tuple(sum(((cols[j] >> i) & 1) << j for j in range(q))
                         for i in range(q))

        def inverse(cols):
            return tuple(next(x for x in range(1 << q)
                              if apply(cols, x) == 1 << j) for j in range(q))

        def section(x, z):
            matrix = np.zeros((size, size), dtype=complex)
            for column in range(size):
                matrix[column ^ x, column] = (-1) ** ((z & column).bit_count())
            return matrix

        probe = section((1 << q) - 1, 0)
        packets = {}
        for cols in matrices:
            frame = [('CX', i, q + j) for j, col in enumerate(cols)
                     for i in range(q) if col >> i & 1]
            frame += [('H', i) for i in range(q)]
            word = ([('T', i) for i in range(q)] + _adjoint(frame)
                    + [('T', q + j) for j in range(q)] + frame)
            native = _word_matrix(2 * q, word)
            packet = native @ probe @ native.conj().T
            expected = np.zeros_like(packet)
            marginal = np.zeros(1 << q)
            for u, v in product(range(1 << q), repeat=2):
                alpha = apply(transpose(cols), u)
                pauli = section(((1 << q) - 1) ^ apply(cols, v), u | (v << q))
                coefficient = (0 if v & ~alpha else
                               2 ** (-(q + alpha.bit_count()) / 2)
                               * 1j ** (u.bit_count() - v.bit_count()))
                expected += coefficient * pauli
                actual_coefficient = np.trace(pauli.conj().T @ packet) / size
                marginal[v] += abs(actual_coefficient) ** 2
            np.testing.assert_allclose(packet, expected, atol=2e-14, rtol=0)
            np.testing.assert_allclose(
                marginal,
                [0.25 ** v.bit_count() * 0.75 ** (q - v.bit_count())
                 for v in range(1 << q)], atol=2e-14, rtol=0)
            np.testing.assert_allclose(
                _word_matrix(2 * q, word + _adjoint(word)), np.eye(size),
                atol=2e-14, rtol=0)
            self.assertEqual(sum(g[0] in ('T', 'TDG') for g in word), 2 * q)
            packets[cols] = packet

        relative_values = {}
        for left, right in product(matrices, repeat=2):
            relative = tuple(apply(transpose(right), col)
                             for col in transpose(inverse(left)))
            defect = tuple(col ^ (1 << j) for j, col in enumerate(relative))
            kernel_test = transpose(defect)
            expected_overlap = 0.0
            for alpha in range(1 << q):
                beta = apply(relative, alpha)
                common = sum(1 for v in range(1 << q)
                             if not v & ~(alpha & beta)
                             and apply(kernel_test, v) == 0)
                expected_overlap += common * 2 ** (
                    -q - (alpha.bit_count() + beta.bit_count()) / 2)
            overlap = np.trace(packets[left] @ packets[right]) / size
            self.assertAlmostEqual(overlap.real, expected_overlap, places=13)
            self.assertAlmostEqual(overlap.imag, 0, places=13)
            self.assertLessEqual(abs(overlap),
                                 0.75 ** _rank([a ^ b for a, b in zip(left, right)])
                                 + 2e-14)
            if defect in relative_values:
                self.assertAlmostEqual(overlap.real, relative_values[defect], places=13)
            relative_values[defect] = overlap.real
            if left != right:
                distance_squared = np.linalg.norm(
                    packets[left] - packets[right], 'fro') ** 2 / size
                self.assertGreaterEqual(distance_squared, 0.5 - 2e-14)

    def test_actual_band_insertion_response_and_return(self):
        # The odd-size companion of t^3+t+1 and its difference from I
        # are invertible. Emit their replacement in one common native
        # frame, independently of the two B words it must connect.
        q = 3
        width = 2 * q
        size = 1 << width
        old = (1, 2, 4)
        new = (2, 4, 3)
        self.assertEqual(_rank(new), q)
        self.assertEqual(_rank([a ^ b for a, b in zip(old, new)]), q)

        def apply(cols, word):
            value = 0
            for j, col in enumerate(cols):
                if word >> j & 1:
                    value ^= col
            return value

        def transpose(cols):
            n = len(cols)
            return tuple(sum(((cols[j] >> i) & 1) << j for j in range(n))
                         for i in range(n))

        def inverse(cols):
            return tuple(next(x for x in range(1 << len(cols))
                              if apply(cols, x) == 1 << j)
                         for j in range(len(cols)))

        def b_word(cols):
            frame = [('CX', i, q + j) for j, col in enumerate(cols)
                     for i in range(q) if col >> i & 1]
            frame += [('H', i) for i in range(q)]
            return (_adjoint(frame) + [('T', q + j) for j in range(q)]
                    + frame)

        def trace(matrix):
            return np.trace(matrix) / size

        # C=H_first U_{D^{-T}} maps the 2q distinct Z axes to the
        # combined new/old lists. Gaussian elimination only synthesizes
        # this Clifford frame; it does not use either response formula.
        axis_cols = tuple(col | (1 << (q + j))
                          for cols in (new, old) for j, col in enumerate(cols))
        self.assertEqual(_rank(axis_cols), width)
        rows = list(inverse(axis_cols))  # rows of D^{-T}
        elimination = []

        def add_row(control, target):
            rows[target] ^= rows[control]
            elimination.append(('CX', control, target))

        for pivot in range(width):
            source = next(i for i in range(pivot, width) if rows[i] >> pivot & 1)
            if source != pivot:
                add_row(source, pivot)
                add_row(pivot, source)
                add_row(source, pivot)
            for target in range(width):
                if target != pivot and rows[target] >> pivot & 1:
                    add_row(pivot, target)
        self.assertEqual(rows, [1 << j for j in range(width)])
        frame = list(reversed(elimination)) + [('H', i) for i in range(q)]
        layer = [('T', i) for i in range(q)] + [('TDG', q + i) for i in range(q)]
        bridge_word = _adjoint(frame) + layer + frame
        self.assertEqual(len({gate[1] for gate in layer}), width)
        self.assertEqual(sum(g[0] in ('T', 'TDG') for g in bridge_word), 2 * q)

        a_word = [('T', i) for i in range(q)]
        a = _word_matrix(width, a_word)
        b_old, b_new = (_word_matrix(width, b_word(cols)) for cols in (old, new))
        bridge = _word_matrix(width, bridge_word)
        np.testing.assert_allclose(bridge, b_new @ b_old.conj().T, atol=4e-14, rtol=0)
        np.testing.assert_allclose(bridge @ b_old @ a, b_new @ a, atol=4e-14, rtol=0)
        return_word = (a_word + b_word(old) + bridge_word
                       + _adjoint(b_word(new)) + _adjoint(a_word))
        self.assertEqual(sum(g[0] in ('T', 'TDG') for g in return_word), 6 * q)
        # Exact Q(sqrt(2), i), every physical input column, including
        # arbitrary dirty superpositions: no prefix return is assumed.
        self.assertEqual(native_columns(width, return_word), eye(size))

        probe = _word_matrix(width, [('X', i) for i in range(q)])
        first_packet = a @ probe @ a.conj().T
        packets = [b @ first_packet @ b.conj().T for b in (b_old, b_new)]
        self.assertLessEqual(abs(trace(packets[1] @ packets[0])), 0.75 ** q + 4e-14)
        self.assertAlmostEqual(trace(packets[1] @ bridge @ packets[0]
                                     @ bridge.conj().T), 1, places=13)

        gamma = 2 ** -0.5
        responses = []
        for cols, packet in zip((old, new), packets):
            values = {}
            for w in range(1, 1 << q):
                pivot = (w & -w).bit_length() - 1
                parity = [('CX', i, pivot) for i in range(q)
                          if i != pivot and w >> i & 1]
                insertion = _word_matrix(
                    width, parity + [('T', pivot)] + _adjoint(parity))
                actual = trace(packet @ insertion @ packet @ insertion.conj().T)
                expected = ((1 + gamma) / 2 + (1 - gamma) / 2
                            * (-1) ** w.bit_count()
                            * 2 ** -apply(transpose(cols), w).bit_count())
                self.assertAlmostEqual(actual, expected, places=13)
                values[w] = actual
            responses.append(values)
        self.assertAlmostEqual(abs(responses[0][2] - responses[1][2]),
                               (1 - gamma) / 8, places=13)

        self.assertAlmostEqual(trace(first_packet @ packets[0]),
                               ((1 + gamma) / 2) ** q, places=13)
        np.testing.assert_allclose(b_old.conj().T @ packets[0] @ b_old,
                                   first_packet, atol=4e-14, rtol=0)

        # A nonzero parity polynomial with E=B_old keeps BOTH exterior
        # B words. Compare its scalar phase average with native gates.
        phase_average = 0.0
        omega = np.exp(1j * np.pi / 4)
        for z in range(1 << q):
            mean = sum(omega ** (2 * (apply(transpose(old), x) ^ z).bit_count()
                                - (apply(transpose(new), x) ^ z).bit_count())
                       for x in range(1 << q)) / (1 << q)
            phase_average += abs(mean) ** 2 / (1 << q)
        actual = trace(packets[1] @ b_old @ packets[0] @ b_old.conj().T)
        self.assertAlmostEqual(actual, phase_average, places=13)

    def test_terminal_quotient_initialized_profiles_and_clean_support(self):
        # Three physical wires: dirty 0, logical 1, clean 2. Exact native
        # columns are compared with a quotient-phase decoder on all eight
        # members of an affine Pauli family, including its phase carry.
        width, size = 3, 8
        i_power = (CO, CI, -CO, -CI)
        root_half = Q2(0, Fraction(1, 2))
        omega = CQ2(root_half, root_half)
        eighth_roots = [CO]
        for _ in range(7):
            eighth_roots.append(eighth_roots[-1] * omega)

        def pauli(w, x, z, phase=CO):
            result = [[CZ for _ in range(1 << w)] for _ in range(1 << w)]
            for column in range(1 << w):
                result[column ^ x][column] = phase * (-1) ** (z & column).bit_count()
            return result

        def conjugate(unitary, operator):
            return multiply(multiply(unitary, operator), adjoint(unitary))

        def trace(matrix):
            return sum((row[j] for j, row in enumerate(matrix)), CZ)

        observable = pauli(width, 3, 1, CI)  # Y_dirty X_logical
        quotient_phase = [[eighth_roots[(row >> 1) & 1] if row == col else CZ
                           for col in range(size)] for row in range(size)]
        swap = [('CX', 0, 2), ('CX', 2, 0), ('CX', 0, 2)]

        for full_support in (True, False):
            with self.subTest(full_support=full_support):
                if full_support:
                    q = 2
                    c_word = swap + [('H', 0), ('S', 1)]
                    # Prefix T_2 changes the actual dirty input. Its later
                    # inverse cancels; the fixed section y_2=0 saw neither.
                    middle = [('T', 2), ('T', 1), ('TDG', 2)]
                    logical = [('S', 1), ('T', 1), ('H', 1), ('T', 1),
                               ('H', 1), ('TDG', 1), ('SDG', 1)]
                    dirty_image = 2
                else:
                    q = 1
                    c_word = [('S', 1)]
                    # p(y)=y_1+2*y_0*y_2. The clean slice is y_2=0,
                    # so p'=y_1 agrees on the code and differs off it.
                    middle = [('T', 1), ('T', 0), ('T', 2),
                              ('CX', 2, 0), ('TDG', 0), ('CX', 2, 0)]
                    logical = [('T', 1)]
                    dirty_image = 0
                outer = [('T', j) for j in range(q)] + [('H', j) for j in range(q)]
                b_word = c_word + outer
                word = b_word + middle + _adjoint(b_word)
                native = native_columns(width, word)
                expected = native_columns(width, logical)
                code = [row[:4] for row in native]
                self.assertEqual(code, [row[:4] for row in expected])
                if full_support:
                    self.assertEqual(native, expected)
                    self.assertEqual(
                        native_columns(width, b_word + [('T', 2)] + _adjoint(b_word)),
                        native_columns(width, [('T', 0)]))
                    for t in range(4):
                        y = t  # fixed quotient section y_2=0
                        restricted_bands = [(y >> 2) & 1, (y >> 1) & 1,
                                            -((y >> 2) & 1)]
                        self.assertEqual(restricted_bands, [0, (t >> 1) & 1, 0])
                else:
                    self.assertNotEqual(native, expected)
                    self.assertNotEqual(quotient_phase,
                                        native_columns(width, middle))

                c_matrix = native_columns(width, c_word)
                outer_matrix = native_columns(width, outer)
                b_code = native_columns(width, b_word, columns=range(4))
                projector = multiply(b_code, adjoint(b_code))
                clean_image = pauli(width, 1, 0) if full_support else pauli(width, 0, 4)
                self.assertEqual(projector, scale(add(eye(size), conjugate(
                    outer_matrix, clean_image)), Fraction(1, 2)))
                if full_support:
                    self.assertEqual([projector[y][y] for y in range(size)],
                                     [CQ2(Q2(Fraction(1, 2),
                                              Fraction(-1 if y & 1 else 1, 4)))
                                      for y in range(size)])
                    self.assertNotEqual(projector[0][1], CZ)
                else:
                    self.assertEqual(projector,
                                     [[CO if row == col and row < 4 else CZ
                                       for col in range(size)] for row in range(size)])
                reconstructed_code = multiply(
                    adjoint(native_columns(width, b_word)),
                    multiply(quotient_phase, b_code))
                self.assertEqual(reconstructed_code, code)

                # Store the original phase bc and Clifford cocycle a
                # separately. Their sum has cubic high bit abc, so assuming
                # quadratic phase digits after conjugation would be wrong.
                recorded_observable = pauli(
                    width, (1 << dirty_image) | 2, (1 << dirty_image) | 2, -CO)
                self.assertEqual(conjugate(c_matrix, observable), recorded_observable)
                decoded_observable = conjugate(outer_matrix, recorded_observable)
                decoded_middle = multiply(multiply(adjoint(quotient_phase),
                                                    decoded_observable), quotient_phase)
                direct_observable = multiply(multiply(adjoint(code), observable), code)
                high_bits = []
                for a, b, c in product((0, 1), repeat=3):
                    original = pauli(width, b | (a << 1), c, i_power[b * c])
                    recorded = pauli(width, (b << dirty_image) | (a << 1),
                                     (c << dirty_image) | (a << 1),
                                     i_power[(b * c + a) % 4])
                    self.assertEqual(conjugate(c_matrix, original), recorded)
                    high_bits.append((b * c + a) // 2)
                    probe_code = [row[:4] for row in original[:4]]
                    direct = trace(multiply(probe_code, direct_observable)) / 4
                    transported = conjugate(outer_matrix, recorded)
                    decoded = trace(multiply(multiply(projector, transported),
                                             decoded_middle)) / 4
                    self.assertEqual(direct, decoded)
                    if a == b == c == 1:
                        expected_bias = (Q2(1) + root_half) / 2 if full_support else root_half
                        self.assertEqual(direct, CQ2(expected_bias))
                self.assertEqual(sum(high_bits) % 2, 1)

        # A single independent-axis native band with deficient crossing
        # invalidates the clean-projector support dichotomy outside the
        # stated transverse grammar: T(X_0)T(X_0 Z_1).
        frame = [('CX', 0, 1), ('H', 0)]
        band = _adjoint(frame) + [('T', 0), ('T', 1)] + frame
        columns = native_columns(2, band, columns=(0, 2))
        projector = multiply(columns, adjoint(columns))
        expected = [[CZ for _ in range(4)] for _ in range(4)]
        expected[0][0] = expected[1][1] = CQ2(Fraction(1, 2))
        expected[0][1], expected[1][0] = CI / 2, -CI / 2
        expected[2][2] = CO
        self.assertEqual(projector, expected)

    def test_weighted_cubic_carry_and_clifford_phase_gap(self):
        root_half = Q2(0, Fraction(1, 2))
        kappa = (Q2(1) - root_half) / 2
        omega = CQ2(root_half, root_half)
        roots = [CO]
        for _ in range(7):
            roots.append(roots[-1] * omega)

        # A linear exponent can have a quartic high binary digit.
        # Four literal T gates give p(x)=|x|, whose high bit is AND_4.
        phase = native_columns(4, [('T', j) for j in range(4)])
        self.assertEqual(phase, [[roots[row.bit_count()] if row == col else CZ
                                 for col in range(16)] for row in range(16)])
        high_digit = [(x.bit_count() >> 2) & 1 for x in range(16)]
        self.assertEqual(high_digit, [0] * 15 + [1])
        self.assertEqual(sum(high_digit) % 2, 1)  # fourth Boolean derivative

        # The full Clifford gap is attained: H has flat affine support,
        # and the normalized squared commutator with a literal T is 2*kappa.
        t_gate = native_columns(1, [('T', 0)])
        hadamard = native_columns(1, [('H', 0)])
        difference = add(multiply(t_gate, hadamard),
                         scale(multiply(hadamard, t_gate), -1))
        energy = sum((entry.abs2() for row in difference for entry in row), Q2()) / 2
        self.assertEqual(energy, 2 * kappa)

    def test_deficient_crossing_nonaffine_terminal_quotient(self):
        # Clean 0, dirty 1 and 3, logical 2. The clean projector has
        # non-affine support, and the middle phase is periodic only there.
        width, size = 4, 16
        root_half = Q2(0, Fraction(1, 2))
        kappa = (Q2(1) - root_half) / 2
        omega = CQ2(root_half, root_half)
        eighth_roots = [CO]
        for _ in range(7):
            eighth_roots.append(eighth_roots[-1] * omega)
        i_power = (CO, CI, -CO, -CI)

        def pauli(x, z, phase=CO):
            result = [[CZ for _ in range(size)] for _ in range(size)]
            for column in range(size):
                result[column ^ x][column] = phase * (-1) ** (z & column).bit_count()
            return result

        def conjugate(unitary, operator):
            return multiply(multiply(unitary, operator), adjoint(unitary))

        def trace(matrix):
            return sum((row[j] for j, row in enumerate(matrix)), CZ)

        def diagonal(phase):
            return [[eighth_roots[phase(row) % 8] if row == col else CZ
                     for col in range(size)] for row in range(size)]

        # These are the two actual independent native axes, not a
        # replacement basis of their span. Their crossing rank is one.
        axes = [1 << width, 3 << width]  # Z_0, Z_0 Z_1
        middle_basis = [1, 2 << width, 4 << width, 8 << width]
        self.assertEqual(_rank(axes), 2)
        self.assertEqual(_rank(sum(_pair(axis, other, width) << j
                                   for j, other in enumerate(middle_basis))
                               for axis in axes), 1)
        a_word = [('CX', 0, 1), ('T', 0), ('T', 1), ('CX', 0, 1)]
        self.assertEqual(native_columns(width, a_word), diagonal(
            lambda y: (y & 1) + ((y ^ (y >> 1)) & 1)))
        c_word = [('H', 0), ('S', 2)]
        outer = a_word + [('H', 0)]
        b_word = c_word + outer

        # Seven literal parity-T words emit 4*y_0*y_1*y_3 modulo eight.
        # The first dirty T_3 is canceled only by the final actual inverse.
        phase_terms = [(8, 1), (4, 1)]
        for degree in (1, 2, 3):
            for subset in combinations((0, 1, 3), degree):
                phase_terms.append((sum(1 << j for j in subset),
                                    1 if degree % 2 else -1))
        phase_terms.append((8, -1))
        middle = []
        section_phase = [0] * 8
        for mask, orientation in phase_terms:
            pivot = (mask & -mask).bit_length() - 1
            parity = [('CX', j, pivot) for j in range(width)
                      if j != pivot and mask >> j & 1]
            middle += parity + [('T' if orientation == 1 else 'TDG', pivot)]
            middle += _adjoint(parity)
            for t in range(8):  # fixed global section y_3=0
                section_phase[t] += orientation * ((mask & t).bit_count() % 2)
        def phase(y):
            return (((y >> 2) & 1)
                    + 4 * (y & 1) * ((y >> 1) & 1) * ((y >> 3) & 1))

        actual_phase = native_columns(width, middle)
        self.assertEqual(actual_phase, diagonal(phase))
        self.assertEqual([value % 8 for value in section_phase],
                         [(t >> 2) & 1 for t in range(8)])
        quotient_phase = diagonal(lambda y: (y >> 2) & 1)

        code_indices = list(range(0, size, 2))
        b_matrix = native_columns(width, b_word)
        b_code = native_columns(width, b_word, columns=code_indices)
        projector = multiply(b_code, adjoint(b_code))
        expected = [[CZ for _ in range(size)] for _ in range(size)]
        for offset in range(0, size, 4):
            expected[offset][offset] = expected[offset + 1][offset + 1] = CO / 2
            expected[offset][offset + 1] = CI / 2
            expected[offset + 1][offset] = -CI / 2
            expected[offset + 2][offset + 2] = CO
        self.assertEqual(projector, expected)
        support = {y for y in range(size) if projector[y][y] != CZ}
        self.assertEqual(support, {y for y in range(size) if y & 3 != 3})
        self.assertEqual(len(support), 12)  # not the size of an affine space
        for y in support:
            self.assertEqual(projector[y][y].imag, Q2())
            self.assertGreaterEqual(projector[y][y].real, kappa)

        # The clean image is a Hermitian Clifford with uniform modulus on
        # nonzero entries; its clean-projector support is still non-affine.
        clean_image = add(scale(projector, 2), scale(eye(size), -1))
        self.assertEqual({entry.abs2() for row in clean_image for entry in row
                          if entry != CZ}, {Q2(1)})
        for axis, image in ((pauli(1, 0), pauli(1, 0, -CO)),
                            (pauli(0, 1), pauli(0, 3, -CO)),
                            (pauli(2, 0), pauli(3, 2, CI)),
                            (pauli(0, 2), pauli(0, 2))):
            self.assertEqual(conjugate(clean_image, axis), image)
        shift = pauli(8, 0)
        self.assertEqual(conjugate(shift, projector), projector)
        self.assertEqual({y ^ 8 for y in support}, support)
        self.assertTrue(all(phase(y) % 8 == phase(y ^ 8) % 8 for y in support))
        commutator = add(multiply(actual_phase, shift),
                         scale(multiply(shift, actual_phase), -1))
        self.assertNotEqual(commutator, scale(eye(size), 0))
        self.assertEqual(multiply(commutator, b_code),
                         [[CZ] * 8 for _ in range(size)])

        # Q Pi=(Q+Q Q_c)/2 is a coherent sum of two Clifford images.
        # Both global commutators are nonzero but cancel on the occupied code.
        self.assertEqual(multiply(actual_phase, clean_image),
                         multiply(clean_image, actual_phase))
        partner = multiply(shift, clean_image)
        partner_commutator = add(multiply(actual_phase, partner),
                                 scale(multiply(partner, actual_phase), -1))
        self.assertEqual(partner_commutator, scale(commutator, -1))
        self.assertEqual(trace(multiply(adjoint(shift), partner)), CZ)
        self.assertEqual(multiply(commutator, projector), scale(eye(size), 0))

        # An extra actual dirty T preserves the clean sector but gives a
        # nonzero occupied control, above the two-Clifford gap kappa^2/16.
        bad_phase = native_columns(width, middle + [('T', 3)])
        bad_commutator = add(multiply(bad_phase, shift),
                             scale(multiply(shift, bad_phase), -1))
        occupied_bad = multiply(bad_commutator, projector)
        energy = sum((entry.abs2() for row in occupied_bad for entry in row), Q2()) / size
        self.assertEqual(energy, 2 * kappa)
        self.assertGreaterEqual(energy, kappa * kappa / 16)
        self.assertEqual(multiply(bad_phase, clean_image),
                         multiply(clean_image, bad_phase))

        native = native_columns(width, b_word + middle + _adjoint(b_word))
        logical = native_columns(width, [('T', 2)])
        code = [[row[j] for j in code_indices] for row in native]
        self.assertEqual(code, [[row[j] for j in code_indices] for row in logical])
        self.assertNotEqual(native, logical)
        self.assertEqual(multiply(adjoint(b_matrix),
                                  multiply(quotient_phase, b_code)), code)
        self.assertEqual(native_columns(width, b_word + [('T', 3)] + _adjoint(b_word)),
                         native_columns(width, [('T', 3)]))

        # Z_1 is a conserved pure-dirty defect axis. Freeze its +1 slice
        # mathematically, then use the same section y_1=y_3=0 for an actual
        # added logical T band. Its emitted inverse restores the prior word.
        self.assertEqual(conjugate(b_matrix, pauli(0, 2)), pauli(0, 2))
        section = [(t & 1) | ((t & 2) << 1) for t in range(4)]
        self.assertEqual([phase(y) % 8 for y in section], [0, 0, 1, 1])
        self.assertEqual([(phase(y) + ((y >> 2) & 1)) % 8 for y in section],
                         [0, 0, 2, 2])
        updated_word = b_word + middle + [('T', 2)] + _adjoint(b_word)
        self.assertEqual(native_columns(width, updated_word, columns=code_indices),
                         native_columns(width, [('S', 2)], columns=code_indices))
        self.assertEqual(native_columns(
            width, b_word + middle + [('T', 2), ('TDG', 2)] + _adjoint(b_word),
            columns=code_indices), code)

        observable = pauli(6, 2, CI)  # Y_dirty1 X_logical2
        c_matrix = native_columns(width, c_word)
        outer_matrix = native_columns(width, outer)
        recorded_observable = pauli(6, 6, -CO)
        self.assertEqual(conjugate(c_matrix, observable), recorded_observable)
        decoded_middle = multiply(multiply(adjoint(quotient_phase), conjugate(
            outer_matrix, recorded_observable)), quotient_phase)
        direct_observable = multiply(multiply(adjoint(code), observable), code)
        frozen_indices = [i for i, y in enumerate(code_indices) if not y & 2]
        logical_observable = multiply(multiply(adjoint(code), pauli(4, 0)), code)
        logical_bias = []
        for bit in (0, 1):
            logical_probe = pauli(bit << 2, 0)
            on_code = [[logical_probe[i][j] for j in code_indices] for i in code_indices]
            product_on_code = multiply(on_code, logical_observable)
            logical_bias.append(sum((product_on_code[i][i] for i in frozen_indices), CZ) / 4)
        self.assertEqual(logical_bias, [CZ, CQ2(root_half)])
        values, frozen_values, high_bits = [], [], []
        for a, b, c in product((0, 1), repeat=3):
            probe = pauli((a << 1) | (b << 2), c << 1, i_power[a * c])
            recorded = pauli((a << 1) | (b << 2), (c << 1) | (b << 2),
                             i_power[(a * c + b) % 4])
            self.assertEqual(conjugate(c_matrix, probe), recorded)
            probe_code = [[probe[i][j] for j in code_indices] for i in code_indices]
            product_on_code = multiply(probe_code, direct_observable)
            direct = trace(product_on_code) / 8
            decoded = trace(multiply(multiply(projector, conjugate(
                outer_matrix, recorded)), decoded_middle)) / 8
            self.assertEqual(direct, decoded)
            # Exact return permits freezing only after the original dirty
            # trace filter: the dirty probe must match the output Y_1 label.
            self.assertEqual(direct, logical_bias[b] if a == c == 1 else CZ)
            values.append(direct)
            frozen_values.append(sum((product_on_code[i][i] for i in frozen_indices), CZ) / 4)
            high_bits.append((a * c + b) // 2)
        self.assertEqual(values, [CZ] * 7 + [CQ2(root_half)])
        # Omitting that filter gives a spurious imaginary coefficient:
        # X_1 Y_1=i Z_1 has expectation i on the frozen +1 eigenslice.
        self.assertEqual(frozen_values, [CZ] * 6 + [CI * root_half, CQ2(root_half)])
        # Original phase ac and Clifford cocycle b are separate records;
        # adding them creates the cubic high bit abc.
        self.assertEqual(sum(high_bits) % 2, 1)

    def test_two_band_signed_involution_identity(self):
        root_half = Q2(0, Fraction(1, 2))
        x = [[CZ, CO], [CO, CZ]]
        y = [[CZ, -CI], [CI, CZ]]
        z = [[CO, CZ], [CZ, -CO]]
        q1 = scale(add(y, z), root_half)
        q2 = add(scale(z, root_half), scale(add(x, y), Fraction(1, 2)))
        x_band = [('H', 0), ('T', 0), ('H', 0)]
        z_band = [('T', 0)]
        z_word = [('S', 0), ('S', 0)]
        self.assertEqual(native_columns(1, x_band + z_word + _adjoint(x_band)), q1)
        self.assertEqual(native_columns(
            1, z_band + x_band + z_word + _adjoint(x_band) + _adjoint(z_band)), q2)
        for axis, expected in ((x, scale(x, -1)), (y, z), (z, y)):
            self.assertEqual(multiply(multiply(q1, axis), q1), expected)

        # This exact eight-member identity supplies the induction step in
        # the analytic hierarchy obstruction; it is not a finite search
        # over hierarchy levels or a test of general profile compression.
        for alpha, beta, gamma in product((-1, 1), repeat=3):
            with self.subTest(signs=(alpha, beta, gamma)):
                q = add(scale(z, alpha * root_half),
                        scale(add(scale(x, beta), scale(y, gamma)), Fraction(1, 2)))
                image = add(scale(z, alpha * beta * root_half),
                            scale(add(scale(x, -1), scale(y, beta * gamma)),
                                  Fraction(1, 2)))
                self.assertEqual(multiply(q, q), eye(2))
                self.assertEqual(multiply(multiply(q, x), q), image)
                for axis in (eye(2), x, y, z):
                    for orientation in (-1, 1):
                        self.assertNotEqual(q, scale(axis, orientation))

    def test_two_level_returned_controlled_parity_centralizers(self):
        root_half = Q2(0, Fraction(1, 2))
        x = [[CZ, CO], [CO, CZ]]
        y = [[CZ, -CI], [CI, CZ]]
        z = [[CO, CZ], [CZ, -CO]]
        q1 = scale(add(y, z), root_half)
        q2 = add(scale(z, root_half), scale(add(x, y), Fraction(1, 2)))

        def tensor(left, right):
            return [[a * b for a in row_a for b in row_b]
                    for row_a in left for row_b in right]

        def pauli(width, px, pz):
            result = [[CZ for _ in range(1 << width)] for _ in range(1 << width)]
            for column in range(1 << width):
                result[column ^ px][column] = CO * (-1) ** (column & pz).bit_count()
            return result

        for dirty in (1, 2):
            with self.subTest(dirty=dirty):
                width, clean = dirty + 1, dirty
                size, dim = 1 << width, 1 << dirty
                x_band = ([('H', i) for i in range(dirty)]
                          + [('T', i) for i in range(dirty)]
                          + [('H', i) for i in range(dirty)])
                z_band = [('T', i) for i in range(dirty)]
                middle = [gate for i in range(dirty)
                          for gate in [('H', i), ('CX', clean, i), ('H', i)]]
                first_word = x_band + middle + _adjoint(x_band)
                second_word = z_band + first_word + _adjoint(z_band)
                first = native_columns(width, first_word)
                second = native_columns(width, second_word)
                for matrix, one_wire in ((first, q1), (second, q2)):
                    block = [[CO]]
                    for _ in range(dirty):
                        block = tensor(block, one_wire)
                    expected = [[CZ for _ in range(size)] for _ in range(size)]
                    for row in range(dim):
                        expected[row][row] = CO
                        for column in range(dim):
                            expected[dim + row][dim + column] = block[row][column]
                    # Every physical column is exact. In particular the
                    # clean-zero block returns arbitrary dirty/reference
                    # inputs, while the rejected clean block is nontrivial.
                    self.assertEqual(matrix, expected)

                dirty_centralizers = []
                for matrix in (first, second):
                    centralizer = []
                    for px, pz in product(range(dim), repeat=2):
                        p = pauli(width, px, pz)
                        if multiply(matrix, p) == multiply(p, matrix):
                            centralizer.append((px, pz))
                    dirty_centralizers.append(centralizer)
                self.assertEqual(dirty_centralizers[0],
                                 [(px, 0) for px in range(dim) if px.bit_count() % 2 == 0])
                self.assertEqual(dirty_centralizers[1], [(0, 0)])
                physical_centralizer = []
                for px, pz in product(range(size), repeat=2):
                    p = pauli(width, px, pz)
                    if multiply(second, p) == multiply(p, second):
                        physical_centralizer.append((px, pz))
                self.assertEqual(physical_centralizer, [(0, 0), (0, 1 << clean)])
                for word, t_count in ((first_word, 2 * dirty),
                                      (second_word, 4 * dirty)):
                    self.assertEqual(sum(g[0] in ('T', 'TDG') for g in word), t_count)
                    self.assertEqual(sum(g[0] not in ('T', 'TDG') for g in word),
                                     7 * dirty)
                self.assertEqual(native_columns(width, second_word + _adjoint(second_word)),
                                 eye(size))

    def test_returned_control_has_logical_observable_echo(self):
        # Two arbitrary dirty wires, one clean control, one logical target.
        # Literal parity/Toffoli/uncompute makes this a compiler observable
        # W^dagger Z_logical W, including its paid native inverse.
        dirty, clean, logical, width = 2, 2, 3, 4
        size = 1 << width
        x_band = ([('H', i) for i in range(dirty)]
                  + [('T', i) for i in range(dirty)]
                  + [('H', i) for i in range(dirty)])
        z_band = [('T', i) for i in range(dirty)]
        parity = [('CX', i, 0) for i in range(1, dirty)]
        toffoli = [('H', logical), ('CX', 0, logical), ('TDG', logical),
                   ('CX', clean, logical), ('T', logical), ('CX', 0, logical),
                   ('TDG', logical), ('CX', clean, logical), ('T', 0),
                   ('T', logical), ('H', logical), ('CX', clean, 0),
                   ('T', clean), ('TDG', 0), ('CX', clean, 0)]
        controlled_parity = parity + toffoli + _adjoint(parity)
        expected = [[CZ for _ in range(size)] for _ in range(size)]
        for column in range(size):
            flip = ((column >> clean) & 1) * ((column & 3).bit_count() % 2)
            expected[column ^ (flip << logical)][column] = CO
        self.assertEqual(native_columns(width, controlled_parity), expected)
        compiler = (z_band + x_band + controlled_parity
                    + _adjoint(x_band) + _adjoint(z_band))
        code_indices = [column for column in range(size) if not column & (1 << clean)]
        self.assertEqual(native_columns(width, compiler, columns=code_indices),
                         native_columns(width, [], columns=code_indices))
        logical_z = [('S', logical), ('S', logical)]
        observable = compiler + logical_z + _adjoint(compiler)
        middle = [gate for i in range(dirty)
                  for gate in [('H', i), ('CX', clean, i), ('H', i)]]
        direct = (z_band + x_band + middle + _adjoint(x_band)
                  + _adjoint(z_band) + logical_z)
        self.assertEqual(native_columns(width, observable), native_columns(width, direct))
        for word, t_count, clifford_count in (
                (compiler, 4 * dirty + 7, 6 * dirty + 6),
                (observable, 8 * dirty + 14, 12 * dirty + 14)):
            self.assertTrue(all(g[0] in ('H', 'S', 'CX', 'T', 'TDG') for g in word))
            self.assertEqual(sum(g[0] in ('T', 'TDG') for g in word), t_count)
            self.assertEqual(sum(g[0] in ('H', 'S', 'CX') for g in word), clifford_count)

    def test_initialized_surrogate_equality_is_not_clifford_congruence(self):
        # Dirty 0 is arbitrary, logical 1, clean 2. Both compilers return
        # all work before and after the same Clifford update. Their actual
        # Pauli echoes agree only on the original initialized code.
        width, logical, clean = 3, 1, 2
        code_indices = range(4)
        clean_x = [('H', clean), ('S', clean), ('S', clean), ('H', clean)]
        logical_x = [('H', logical), ('S', logical), ('S', logical), ('H', logical)]
        logical_z = [('S', logical), ('S', logical)]
        identity_code = native_columns(width, [], columns=code_indices)
        logical_z_code = native_columns(width, logical_z, columns=code_indices)
        for compiler, updated_logical, sign in (
                ([], [], 1), ([('CX', clean, logical)], logical_x, -1)):
            with self.subTest(compiler=compiler):
                self.assertEqual(native_columns(width, compiler, columns=code_indices),
                                 identity_code)
                echo = compiler + logical_z + _adjoint(compiler)
                expected_echo = logical_z + ([('S', clean), ('S', clean)] if compiler else [])
                self.assertEqual(native_columns(width, echo), native_columns(width, expected_echo))
                self.assertEqual(native_columns(width, echo, columns=code_indices), logical_z_code)

                # X is its own inverse, emitted entirely in H and S.
                updated = clean_x + compiler + clean_x
                updated_inverse = clean_x + _adjoint(compiler) + clean_x
                updated_echo = updated + logical_z + updated_inverse
                self.assertTrue(all(g[0] in ('H', 'S', 'CX') for g in updated_echo))
                self.assertEqual(native_columns(width, updated, columns=code_indices),
                                 native_columns(width, updated_logical, columns=code_indices))
                self.assertEqual(native_columns(width, updated_echo),
                                 native_columns(width, clean_x + echo + clean_x))
                self.assertEqual(native_columns(width, updated_echo, columns=code_indices),
                                 scale(logical_z_code, sign))

    def test_exact_causal_pruning_with_transported_inverse_probe(self):
        width, address, target, dirty, clean = 4, 0, 1, 2, 3
        axes = (1 << dirty, 1 << (width + target),
                (1 << target) | (1 << (width + dirty)),
                1 << dirty, 1 << (width + clean))
        mixed_frame = [('CX', dirty, target), ('H', target)]
        rotations = ([('H', dirty), ('TDG', dirty), ('H', dirty)],
                     [('T', target)],
                     _adjoint(mixed_frame) + [('TDG', target)] + mixed_frame,
                     [('H', dirty), ('T', dirty), ('H', dirty)],
                     [('TDG', clean)])
        outer = [('CX', target, address), ('S', target)]
        probe = [('X', target)]
        forward = _pauli_cone(axes, width, (1 << target,))
        backward = _pauli_cone(axes, width, (1 << target,), backward=True)
        self.assertEqual(forward, {1, 2, 3})
        self.assertEqual(backward, {1})

        word = [gate for rotation in rotations for gate in rotation] + outer
        forward_word = [gate for i in sorted(forward) for gate in rotations[i]] + outer
        actual = native_columns(width, _adjoint(word) + probe + word)
        self.assertEqual(actual, native_columns(
            width, _adjoint(forward_word) + probe + forward_word))
        self.assertNotEqual(actual, native_columns(width, probe))

        # C P C† is the input probe for the actual reverse orientation.
        # Its transported label is P after removing the emitted C†.
        inverse_probe = _adjoint(outer) + probe + outer
        backward_word = [gate for i in sorted(backward) for gate in rotations[i]] + outer
        self.assertEqual(native_columns(width, word + inverse_probe + _adjoint(word)),
                         native_columns(width, backward_word + inverse_probe
                                        + _adjoint(backward_word)))

    def test_two_boundary_trace_pruning_and_returned_pair_sign(self):
        width, address, target, dirty, clean = 4, 0, 1, 2, 3
        p_word, q_word = [('X', target)], [('X', address)]

        def pair_observable(wire_count, word):
            pauli_image = _adjoint(word) + p_word + word
            return native_columns(wire_count, (q_word + pauli_image) * 2)

        def parity_rotation(controls, gate):
            parity = [('CX', i, target) for i in controls]
            return parity + [(gate, target)] + _adjoint(parity)

        # The first clean rotation is outside F. The final one is outside B.
        # The middle X_clean rotation needs the clean terminal probe, even
        # though the address translator commutes with its axis.
        triple_z = sum(1 << (width + i) for i in (address, target, clean))
        axes = (1 << clean, triple_z, 1 << clean, 1 << (width + clean))
        rotations = ([('H', clean), ('TDG', clean), ('H', clean)],
                     parity_rotation((address, clean), 'TDG'),
                     [('H', clean), ('T', clean), ('H', clean)],
                     [('T', clean)])
        measured_z = [1 << (width + i) for i in (address, target, clean)]
        forward = _pauli_cone(axes, width, (1 << target,))
        backward = _pauli_cone(axes, width, [1 << address, *measured_z], backward=True)
        self.assertEqual(forward, {1, 2, 3})
        self.assertEqual(backward, {0, 1, 2})
        word = [gate for rotation in rotations for gate in rotation]
        reduced = [gate for i in sorted(forward & backward) for gate in rotations[i]]
        full = pair_observable(width, word)
        restricted = pair_observable(width, reduced)

        def walsh_trace(matrix, mask):
            return sum((matrix[x][x] * (-1)**(mask & x).bit_count()
                        for x in range(1 << width)), CZ)

        for mask in range(1 << width):
            if not mask & (1 << dirty):
                self.assertEqual(walsh_trace(full, mask), walsh_trace(restricted, mask))
        root_half = Q2(0, Fraction(1, 2))
        self.assertEqual([full[x][x] for x in (0, 1, 4, 5)],
                         [CI * root_half, -CI * root_half] * 2)
        self.assertEqual(pair_observable(width, rotations[1])[0][0], CI)

        # A returned deepest corner with f=x_address*x_second_address.
        # Its literal exponent is -2f+4f*target modulo eight, with the
        # phase-sensitive address derivative (-1)^x_second_address.
        second_address = 4
        returned = [('T', target)]
        returned += parity_rotation((address,), 'TDG')
        returned += parity_rotation((second_address,), 'TDG')
        returned += parity_rotation((address, second_address), 'T')
        for orientation in (returned, _adjoint(returned)):
            observable = pair_observable(width + 1, orientation)
            for x in range(1 << (width + 1)):
                self.assertEqual(observable[x][x], CO * (-1)**(x >> second_address))

    def test_isotropic_layers_and_augmented_rank(self):
        rng = Random(773)
        for width in range(1, 8):
            for _ in range(50):
                layers = []
                for _ in range(rng.randint(1, 8)):
                    axes = [1 << i for i in range(rng.randint(1, width))]
                    for _ in range(4 * width):
                        pivot = rng.randrange(1, 1 << (2 * width))
                        axes = [a ^ pivot if _pair(a, pivot, width) else a for a in axes]
                    layers.append(axes)
                axes = [a for layer in layers for a in layer]
                t = len(axes)
                v = _rank(axes)
                twice_r = _gram_rank(axes, width)
                largest = sorted(map(len, layers), reverse=True)[:2]
                s = t - sum(largest)
                self.assertLessEqual(twice_r, 2 * (v - largest[0]))
                self.assertLessEqual(twice_r, s + max(0, 2 * v - t))
                boundary = [rng.randrange(1 << (2 * width)) for _ in range(6)]
                self.assertLessEqual(_gram_rank(axes + boundary, width),
                                     twice_r + 2 * len(boundary))

    def test_commuting_layer_encoding_repeated_signed_affine_axes(self):
        rng = Random(931)
        for width in range(1, 7):
            for _ in range(15):
                parities = [(rng.randrange(1 << width), rng.choice((-1, 1)), rng.randrange(2))
                            for _ in range(30)]
                coefs = [0] * (1 << width)
                for mask, sign, offset in parities:
                    coefs[0] += sign * offset
                    bits = [1 << j for j in range(width) if mask & (1 << j)]
                    for degree in range(1, 4):
                        for subset in combinations(bits, degree):
                            coefs[sum(subset)] += sign * (-1)**offset * (-2)**(degree - 1)
                for x in range(1 << width):
                    direct = sum(sign * (((x & mask).bit_count() % 2) ^ offset)
                                 for mask, sign, offset in parities)
                    model = sum(a for mask, a in enumerate(coefs) if x & mask == mask)
                    self.assertEqual(direct % 8, model % 8)

    def test_radial_profile_envelopes_at_all_breakpoints(self):
        for t in range(1, 22):
            for parts in _profiles(t, t):
                upper = min(Fraction(t, 4), Fraction(t, 2) - parts[0])
                if upper < 0:
                    continue
                s = t - sum(parts[:2])
                profile = Fraction(3 * t*t, 8) - sum(Fraction(k*k, 2) for k in parts)
                two = (Fraction(s*t, 2) + Fraction(s*s, 4) if 2*s <= t else
                       Fraction(3*t*t, 8) - Fraction((t-s)**2, 4))
                for r in {Fraction(0), upper, *(Fraction(k) for k in parts if k < upper)}:
                    penalty = sum((k*k - max(0, k-r)**2)/Fraction(2) for k in parts)
                    self.assertLessEqual(2*r*t - 2*r*r - penalty, min(profile, two))


if __name__ == '__main__':
    unittest.main()
