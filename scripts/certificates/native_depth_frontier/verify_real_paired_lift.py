"""Finite mathematical checks for robust real-frame paired-lift rejection."""

from fractions import Fraction
from itertools import product
from math import comb, sqrt

import numpy as np


def verify_exact_tail():
    case_count = 0
    for replicas in (1, 2, 4):
        for active in range((replicas + 1) // 2, replicas + 1):
            terms = 64 * active
            tail = [(j, comb(terms, (terms + j) // 2)) for j in range(-terms, terms + 1, 2)
                    if j * j >= 8 * terms]
            alpha = Fraction(sum(count for _, count in tail), 2 ** terms)
            beta = Fraction(sum(j * j * count for j, count in tail), terms * 2 ** terms)
            c_squared = Fraction(2 * replicas, 60 ** 2)
            claimed_squared_difference = 2 * Fraction(29, 10) * alpha
            middle = beta + c_squared - claimed_squared_difference
            assert beta > c_squared and middle > 0
            assert middle * middle > 4 * beta * c_squared
            assert Fraction(1, 5) * alpha > Fraction(1, 10000)
            case_count += 1
            diagnostic = (sqrt(beta) - sqrt(c_squared)) ** 2 / (2 * alpha)
            print(f"Replicas {replicas}, active {active}: ratio > 2.9, numerical value {diagnostic:.8f}")
    return case_count


def matrix_of_frame(size, rotations):
    bits = size.bit_length() - 1
    current = np.eye(size)
    for level in range(bits):
        for prefix in range(2 ** level):
            first = prefix << (bits - level)
            fresh = first + (1 << (bits - level - 1))
            cos, sin = rotations.get((level, prefix), (1, 0))
            row_a = current[first].copy()
            row_b = current[fresh].copy()
            current[first] = cos * row_a - sin * row_b
            current[fresh] = sin * row_a + cos * row_b
    return current


def prescribe_rank_one(bits, early, cut, row, selected, row_values, terminal_values, rotations):
    # Build the incoming row along its own root-to-leaf path inside a prefix subtree.
    old_norm = 0.0
    for level in range(early, cut):
        prefix = row >> (bits - level)
        fresh = (prefix << (bits - level)) + (1 << (bits - level - 1))
        target = row_values.get(fresh, 0.0)
        new_norm = sqrt(old_norm * old_norm + target * target)
        if new_norm == 0:
            continue
        old_weight, new_weight = old_norm / new_norm, target / new_norm
        row_bit = (row >> (bits - level - 1)) & 1
        rotations[(level, prefix)] = (new_weight, old_weight) if row_bit else (old_weight, -new_weight)
        old_norm = new_norm
    assert np.isclose(old_norm, 1)

    # Then distribute that single incoming token through the chosen output subtree.
    start_prefix = row >> (bits - cut)
    def descend(level, prefix):
        interval = 1 << (bits - level)
        first = prefix * interval
        half = interval // 2
        if half == 1:
            left, right = terminal_values[first], terminal_values[first + 1]
        else:
            left = np.linalg.norm(terminal_values[first:first + half])
            right = np.linalg.norm(terminal_values[first + half:first + interval])
        scale = sqrt(left * left + right * right)
        if scale == 0:
            return
        rotations[(level, prefix)] = (left / scale, right / scale)
        if half > 1:
            descend(level + 1, 2 * prefix)
            descend(level + 1, 2 * prefix + 1)
    descend(cut, start_prefix)
    assert set(row_values) == set(selected)


def verify_rank_one(rng):
    fixtures = 0
    for bits, early, cut in ((5, 1, 3), (6, 2, 4), (7, 2, 5)):
        dimension = 2 ** bits
        for _ in range(20):
            rotations = {}
            details = []
            for prefix in range(2 ** early):
                row = (prefix << (bits - early)) + int(rng.integers(0, 2 ** (bits - early)))
                old_tokens = [(row >> (bits - j) << (bits - j)) + (1 << (bits - j - 1)) for j in range(early, cut)]
                selected = list(rng.choice(old_tokens, size=int(rng.integers(1, len(old_tokens) + 1)), replace=False))
                source = rng.standard_normal(len(selected))
                source /= np.linalg.norm(source)
                row_values = dict(zip(selected, source))
                start = (row >> (bits - cut)) << (bits - cut)
                output_rows = np.arange(start, start + 2 ** (bits - cut))
                terminal = np.zeros(dimension)
                terminal[output_rows] = rng.standard_normal(len(output_rows))
                terminal /= np.linalg.norm(terminal)
                prescribe_rank_one(bits, early, cut, row, selected, row_values, terminal, rotations)
                ambient_old = [index for index in range(dimension) if index % (1 << (bits - cut)) == 0]
                details.append((output_rows, ambient_old, terminal, row_values))
            matrix = matrix_of_frame(dimension, rotations)
            for output_rows, ambient_old, terminal, row_values in details:
                expected = np.outer(terminal[output_rows], [row_values.get(x, 0) for x in ambient_old])
                assert np.allclose(matrix[np.ix_(output_rows, ambient_old)], expected)
            fixtures += 1
    return fixtures


def phase_characters(width, y):
    return np.array([(-1) ** ((x & y).bit_count()) for x in range(width)])


def verify_coherent_rectangle(rng):
    largest_discrepancy = 0.0
    fixtures = 0
    for replicas, rows, columns, imaginary_row in product((1, 2, 4), (2, 4), (4, 8), (False, True)):
        for _ in range(4):
            phase_row = []
            phase_column = []
            selected = []
            branch_phases = rng.choice([1, 1j, -1, -1j], size=replicas)
            for _branch in range(replicas):
                row_parity = np.arange(rows) % 2 if imaginary_row else np.zeros(rows, dtype=int)
                phase_row.append((1j) ** row_parity * rng.choice([-1, 1], size=rows))
                col_parity = np.arange(columns) % 2
                phase_column.append((1j) ** col_parity * rng.choice([-1, 1], size=columns))
                selected.append(np.arange(0, columns, 2))
            row_rays = []
            column_vectors = []
            blocks = []
            for r in range(replicas):
                row_ray = phase_row[r] / sqrt(rows)
                chosen_phase = branch_phases[r] if imaginary_row else 1
                if imaginary_row:
                    real_vector = sqrt(2) * np.real(chosen_phase * row_ray)
                    assert np.isclose(np.linalg.norm(real_vector), 1)
                else:
                    real_vector = row_ray.real
                input_vector = np.zeros(columns)
                input_vector[selected[r]] = (rng.choice([-1, 1], size=len(selected[r]))
                                              * phase_column[r][selected[r]].real / sqrt(len(selected[r])))
                row_rays.append(row_ray)
                column_vectors.append(input_vector)
                blocks.append(np.outer(real_vector, input_vector))
            # The selected event fixes the prefix Fourier character and one row Fourier
            # ray. Each accepted vector has row support in exactly these replicas' rays.
            flattened = np.array(blocks).reshape(-1)
            basis_rows = []
            expected = []
            for chi in range(columns):
                parts = []
                amplitude_terms = []
                for r in range(replicas):
                    input_ray = phase_column[r] * phase_characters(columns, chi) / sqrt(columns)
                    parts.append(branch_phases[r] * np.outer(row_rays[r], input_ray).reshape(-1) / sqrt(replicas))
                    amplitude_terms.append(np.vdot(row_rays[r], blocks[r] @ input_ray.conj())
                                           * branch_phases[r].conjugate() / sqrt(replicas))
                basis_rows.append(np.concatenate(parts))
                expected.append(sum(amplitude_terms))
            basis_rows = np.array(basis_rows)
            assert np.allclose(basis_rows @ basis_rows.conj().T, np.eye(columns))
            direct = basis_rows.conj() @ flattened
            largest_discrepancy = max(largest_discrepancy, float(np.linalg.norm(direct - expected)))
            assert np.allclose(direct, expected)
            perturb = []
            for r in range(replicas):
                error = rng.standard_normal((rows, columns)) + 1j * rng.standard_normal((rows, columns))
                error /= 60 * np.linalg.norm(error, ord=2)
                perturb.append(error)
            accepted_error = basis_rows.conj() @ np.array(perturb).reshape(-1)
            assert np.linalg.norm(accepted_error) <= sqrt(replicas) / 60 + 1e-12
            fixtures += 1
    return fixtures, largest_discrepancy


if __name__ == "__main__":
    rng = np.random.default_rng(304)
    print("Exact tail certificates:", verify_exact_tail())
    print("Forest rank-one synthesis fixtures:", verify_rank_one(rng))
    print("Coherent rectangle fixtures and largest moment discrepancy:", verify_coherent_rectangle(rng))
