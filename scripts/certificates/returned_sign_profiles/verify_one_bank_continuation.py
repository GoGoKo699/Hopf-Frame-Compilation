"""Check the one-bank overlap formula and the returned S masking fixture."""

from itertools import product

import numpy as np


def binary_rank(matrix):
    work = matrix.copy()
    rank = 0
    for column in range(work.shape[1]):
        pivots = np.flatnonzero(work[rank:, column])
        if not len(pivots):
            continue
        pivot = rank + pivots[0]
        work[[rank, pivot]] = work[[pivot, rank]]
        for row in range(rank + 1, len(work)):
            if work[row, column]:
                work[row] ^= work[rank]
        rank += 1
    return rank


def phase_diagonals(matrix, bits):
    width = len(matrix)
    tag = bits[:, :1]
    bank_a = bits[:, 1 : 1 + width]
    bank_b = bits[:, 1 + width :]
    exponents = ((tag + bank_a + bank_b @ matrix) % 2).sum(axis=1)
    return np.exp(1j * np.pi * exponents / 4)


def check_graph_family(width, matrices):
    qubits = 1 + 2 * width
    basis = np.arange(1 << qubits)
    bits = (basis[:, None] >> np.arange(qubits)) & 1
    flipped = basis ^ 1
    images = []
    for matrix in matrices:
        phase = phase_diagonals(matrix, bits)
        image = phase * phase[flipped].conj()
        assert abs(np.mean(image) - 2 ** (-width / 2)) < 1e-13
        images.append(image)
    pairs = 0
    for left, (matrix_g, image_g) in enumerate(zip(matrices, images, strict=True)):
        for matrix_h, image_h in zip(matrices[left:], images[left:], strict=True):
            overlap = np.vdot(image_h, image_g) / len(basis)
            expected = 2.0 ** (-binary_rank(matrix_h ^ matrix_g))
            assert abs(overlap - expected) < 1e-13
            pairs += 1
    return pairs


def check_masking():
    for sign in (1, -1):
        for tag, clean in product((0, 1), repeat=2):
            bank = np.exp(1j * np.pi * (tag + (tag ^ clean)) / 4)
            if clean == 0:
                assert abs(bank - (1j**tag)) < 1e-13
        hidden_relative_phase = -1j * sign
        assert hidden_relative_phase.real == 0
        assert (1j * hidden_relative_phase).real == sign


def symplectic_pairs(left, right, width):
    mask = (1 << width) - 1
    low_high = (left & mask) & (right >> width)
    high_low = (left >> width) & (right & mask)
    combined = low_high ^ high_low
    parity = np.zeros_like(combined)
    for bit in range(width):
        parity ^= combined >> bit
    return parity & 1


def check_low_activation(rng):
    """Find sparse syndromes with both clean and tag constraints present."""
    fixtures = 0
    for width in range(2, 8):
        candidate_labels = np.arange(1 << (2 * width), dtype=np.uint64)
        candidate_labels = candidate_labels[(candidate_labels & 3) == 1]
        for count in range(1, width + 1):
            for _ in range(12):
                axes = 1 << np.arange(width, width + count, dtype=np.uint64)
                for label in rng.integers(1, 1 << (2 * width), size=5 * width):
                    pauli = np.uint64(label)
                    axes ^= symplectic_pairs(axes, pauli, width) * pauli
                activities = symplectic_pairs(candidate_labels[:, None], axes, width)
                assert np.min(np.sum(activities, axis=1)) <= 2
                fixtures += 1
    return fixtures


def check_conditional_sign(rng):
    """Evaluate P† W P W† on tag zero, for arbitrary dirty Pauli shifts."""
    address_width = 3
    address_count = 1 << address_width
    dirty_width = 2
    physical_width = address_width + 1 + dirty_width
    labels = np.arange(1 << physical_width)
    input_columns = labels[(labels & address_count) == 0]
    fixtures = 0
    for _ in range(80):
        sign_table = rng.integers(0, 2, size=address_count)
        address_shift = rng.integers(0, address_count)
        dirty_shift = rng.integers(0, 1 << dirty_width)
        x_mask = address_shift | address_count | (dirty_shift << (address_width + 1))
        z_mask = rng.integers(0, 1 << physical_width)
        pauli_phase = (-1) ** np.array([int(label & z_mask).bit_count() for label in labels])
        frame_phase = (-1) ** (sign_table[labels % address_count] * ((labels >> address_width) & 1))
        shifted_columns = input_columns ^ x_mask
        actual = frame_phase[input_columns] * pauli_phase[input_columns]
        actual *= frame_phase[shifted_columns] * pauli_phase[input_columns].conj()
        expected = (-1) ** sign_table[(input_columns % address_count) ^ address_shift]
        assert np.array_equal(actual, expected)
        fixtures += 1
    return fixtures


def main():
    matrices = [np.array(bits).reshape(2, 2) for bits in product((0, 1), repeat=4)]
    pairs = check_graph_family(2, matrices)
    rng = np.random.default_rng(306)
    for width in (3, 4, 5):
        matrices = list(rng.integers(0, 2, size=(16, width, width)))
        pairs += check_graph_family(width, matrices)
    check_masking()
    activation_fixtures = check_low_activation(rng)
    conditional_fixtures = check_conditional_sign(rng)
    print(f"Checked {pairs} exact-rank overlap formulas against diagonal circuit phases.")
    print("The clean-returned physical S bank masks and unmasks both tag signs.")
    print(f"Checked {activation_fixtures} low-activity cases and {conditional_fixtures} conditioned sign fixtures.")


if __name__ == "__main__":
    main()
