"""Verify physical one-bank matching and the signed update on a leaky code."""

from itertools import product

import numpy as np


def rank_binary(matrix):
    rows = np.array(matrix, dtype=np.uint8, copy=True)
    rank = 0
    for column in range(rows.shape[1]):
        candidates = np.flatnonzero(rows[rank:, column])
        if not candidates.size:
            continue
        pivot = rank + candidates[0]
        rows[[rank, pivot]] = rows[[pivot, rank]]
        for other in range(rank + 1, len(rows)):
            if rows[other, column]:
                rows[other] ^= rows[rank]
        rank += 1
    return rank


def axis_overlap_fixture(half_width):
    dim = 1 << (2 * half_width + 1)
    basis = np.arange(dim)
    tag = basis & 1
    powers = 1 << np.arange(half_width)
    left_bits = (basis[:, None] >> (np.arange(half_width) + 1)) & 1
    right_bits = (basis[:, None] >> (np.arange(half_width) + 1 + half_width)) & 1
    assert np.array_equal(left_bits @ powers, (basis >> 1) % (1 << half_width))
    matrices = np.array(list(product((0, 1), repeat=half_width**2))).reshape(
        -1, half_width, half_width
    )
    transfers = []
    banks = []
    for graph in matrices:
        axes = (tag[:, None] + left_bits + right_bits @ graph.T) % 2
        bank = np.exp(1j * np.pi / 4 * axes.sum(axis=1))
        q_values = bank * bank[basis ^ 1].conj()
        assert np.isclose(q_values.mean(), 2 ** (-half_width / 2))
        transfers.append(q_values)
        banks.append(bank)
    checked = 0
    for i, left in enumerate(matrices):
        for j, right in enumerate(matrices):
            overlap = np.vdot(transfers[i], transfers[j]) / dim
            target = 2.0 ** (-rank_binary(left ^ right))
            assert np.isclose(overlap, target)
            image_bits = right_bits @ (left ^ right).T % 2
            expected_amplitude = np.mean(2.0 ** (-image_bits.sum(axis=1) / 2))
            relative_phases = banks[j].conj() * banks[i]
            for value in (0, 1):
                amplitude = np.mean(relative_phases[tag == value])
                assert np.isclose(amplitude, expected_amplitude)
            if i != j:
                assert expected_amplitude**2 < 0.73
            checked += 1
    return checked


def random_unitary(dim, rng):
    samples = rng.normal(size=(dim, dim)) + 1j * rng.normal(size=(dim, dim))
    frame, _ = np.linalg.qr(samples)
    return frame


def signed_density(occupied, addresses, dirty_dim):
    # Order the data as address, tag, spectator, dirty. Use the normalized
    # partial trace over dirty to project the Choi probe onto dirty Bell.
    dim = addresses * 4
    traced = np.trace(occupied.reshape(dim, dirty_dim, dim, dirty_dim), axis1=1, axis2=3)
    traced /= dirty_dim
    density = np.empty(addresses)
    flip = np.arange(4) ^ 2
    for x in range(addresses):
        block = traced[4*x:4*x+4, 4*x:4*x+4]
        density[x] = np.vdot(block, block[np.ix_(flip, flip)]).real / dim
    return density


def correction_fixture():
    rng = np.random.default_rng(20261207)
    addresses = 8
    dirty_dim = 2
    dim = addresses * 4 * dirty_dim
    walsh = np.array([
        [(-1) ** ((u & x).bit_count()) for x in range(addresses)]
        for u in range(addresses)
    ])
    label = np.arange(dim)
    address = label // (4 * dirty_dim)
    tag = (label // (2 * dirty_dim)) & 1
    f = rng.integers(0, 2, size=addresses)
    ideal = np.diag((-1.0) ** (tag * f[address]))
    base = random_unitary(dim, rng)
    off_code = random_unitary(dim, rng)
    theta = 0.005
    c = np.cos(theta)
    s = np.sin(theta)
    anchor = np.block([[c * ideal, -s * off_code], [s * ideal, c * off_code]])
    assert np.allclose(anchor.conj().T @ anchor, np.eye(2 * dim))
    rho = signed_density(anchor[:dim, :dim], addresses, dirty_dim)
    ideal_lift = np.vstack([ideal, np.zeros_like(ideal)])
    anchor_error = np.linalg.norm(anchor[:, :dim] - ideal_lift, ord=2)
    assert 0 < anchor_error <= 1 / 64
    arbitrary = random_unitary(dim, rng)
    mixed_occupied = (0.997 * ideal + 0.003 * arbitrary) / 1.002
    noisy_profile = walsh @ signed_density(mixed_occupied, addresses, dirty_dim)
    approximation = rng.normal(scale=0.003, size=addresses)
    checked = 0
    occupied_embedding = np.vstack([np.eye(dim), np.zeros((dim, dim))])
    for _ in range(16):
        g, h = rng.integers(0, 2, size=(2, addresses))
        dg = np.diag((-1.0) ** (tag * g[address]))
        dh = np.diag((-1.0) ** (tag * h[address]))
        free = random_unitary(dim, rng)
        empty = np.zeros_like(free)
        input_change = np.block([[dg, empty], [empty, base]])
        output_change = np.block([[dh, empty], [empty, free]])
        updated = output_change @ anchor @ input_change
        target = occupied_embedding @ (dh @ ideal @ dg)
        assert np.isclose(np.linalg.norm(updated[:, :dim] - target, ord=2), anchor_error)
        density = signed_density(updated[:dim, :dim], addresses, dirty_dim)
        correction = (-1.0) ** (g + h)
        assert np.allclose(density, correction * rho)
        transform = (walsh * correction) @ walsh.T / addresses
        next_profile = walsh @ signed_density(dh @ mixed_occupied @ dg, addresses, dirty_dim)
        assert np.allclose(next_profile, transform @ noisy_profile)
        reconstructed = transform @ (noisy_profile + approximation)
        assert np.isclose(np.linalg.norm(reconstructed - next_profile), np.linalg.norm(approximation))
        checked += 1
    return checked


if __name__ == '__main__':
    print('Matching and dirty Bell trace checked on', axis_overlap_fixture(2), 'physical bank pairs')
    print('Equal edge errors, signed update and isometric error propagation checked on',
          correction_fixture(), 'occupied-profile cases')
