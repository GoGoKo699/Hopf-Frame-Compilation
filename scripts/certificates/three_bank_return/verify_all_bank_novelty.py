#!/usr/bin/env python3
"""Replay the constrained Walsh norm and the joint dirty-activity identity."""
import itertools
import numpy as np


def rank_f2(matrix: np.ndarray) -> int:
    reduced = matrix.copy().astype(np.uint8)
    pivot = 0
    for column in range(reduced.shape[1]):
        candidates = np.flatnonzero(reduced[pivot:, column])
        if not candidates.size:
            continue
        row = pivot + candidates[0]
        reduced[[pivot, row]] = reduced[[row, pivot]]
        for row in np.flatnonzero(reduced[:, column]):
            if row != pivot:
                reduced[row] ^= reduced[pivot]
        pivot += 1
        if pivot == reduced.shape[0]:
            break
    return pivot


def checks_for_walsh(rng: np.random.Generator) -> int:
    tested = 0
    for r in range(1, 9):
        all_coordinates = np.arange(r)
        for h in range(r + 1):
            for sample in range(14):
                # The form [I|B] and its column permutation keep row rank h.
                H = np.column_stack((np.eye(h, dtype=np.uint8),
                                     rng.integers(0, 2, size=(h, r - h), dtype=np.uint8)))
                H = H[:, rng.permutation(r)]
                columns = np.flatnonzero(rng.integers(0, 2, size=r))
                H_active = H[:, columns]
                active = len(columns)
                if active - rank_f2(H_active) > 5 or (sample > 3 and tested > 300):
                    continue
                labels = np.arange(1 << active)
                bits = ((labels[:, None] >> np.arange(active)) & 1).astype(np.uint8)
                local = labels[np.all((bits @ H_active.T) % 2 == 0, axis=1)]
                left = local ^ int(rng.integers(1 << active))
                right = local ^ int(rng.integers(1 << active))
                walsh = np.array([
                    [(-1) ** (int(x & y).bit_count() & 1) for y in right]
                    for x in left
                ]) / np.sqrt(1 << active)
                gram_rank = rank_f2((H_active @ H_active.T) % 2)
                observed = np.linalg.svd(walsh, compute_uv=False)[0]
                assert abs(observed - 2.0 ** (-gram_rank / 2)) < 1.0e-12
                features = np.array([
                    np.outer(H[:, i], H[:, i]).flatten() for i in all_coordinates
                ], dtype=np.uint8)
                g = rank_f2(features)
                assert g >= h
                all_bits = ((np.arange(1 << r)[:, None] >> all_coordinates) & 1)
                assert int(np.sum(np.all((all_bits @ features) % 2 == 0, axis=1))) == 1 << (r - g)
                tested += 1
    return tested


def paulis(width: int) -> list[np.ndarray]:
    one_position = [
        np.eye(2),
        np.array([[0, 1], [1, 0]]),
        np.array([[0, -1j], [1j, 0]]),
        np.diag([1, -1]),
    ]
    words = [np.ones((1, 1))]
    for _ in range(width):
        words = [np.kron(x, y) for x, y in itertools.product(words, one_position)]
    return words


def activity_check(n: int, b: int, k: int, r: int, unitary: np.ndarray,
                   locations: tuple[int, ...]) -> None:
    logical, dirty, dimension = 1 << n, 1 << b, 1 << (n + b + k)
    sector_count = 1 << r
    VJ = unitary[:, : logical * dirty]
    labels = np.arange(dimension)
    sectors = sum(((labels >> loc) & 1) << i for i, loc in enumerate(locations))
    delta = (sectors[:, None] ^ sectors).flatten()
    measured = np.zeros(sector_count)
    for probe in paulis(b):
        matrix = VJ @ np.kron(np.eye(logical), probe) @ VJ.conj().T
        measured += np.bincount(delta, (np.abs(matrix)**2).flatten(),
                                minlength=sector_count) / (logical * dirty * dirty**2)
    effects = []
    for x in range(sector_count):
        select = VJ[sectors == x]
        projector = (select.conj().T @ select).reshape(logical, dirty, logical, dirty)
        effects.append(np.einsum("abcb->ac", projector) / dirty)
    assert np.linalg.norm(sum(effects) - np.eye(logical)) < 1.0e-11
    assert abs(np.sum(measured) - 1) < 1.0e-11
    assert np.max(measured) <= min(1, 2.0 ** (n + k - r)) + 1.0e-11
    assert np.max(measured) <= measured[0] + 1.0e-11
    assert abs(measured[0] - sum(np.linalg.norm(x)**2 for x in effects) / logical) < 1.0e-11


def main() -> None:
    rng = np.random.default_rng(734827)
    walsh_checks = checks_for_walsh(rng)
    probes = 0
    for n, b, k in [(0, 3, 0), (1, 3, 0), (0, 2, 1), (2, 2, 1), (1, 2, 2)]:
        q = n + b + k
        for trial in range(8):
            array = rng.standard_normal((1 << q, 1 << q)) + 1j * rng.standard_normal((1 << q, 1 << q))
            unitary = np.linalg.qr(array)[0] if trial else np.eye(1 << q)
            for r in (1, q):
                locations = tuple(map(int, rng.choice(q, size=r, replace=False)))
                activity_check(n, b, k, r, unitary, locations)
                probes += 1
    print(f"PASS {walsh_checks} constrained Walsh/Gram systems, {probes} joint activity checks")


if __name__ == "__main__":
    main()
