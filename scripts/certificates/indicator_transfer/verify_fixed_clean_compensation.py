"""Finite numerical check of the fixed-clean selected-echo compensation."""

import numpy as np
from scipy.linalg import block_diag, expm, polar


def norm(a):
    return np.linalg.norm(a, ord=2)


def random_unitary(dimension, rng):
    z = rng.standard_normal((dimension, dimension)) + 1j * rng.standard_normal((dimension, dimension))
    q, r = np.linalg.qr(z)
    values = np.diag(r)
    return q * (values / np.abs(values))


def diagonal(matrix, occupied):
    return block_diag(matrix[:occupied, :occupied], matrix[occupied:, occupied:])


def run(clean, sign, rng):
    payload = 2
    dimension = payload << clean
    initial = np.eye(payload) if sign == 1 else np.array([[0, 1], [1, 0]])
    ideal_source = block_diag(initial, random_unitary(dimension - payload, rng))
    h = rng.standard_normal((dimension, dimension)) + 1j * rng.standard_normal((dimension, dimension))
    h = h + h.conj().T
    source = expm(1j * h / (16 * norm(h))) @ ideal_source
    delta = norm(source[:, :payload] - ideal_source[:, :payload])
    assert delta <= 1 / 16 + 1e-12
    b0 = block_diag(np.diag([1, -1]), np.eye(dimension - payload))
    selected = source.conj().T @ b0 @ source @ b0
    hgate = np.array([[1, 1], [1, -1]]) / np.sqrt(2)
    g = np.exp(1j * np.pi / 4) * hgate @ np.diag([1, 1j])
    assert norm(np.eye(2) - g + g @ g) < 1e-12
    l = np.kron(selected, np.eye(2))
    occupied = 2 * payload
    ideal_selected = block_diag(sign * np.eye(occupied), np.eye(2 * dimension - occupied))
    basis1 = block_diag(np.eye(occupied), np.kron(np.eye(dimension - payload), g))
    basis2 = basis1 @ basis1
    maximum_polar_error = 0.0
    initial_off = norm(l - diagonal(l, occupied))
    assert initial_off <= 2 * delta + 1e-12
    for _ in range(3):
        old_diag = diagonal(l, occupied)
        old_off = norm(l - old_diag)
        l1 = basis1 @ l @ basis1.conj().T
        l2 = basis2 @ l @ basis2.conj().T
        l = l2 @ l1.conj().T @ l
        assert norm(l - old_diag) <= old_off**2 + 1e-12
        u0, _ = polar(l[:occupied, :occupied])
        u1, _ = polar(l[occupied:, occupied:])
        u = block_diag(u0, u1)
        off = norm(l - diagonal(l, occupied))
        assert norm(l - u) <= off + off**2 + 1e-12
        maximum_polar_error = max(maximum_polar_error, norm(u - ideal_selected))
    assert maximum_polar_error < 0.16
    return initial_off, off, maximum_polar_error


def main():
    rng = np.random.default_rng(121803)
    for clean in (1, 2, 3):
        records = [run(clean, sign, rng) for sign in (-1, 1) for _ in range(8)]
        print(f"clean={clean}: {len(records)} cases, maxima "
              f"initial off={max(x[0] for x in records):.8f}, "
              f"after three squares={max(x[1] for x in records):.8e}, "
              f"polar sign distance={max(x[2] for x in records):.8f}")


if __name__ == "__main__":
    main()
