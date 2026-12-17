"""Exact trial probabilities and coherent relative-label extraction at Q=8."""

from fractions import Fraction
from itertools import product

import numpy as np


Q = 8
ODD = range(1, Q, 2)
PROBES = ((1, 0), (1, 1), (2, 0), (2, 1), (4, 0))
SIGNS = np.array(list(product((1, -1), repeat=len(PROBES))))
ROOT = np.exp(2j * np.pi / Q)


def mul(a, b):
    """Multiply pairs representing x + y sqrt(2)."""
    return a[0] * b[0] + 2 * a[1] * b[1], a[1] * b[0] + a[0] * b[1]


def trials():
    phase = np.array([[(-1j)**r * ROOT**(j*d) for j, r in PROBES] for d in range(Q)])
    amplitudes = ((1 + SIGNS[None, :, :] * phase[:, None, :]) / 2).prod(axis=2)
    distances = ((SIGNS[:, None, :] - phase.real[None, :, :])**2).sum(axis=2)
    # Power 4 fixes parity and power 2 fixes the second bit. The two
    # antipodal labels left are separated by the power-1 dot product.
    # Use integer scores for the tie rule and cross-check nearest means.
    guess = []
    for signs in SIGNS:
        parity = int(signs[4] < 0)
        low = parity + 2 * int(signs[2 + parity] < 0)
        axis = ((1, 0), (1, 1), (0, 1), (-1, 1))[low]
        guess.append(low + 4 * int(signs[:2] @ axis < 0))
    np.testing.assert_array_equal(guess, distances.round(12).argmin(axis=1))

    # Independently accumulate the exact probabilities with denominator 4^m.
    twice_cos = [(2, 0), (0, 1), (0, 0), (0, -1), (-2, 0), (0, -1), (0, 0), (0, 1)]
    law = np.zeros((Q, Q, 2), dtype=np.int64)
    for d in range(Q):
        for signs, out in zip(SIGNS, guess):
            weight = (1, 0)
            for sign, (j, r) in zip(signs, PROBES):
                x, y = twice_cos[(j*d - 2*r) % Q]
                weight = mul(weight, (2 + sign*x, sign*y))
            law[d, out] += weight
    denominator = 4**len(PROBES)
    for row in law:
        assert tuple(row.sum(axis=0)) == (denominator, 0)
    total = np.zeros(2, dtype=np.int64)
    for d, e, e_hat in product(range(Q), ODD, ODD):
        d_hat = d * pow(e, -1, Q) * e_hat % Q
        total += mul(law[d, d_hat], law[e, e_hat])
    # Jointly wrong estimates can preserve the ratio. Requiring both
    # estimates to be individually correct gives an irrational weight.
    both = sum((mul(law[d, d], law[e, e]) for d, e in product(range(Q), ODD)),
               start=np.zeros(2, dtype=np.int64))
    scale = Q * len(ODD) * denominator**2
    assert tuple(both) == (7 * scale // 16, scale // 4)
    assert tuple(law[1, 5]) == (3 * denominator // 8, -denominator // 4)
    assert total[1] == 0
    probability = Fraction(int(total[0]), scale)
    alpha = Fraction((4 * Q) // (4 * probability), 4 * Q)
    beta = Q * (Fraction(1, 4) - alpha * probability)
    assert (probability, alpha, beta) == (Fraction(7, 8), Fraction(9, 32), Fraction(1, 32))
    assert alpha * probability + beta / Q == Fraction(1, 4)
    return amplitudes, guess, float(alpha), float(beta)


def verification_phases():
    """Replay the zero-register sign and actual reverse for each residual."""
    h = np.array([[1.]])
    while len(h) < Q:
        h = np.kron(h, [[1, 1], [1, -1]]) / np.sqrt(2)
    signs = []
    for residue in range(Q):
        test = h @ np.diag(ROOT**(residue * np.arange(Q))) @ h
        after = test[:, 0].copy()
        after[0] *= -1
        returned = test.conj().T @ after
        np.testing.assert_allclose(returned, (-1 if residue == 0 else 1) * np.eye(Q)[0],
                                   atol=1e-13, rtol=0)
        signs.append(returned[0])
    return np.array(signs)


def check_sector(a, b, amplitudes, guess, alpha, beta, phases):
    # The two probe records are kept coherent. An invalid label uses sentinel Q.
    ratio = np.array([[int(d) * pow(int(e), -1, Q) % Q if e % 2 else Q
                       for e in guess] for d in guess])
    records, candidates = [], []
    for s, t in product(range(Q), ODD):
        d, e = t*(a + s*b) % Q, t*b % Q
        records.append(np.outer(amplitudes[d], amplitudes[e]))
        candidates.append(np.where(ratio == Q, Q, (ratio - s) % Q))

    # Within each selector branch, factor out the normalized spectator state.
    # All subsequent signs and target permutations preserve this subspace.
    v = np.r_[np.sqrt(alpha / (Q * len(ODD))) * np.ravel(records),
              np.full(Q, np.sqrt(beta / Q)), np.sqrt(1 - alpha - beta)]
    labels = np.r_[np.ravel(candidates), np.arange(Q), Q]
    marked = np.where(labels == Q, 1, phases[(a - b*labels) % Q])
    u = a * pow(b, -1, Q) % Q
    assert abs(np.vdot(v, v) - 1) < 1e-13
    assert abs(np.sum(abs(v[labels == u])**2) - 0.25) < 1e-13

    # W (2|0><0| - I) W† acts as this reflection on the complete record.
    def reflect(state):
        overlap = np.einsum("i,ij->j", v.conj(), state)
        return 2 * v[:, None] * overlap - state

    amplified = reflect((marked * v)[:, None])[:, 0]
    assert np.linalg.norm(amplified - 2 * v * (labels == u)) < 1e-12
    # Simulate copy from old target zero, then reverse the Grover step.
    copied = np.zeros((len(v), Q), dtype=complex)
    copied[np.arange(len(v)), labels % Q] = amplified
    returned = marked.conj()[:, None] * reflect(copied)
    # Other old targets just translate columns by XOR. Returning to v checks
    # that the actual final W† leaves every record clean with literal phase.
    for old in range(Q):
        translated = returned[:, np.arange(Q) ^ old]
        translated[:, old ^ u] -= v
        assert np.sum(abs(translated)**2) < 1e-24


if __name__ == "__main__":
    trial = trials()
    signs = verification_phases()
    for pair in product(range(Q), ODD):
        check_sector(*pair, *trial, signs)
    print("Relative clock extraction: P=7/8, weights 9/32 and 1/32, 256 XOR columns passed.")
