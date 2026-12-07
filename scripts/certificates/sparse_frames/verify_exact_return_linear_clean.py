#!/usr/bin/env python3
"""Finite checks for the exact dyadic rotation and native leakage cubing."""

from functools import lru_cache
from math import cos, isqrt, sin
import numpy as np


I = np.eye(2, dtype=complex)
X = np.array([[0, 1], [1, 0]], dtype=complex)
Y = np.array([[0, -1j], [1j, 0]], dtype=complex)
Z = np.diag([1, -1]).astype(complex)
H = (X + Z) / np.sqrt(2)
S = np.diag([1, 1j])


def kron3(a, b, c):
    return np.kron(a, np.kron(b, c))


def anti_commuting_paulis():
    old = [kron3(X, I, I), kron3(Y, I, I), kron3(Z, X, I),
           kron3(Z, Y, I), kron3(Z, Z, X)]
    frame = kron3(H, I, I)
    return [frame @ p @ frame for p in old]


@lru_cache(None)
def two_squares_through(n):
    return {a*a+b*b: (a, b)
            for a in range(isqrt(n)+1)
            for b in range(isqrt(n-a*a)+1)}


def four_squares(n):
    # Sparse meet-in-the-middle table, enlarged by dyadic upper ranges.
    ceiling = (1 << max(0, n.bit_length())) - 1
    table = two_squares_through(ceiling)
    for left, pair in table.items():
        if n-left in table:
            return (*pair, *table[n-left])
    raise AssertionError(n)


def rotation_tests(rng):
    paulis = anti_commuting_paulis()
    identity = np.eye(8, dtype=complex)
    terms = [identity] + [1j * p for p in paulis]
    assert np.max(np.abs(paulis[0] - kron3(Z, I, I))) < 1e-10
    because = 0
    for m in range(5, 15):
        denominator = 1 << m
        for theta in rng.uniform(-100, 100, size=72):
            want = [cos(theta / 2), -sin(theta / 2), 0, 0, 0, 0]
            a0, a1 = int(denominator*want[0]), int(denominator*want[1])
            rest = denominator**2 - a0*a0 - a1*a1
            coeff = np.array([a0, a1, *four_squares(rest)], dtype=np.int64)
            assert int(coeff @ coeff) == denominator**2
            leftover = 2*denominator - sum(abs(int(a)) for a in coeff)
            assert leftover >= 0 and leftover % 2 == 0
            produced = sum(int(c)*p for c, p in zip(coeff, terms))/denominator
            target = sum(c*p for c, p in zip(want, terms))
            assert np.linalg.norm(produced.conj().T @ produced - identity) < 1e-10
            assert np.linalg.norm(produced-target, 2) <= 3/np.sqrt(denominator)
            a = produced / 2
            assert np.linalg.norm(4*a@a.conj().T@a - 3*a + produced) < 1e-10
            because += 1
    return because


def haar(n, rng):
    gaussian = rng.normal(size=(n, n)) + 1j*rng.normal(size=(n, n))
    q, r = np.linalg.qr(gaussian)
    phases = np.diag(r)
    return q * (phases / np.abs(phases))


def block_diag(a, b):
    n1, n2 = a.shape[0], b.shape[0]
    c = np.zeros((n1+n2, n1+n2), dtype=complex)
    c[:n1,:n1], c[n1:,n1:] = a,b
    return c


def polar(a):
    l, _, r = np.linalg.svd(a)
    return l @ r


def leakage_tests(rng):
    c = np.exp(1j*np.pi/4) * H @ S
    assert np.linalg.norm(c@c-c+I) < 1e-10
    count = 0
    for p in range(1, 6):
        for n2 in range(p, p+3):
            size = p + n2
            for _ in range(16):
                sins = rng.uniform(0.003, 0.5, size=p)
                cosines = np.sqrt(1-sins**2)
                core = np.eye(size, dtype=complex)
                for i, (cs, sn) in enumerate(zip(cosines, sins)):
                    core[i,i] = core[p+i,p+i] = cs
                    core[i,p+i],core[p+i,i] = -sn,sn
                v = (block_diag(haar(p,rng),haar(n2,rng)) @ core
                     @ block_diag(haar(p,rng),haar(n2,rng)))
                native = np.kron(v, I)
                r = block_diag(np.eye(p*2),np.kron(np.eye(n2),c))
                lead = 2*p
                old_polar = polar(native[:lead,:lead])
                leak = max(sins)
                for rep in (1, 2):
                    native = native @ r @ native.conj().T @ r @ native
                    predicted = leak**3
                    assert abs(np.linalg.norm(native[lead:,:lead],2)-predicted) < 1e-10
                    new_polar = polar(native[:lead,:lead])
                    assert np.linalg.norm(old_polar-new_polar,2) <= 2*leak**2+1e-10
                    old_polar = new_polar
                    leak = predicted
                    count += 1
    return count


if __name__ == '__main__':
    rng = np.random.default_rng(390105)
    rotations = rotation_tests(rng)
    recurrences = leakage_tests(rng)
    print(f'{rotations} exact dyadic unitary/LCU/OAA checks')
    print(f'{recurrences} arbitrary endpoint curvature and leakage-cubing checks')
