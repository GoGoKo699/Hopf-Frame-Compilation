#!/usr/bin/env python3
"""Exact bit identities and literal matrix replay for native control."""

from itertools import product
import numpy as np

H = np.array([[1, 1], [1, -1]], dtype=complex) / np.sqrt(2)
S = np.diag([1, 1j])
I = np.eye(2, dtype=complex)


def local_phase(k, input_bits, borrowed):
    p = int(all(input_bits))
    if k % 8 == 0:
        return 0
    if k % 4 == 0:
        return k * p
    a, *rest = borrowed
    return k * ((a ^ p) - a) + local_phase(2 * k, input_bits + (a,), rest)


def shifted_t_bank(c, x, p, q, r, signs):
    phase = 0
    for xx, pp, qq, rr, s in zip(x, p, q, r, signs):
        phase += local_phase(s, (pp ^ c, xx), (qq, rr))
        phase -= local_phase(s, (pp, xx), (qq, rr))
        phase += local_phase(2 * s, (qq ^ c, xx, pp), (rr,))
        phase -= local_phase(2 * s, (qq, xx, pp), (rr,))
        phase += local_phase(4 * s, (rr ^ c, xx, pp, qq), ())
        phase -= local_phase(4 * s, (rr, xx, pp, qq), ())
    return phase % 8


def controlled(total, zero=False):
    d = len(total)
    answer = np.zeros((2 * d, 2 * d), complex)
    answer[:d, :d] = total if zero else np.eye(d)
    answer[d:, d:] = np.eye(d) if zero else total
    return answer


def embedded(local, site, width):
    op = np.ones((1, 1), dtype=complex)
    for i in range(width):
        op = np.kron(local if i == site else I, op)
    return op


def verify_words():
    omega = np.exp(1j * np.pi / 4)
    t = np.diag([1, omega])
    rng = np.random.default_rng(20261205)
    checked = 0
    for width in range(1, 5):
        d = 1 << width
        for _ in range(40):
            literal = np.eye(d, dtype=complex)
            only_clifford = literal.copy()
            pre = np.eye(2 * d, dtype=complex)
            for _ in range(30):
                site = int(rng.integers(width))
                choice = int(rng.integers(6))
                if choice in (0, 1):
                    gate = embedded(t if choice == 0 else t.conj().T, site, width)
                    pre = controlled(gate) @ pre
                else:
                    if choice == 2:
                        gate = embedded(H, site, width)
                    elif choice == 3:
                        gate = embedded(S, site, width)
                    elif choice == 4 and width >= 2:
                        other = (site + 1) % width
                        destinations = [x ^ ((1 << other) if x >> site & 1 else 0) for x in range(d)]
                        gate = np.eye(d, dtype=complex)[:, destinations]
                    else:
                        gate = omega ** int(rng.integers(8)) * np.eye(d, dtype=complex)
                    pre = np.kron(I, gate) @ pre
                    only_clifford = gate @ only_clifford
                literal = gate @ literal
            final = controlled(only_clifford.conj().T, zero=True) @ pre
            assert np.max(np.abs(final - controlled(literal))) < 1e-10
            checked += 1
    return checked


def main():
    phase_rows = 0
    for width in range(1, 5):
        signs = tuple((-1 if i % 2 else 1) for i in range(width))
        for c in (0, 1):
            for words in product((0, 1), repeat=4 * width):
                x, p, q, r = (words[i*width:(i+1)*width] for i in range(4))
                expected = c * sum(s * xx for xx, s in zip(x, signs)) % 8
                assert shifted_t_bank(c, x, p, q, r, signs) == expected
                phase_rows += 1
    print(f"{phase_rows} exact shared-control phase rows checked.")
    print(f"{verify_words()} random literal whole-word controlled correction identities checked.")


if __name__ == "__main__":
    main()
