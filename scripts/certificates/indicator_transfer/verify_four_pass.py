"""Certify the four-pass and six-pass Gram identities by exact interpolation.

On a principal plane P is constant and Q has degree two in c,t. Each
word contains at most three Q-dependent factors. The Gram matrices
have degree at most 12, so det(yI-G) has degree at most 48 in c,t and
four in y. The claimed polynomials and the scalar comparison fit the
same bounds. Substituting c=(1-z^2)/(1+z^2), t=2z/(1+z^2) and clearing
(1+z^2)^48 leaves degree at most 96 in z. Hence 97 distinct z values and
five y values suffice for all identities on the entire principal arc.
"""
from fractions import Fraction
from itertools import permutations
from math import prod

ROWS = range(4)
I = [[int(i == j) for j in ROWS] for i in ROWS]


def multiply(left, right):
    return [[sum(a*b for a, b in zip(row, col)) for col in zip(*right)] for row in left]


def gram(word):
    delta = [[word[i][j] + I[i][j] for j in ROWS] for i in ROWS]
    return multiply(zip(*delta), delta)


def characteristic(matrix, y):
    value = 0
    for p in permutations(ROWS):
        inversions = sum(p[i] > p[j] for i in ROWS for j in range(i+1, 4))
        value += (-1)**inversions * prod(y*I[i][p[i]] - matrix[i][p[i]] for i in ROWS)
    return value


def verify(z):
    c, t = (1-z*z)/(1+z*z), 2*z/(1+z*z)
    x = c*c
    assert x + t*t == 1
    # Helper first, P = diag(1,0), Q the projector onto (c,t).
    q = [[x, c*t], [c*t, t*t]]
    reflection = [[2*q[i][j] - int(i == j) for j in range(2)] for i in range(2)]
    r = [[(-1)**i * I[i][j] for j in ROWS] for i in ROWS]
    s = [[reflection[i % 2][j % 2] * (i//2 == j//2) for j in ROWS] for i in ROWS]
    first = [I[0], I[3], I[2], I[1]]
    second = I[:2] + s[2:]
    xh = I[2:] + I[:2]
    zh = [[(-1)**(i//2) * I[i][j] for j in ROWS] for i in ROWS]
    third = multiply(multiply(zh, first), zh)
    fourth = multiply(multiply(xh, second), xh)
    assert third == multiply(r, first)
    assert fourth == multiply(s, second)

    pair = multiply(second, first)
    four = gram(multiply(multiply(fourth, third), pair))
    six = gram(multiply(multiply(s, r), multiply(pair, pair)))
    expected = [[1, c*t, -t*t, 0], [c*t, 2*t*t, c*t, 0],
                [-t*t, c*t, 1, 0], [0, 0, 0, 0]]
    assert four == [[4*x*entry for entry in row] for row in expected]

    def g(y):
        return y*y - x*(24-36*x+16*x*x)*y + 64*x*x*(1-x)**2

    top = 4*x*(2-x)
    for y in range(5):
        assert characteristic(four, y) == y*y*(y-top)**2
        assert characteristic(six, y) == g(y)**2
    assert g(top) == 64*x*x*(x-1)**3


def verify_all():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    for index in range(97):
        verify(Fraction(index, 96))


if __name__ == "__main__":
    verify_all()
    print("Four-pass signs, Gram matrix, both characteristic polynomials and comparison verified.")
