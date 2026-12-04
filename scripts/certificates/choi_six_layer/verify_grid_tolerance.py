"""Exact transfer from certified continuous scores to the 1,024-angle grid.

The main verification driver independently checks the five support-class
minima in C++ and the three exceptional-class minima by a fourth-root
Gaussian-integer polygon calculation. This step certifies grid rounding.
"""
from fractions import Fraction
from math import isqrt
from verify_local_envelope import circle, Q
# The independent C++ enumerator verifies these primary-pass minima.
by_h = {1:478096, 2:478096, 4:464648, 8:592324, 16:1167392}
by_h[16]=min(by_h[16],640000)
# These integer minima are independently reproduced by the four-phase replay.
exceptional = {1:4078720258,2:3515617905,4:3930227262}
den=Q**1024
for a,b in circle():
    for _ in range(10):
        a,b=a*a-b*b,2*a*b
    assert 10000*(den+a) >= 18*den
print('Every allowed rational rotation has 1+Re(z^1024) >= 18/10000.')
def sqrt_lower(x):
    # Rational floor at a deliberately fine common resolution.
    return Fraction(isqrt(x.numerator*(10**18)//x.denominator),10**9)
def sqrt_upper(x):
    return sqrt_lower(x)+Fraction(1,10**9)

pi_upper=Fraction(355,113)
ordinary_delta=4*pi_upper/1024
special_delta=4*(pi_upper-Fraction(6,100))/1024
grid_certified = Fraction(320003,10000)
for h,v in by_h.items():
    assert sqrt_lower(Fraction(v,10000))-16*sqrt_upper(Fraction(h))*(Fraction(1,64)+ordinary_delta)>sqrt_upper(grid_certified)
for h,v in exceptional.items():
    assert sqrt_lower(Fraction(v,10**8))-16*sqrt_upper(Fraction(h))*special_delta>sqrt_upper(grid_certified)
print('All integer score classes certify the 1024-angle grid with score > 32.0003 after rounding, including the 1/64 operator error.')
