# Signed vacuum amplitudes of a bounded-round Gaussian family

Fix an upper bound on the number of parameter-dependent Gaussian rounds and their coefficient
degrees. For each binary parameter x of length a, let U_x be a native Clifford with a common
description in those Gaussian rounds separated by arbitrary fixed Cliffords. Each real Gaussian
round is a diagonal sign quadratic in the work bits, with polynomial coefficients of bounded degree
in x. For complex circuits allow a bounded-round realification with literal scalar phase.
Programmable commuting Pauli S pulses with affine activation satisfy this convention, including
their eighth-root phase.

For any 0 < eta < 1, the list <0|U_x|0> has an entrywise-eta record of size polynomial in a + 1 +
log(1/eta), independent of work width. The decoder is analytical and does not supply a native
circuit. The record recovers the literal signed phase of substantial transitions.

## Compiling parameterized Pauli data

Write a real Pauli as (-1)^k X(v)Z(w). Conjugation by a fixed real Clifford is linear in (v,w) and
updates k by addition of a binary quadratic in (v,w). This follows by conjugating the ordered basis
generators and collecting cross signs. Conjugation by a Gaussian sign D_q sends (v,w) to (v,w+B_q
v), with sign change q(v)+q(0), where B_q is its binary polar. Thus through a fixed number of
rounds, every Pauli-label output bit and the sign are polynomials of bounded degree jointly in
parameters and in formal input labels. The number of physical bits and Clifford gates in the fixed
walls do not enter that degree.

Use V(x) for the square-free monomials through a fixed degree covering the entries of the Z_in to
X_out symplectic block B_x. For a significant amplitude (magnitude at least eta), the output
stabilizer state has affine computational support containing zero, with direction im B_x and
dimension rank B_x at most 2 log_2(1/eta). Let H be the span of V(x) for such x. Choose a basis of H
from significant x. Sum the images of the B_x at the basis points to obtain a fixed subspace F of
dimension r <= 2 dim(H) log_2(1/eta). For every x with V(x) in H, im B_x lies in F by linearity in
features. Store H by a basis. The decoder outputs zero outside H, with error below eta.

A fixed reversible linear basis change on the work places F on the first r computational wires and
fixes zero exactly. For x in H's preimage, every remaining output bit is deterministic. The
pulled-back spectator Z labels have no X on the initialized input, and their signs are
bounded-degree polynomials in x. The predicate that all spectators are zero is stored as the span of
these sign polynomials' coefficient rows. If it fails, the desired amplitude is zero. If it passes,
the remaining active state is a stabilizer ray on r wires.

Let w be a formal label for a real canonical Pauli on the active wires. Its computed Pauli
expectation is zero if any pulled-back X bit is nonzero, and otherwise is the pulled-back sign. The
condition is described by a basis of coefficient rows of the bounded-degree polynomials in (x,w),
and the sign by its polynomial. This is polynomially many bits because r is polynomial in
a+log(1/eta). Enumeration of expectations recovers the active density matrix, hence support and
relative phases. A decoder outputs zero when the support omits zero or its magnitude is below eta.
There is no unknown wide stabilizer datum left except the scalar.

## Recovering the literal phase

At a surviving x, choose the active ray with positive vacuum amplitude. In standard stabilizer form
this is obtained by literal Hadamards on the first r_x wires, an invertible linear work map L_x
sending their span to the linear support, and a diagonal stabilizer chirp with zero constant. Let c
supply the small chirp, Hadamard flags, and both matrices L_x and L_x inverse as independent formal
bits. The inverse preparation has a constant-round Gaussian description in c, with fresh analytical
zero work for the following steps.

- A work-linear map L on an active register a is realized on b=0 by the shears b <- b+La and a <-
a+L^{-1}b followed by the fixed swap. Each shear is a diagonal sign-quadratic round with affine
parameter coefficients after fixed Hadamards on the target. The circuit makes sense as a Clifford
even on invalid parameter strings where the matrices are unrelated.
- A programmable H on one wire is, up to its explicit eighth-root factor, the product of pi/2
rotations about Z, X, Z. The three masks use the same flag, so all programmable H gates on the small
register fit a fixed number of diagonal S rounds in fixed Clifford frames. Under realification an S
pulse is a controlled real J=XZ on the common real/imaginary bit. A full masked S round therefore is
a fixed number of Gaussian rounds. For a diagonal S round the rebit rotation exponent is the sum
modulo four of the activated data bits. Its low digit is the XOR, and its high digit is the pairwise
carry together with the signed coefficients. The controlled J and the sign from this second digit
are therefore implemented by a fixed number of binary quadratic phase rounds. Any additional
eighth-root factors are tracked separately as the bounded-degree bits of their mod-eight sum.
- A stabilizer chirp is S on individual wires and CZ on pairs with programmable coefficients, so has
the same constant-round description. No extra initialized work is claimed in the original problem.

For a real family let W_(x,c) be the original word followed by the correction. It sends the all-zero
column to its signed copy on the surviving tuples. To read that sign, expand work Cliffords into
real H and monomial gates, putting variable work shifts into sign phases by fixed H. With h Hadamard
path bits, the vacuum-to-uniform amplitude is 2^(-(h+M)/2) times a signed binary quadratic sum with
constant term c_0 and work coefficient matrix Q. On a valid tuple, its magnitude is exactly
2^(-M/2); hence K=Q+Q^T is nonsingular and h is even. If there are no valid tuples the claim is
trivial.

There is a bounded-degree extension of K inverse from the valid tuples to all parameters. Insert a
formal Z marker after each H and move every marker through the actual suffix of W. Nonsingular
quadratic Fourier translation identifies the mixed marker coefficients with K inverse. For
chronological i<j, the pushed product has P_j to the left of P_i. In the ordered X(v)Z(w) convention
its mixed coefficient is the Z label of the later propagated marker dotted with the X label of the
earlier marker, z_j·x_i. The final uniform bra and returned vacuum give no scalar for the remaining
single product of X and Z labels. Individual marker signs do not enter the mixed coefficient. For
HH=I the first marker propagates to X and the second to Z, giving the mixed coefficient one. These
labels have bounded degree, and the inverse has zero diagonal. Thus this formula supplies an
entrywise polynomial extension, regardless of the matrix's meaning on other tuples.

For a binary quadratic with nonsingular polar on h=2s coordinates, its Arf bit is the second
characteristic coefficient c_2(K^{-1}Q) plus binom(s,2) modulo two. This is the
[coordinate-free formula for the Gaussian return sign](../GAUSSIAN_SCALAR_LOOP_OBSTRUCTION.md#2-a-basis-independent-formula-for-the-arf-sign).
Replacing K inverse by the marker extension gives a bounded-degree polynomial
c_0+c_2(K^{-1}Q)+binom(s,2) on all parameter strings. On valid tuples it is the literal return sign.
Its coefficient list is polynomial in the total number of parameter bits. The derivation requires
exact return only on the tuples that enter the decoder.

For a complex family, use the complex Pauli tableau to decode the active ray before choosing its
correction. The same bounded-degree pullback argument works in binary label and two phase digits
modulo four. Realify the corrected complex word with its literal scalar. After correction, the ray
is on a single rebit and is one of four eighth-root directions up to sign. Its unsigned ray follows
from the polynomial Pauli data of the realified circuit. Append each of the four possible fixed
inverse eighth-root rotations in a separate analytical family and record the real sign polynomial
under zero return. Evaluating the corresponding one recovers the actual eighth root. Together with
the support magnitude, this gives the exact significant vacuum amplitude.

## Limit

This is a width-independent counting record for a polynomially parameterized Clifford family with a
bounded-round Gaussian description. To apply it with a large classical fiber label, that label
should first be isolated in a displacement and a bounded-degree scalar, so that only polynomially
many parameters remain in the Gaussian word. It does not itself bound the depth of general native
circuits.

From the repository root, run the
[exact marker replay](../../../scripts/certificates/two_bank_signed/verify_gaussian_marker_order.py).

```bash
python -B scripts/certificates/two_bank_signed/verify_gaussian_marker_order.py
```
