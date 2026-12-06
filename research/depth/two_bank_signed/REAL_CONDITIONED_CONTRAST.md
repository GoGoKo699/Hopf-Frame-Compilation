# Three-bit real contrast and conditioned-law rejection

[Signed-law theorem](../TWO_BANK_SIGNED_LAW.md#depth-floors) · [Complex block rejection](../CHOI_SIX_LAYER_LOWER_BOUND.md#random-block-rejection)

A finite local real ensemble rules out every fixed vanishing-radius
prediction for the clean-zero conditional logical measurement, uniformly
over the oriented logical stabilizer basis. The proof uses three
logical bits per independent block and tolerates initialized isometry
error 1/64.

## Exact three-bit contrast certificate

Let d=8. Take the finite local real frames given by all ordered tree swaps or identities (rotation
angles 0 or pi/2), optionally replacing one selected angle by pi/4. Also allow arbitrary even
input-column and output-row signs. These signs are achievable within the real Hopf frames: every
tree edge can realize a simultaneous minus sign at both endpoints by adding pi to its rotation, then
transport the signs past other real rotations using angle negation; the tree-edge pair signs span
all even sign patterns. The ensemble may equivalently be all local angles independently uniform from
multiples of pi/4, which contains every one of the witnesses and is invariant under a global minus
sign.

The signed stabilizer measurement moments of a local real Choi state are 1/d Tr(P W Q^T W^T), with
one Pauli P on output and one Q on input. The following three tests certify nonconstant moments.

1. If both P and Q are Z-only, evaluate their integer trace correlation for every ordered tree permutation. Any change from the identity value gives contrast at least 2/d.
2. If both have a nonzero X mask and their local Y parities agree, search for a tree permutation that maps an input pair of the Q separation to an output pair of the P separation. Then the paired trace contribution in an even output-row sign sector is ±2/d times that output pair's sign product. Distinct unordered output pairs give distinct nontrivial characters even when signs have even parity: their symmetric difference is nonempty and has size at most four, less than d. Thus an existing matched pair gives a nonconstant moment, with contrast at least 2/d. Equal Y parity makes the paired term real and nonzero. Unequal parity moments cannot be detected by real frames.
3. If P has nonzero X mask and even Y parity and Q is Z-only, a single pi/4 rotation with all other angles monomial gives a variable moment when its two final output labels have the P separation and its two initial input labels have opposite Q eigenvalues. The off-diagonal entry of W Q W^T on that pair has magnitude one, and the row signs can flip its contribution. The contrast is 4/d. The analogous input-side criterion is obtained by exchanging the roles of P and Q and using even column signs.

These tests need not find every varying Pauli. They suffice because every dimension-six isotropic
space of Pauli labels on the six local Choi qubits contains at least one flagged label. The
accompanying C++ certificate enumerates canonical reduced-row-echelon prefixes and prunes an
extension once an old group element plus its new pivot row would be flagged or once it violates
isotropy. Pivot heights increase and previously chosen rows must vanish in every new pivot column,
so every feasible reduced echelon basis is included. The sign orientation and ordering of the
commuting generators may change the sign of a certified contrast but not its magnitude.

Run:

    g++ -O3 -std=c++17 -Wall -Wextra -Werror scripts/certificates/two_bank_signed/real_local_contrast.cpp -o /tmp/hopf-real-three
    /tmp/hopf-real-three one-rotation

The result is 'Nonvarying Lagrangian: no' and visited prefix counts 1, 2352, 170393, 275402, 25368,
0, 0. Every oriented local basis therefore admits two real local matrices whose output laws have a
contrast at least 1/4 in the same stabilizer moment and hence TV distance at least 1/8. This is an
integer label certificate with exact rational contrasts. With permutations only the routine instead
finds a nonvarying Lagrangian. On two system bits the finite angle scout also finds the known
product-basis failure.

## Rejection by per-prefix total variation

Fix an oriented logical endpoint stabilizer measurement. Work conditionally on the input clean bit
zero and assume its law is close to a genuine predicted law Q' from a fixed net.

Here is the large-rank adaptation explicitly. Set the first n−3 levels
to identity, then pick local angles independently and uniformly among
the multiples of π/4, using 2^(n−3) independent blocks. The local law is
invariant under global −1, since the tree-edge pair signs span the even
patterns on eight leaves. Thus every ray overlap has mean zero. In the
R106 prefix orbit there are at most 4^6 local Pauli rays with equal
multiplicities. The smallest positive local variance over the finite list
is a fixed constant. Consequently any nonzero normalized sum has a
uniform Lindeberg bound, because each normalized summand is O(B^(−1/2))
for a coset of B prefixes. Along any sequence of orientations and
outcome rays the covariance admits a convergent subsequence with trace
one. The central limit theorem applies also to a singular limit, by
applying the one-dimensional theorem to nonzero-variance projections
and Chebyshev to zero-variance projections. The uniformly bounded fourth
moments give convergence in Wasserstein distance for the squared
moduli. For a centered Gaussian of covariance eigenvalues λ and 1−λ,
its squared modulus is λZ₁²+(1−λ)Z₂² with independent standard real
normals. The expectation of every convex function is minimized at
λ=1/2 by convexity and exchangeability of the two squares. Applying
this to x ↦ (x/2−a)₊ gives the same R106 lower expectation e^(−2)/2−o(1)
for the sum of deficits against a fixed predicted law. The R106
concentration proof for independent blocks uses only the Hamming
stability of the state and gives a uniform exp(−Ω(N)) small-tail bound.
A successful circuit has clean-zero conditional law within ε of the
ideal law, so its vanishing-radius prediction would make the deficit
sum at most ε+o(1), below 0.02 for large n. This excludes the high-rank
case. Use its fixed rank threshold in the bounded-rank case below.

For bounded prefix X-rank, retain the measurements with no prefix shifts. They commute with
dephasing the physical input prefix: a lift commutes with every copied prefix Z_out Z_in check, so
its input and output prefix X labels agree and vanish on the retained subgroup. Write B for the
constant-bounded number of block labels t in a reported prefix coset c and m_c for the ideal
probability of c. For each fixed physical input prefix t, the complete isometry promise gives a
normalized clean-zero Choi state within distance epsilon of its ideal local state. The local
projected measurement law differs in TV by at most epsilon even if some probability goes to other
cosets. Averaging over t in c, the actual subdistribution R_c on the reported c and its local
outcomes obeys

```math
\sum_j (p_c(j)-R_c(j))_+\le\varepsilon.
```

Here p_c is the ideal distribution obtained by averaging the appropriate shifted local law over the
B input prefixes. Positivity of contributions from prefixes outside c means the actual coarse
conditioned law Q(c,j) is at least m_c R_c(j).

Choose a constant alpha > 0 with 2 epsilon + 3 alpha < 1/8, which holds for sufficiently small alpha
when epsilon=1/64. A fixed positive fraction of the equal-mass cosets have predicted mass Q'(c) <=
(1+alpha)m_c by normalization of Q'. In each such coset select a certifying local stabilizer moment,
and use a pair of local frames whose values in that moment differ by at least 1/4. Known outcome
shifts across input prefixes t multiply the given moment by known signs. Use one frame in each
sign-preserving position and the other frame in every sign-reversing position, then exchange them
for the second coset assignment. The contrast adds across the fixed t values, leaving the average TV
separation at least 1/8.

If q_j=Q'(c,j)/m_c had one-sided deficit at most epsilon+alpha from both alternatives, their
pointwise maximum would have sum at most 1+alpha+2(epsilon+alpha), contradicting the TV contrast.
Thus one fixed assignment yields deficit >epsilon+alpha. On that assignment the actual reported law
incurs Q-to-Q' excess at least alpha m_c, by the previous one-sided estimate for R_c. Each selected
assignment has uniformly positive probability, and the disjoint cosets give independent events. A
Chernoff bound forces total TV separation bounded away from zero except on a set of probability
exp(-c 2^n), uniformly over Q' and logical orientations. The original R106 union argument then
applies to a subexponential net of **conditioned** laws.
