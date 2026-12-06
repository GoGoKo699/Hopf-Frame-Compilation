# Affine support and twirls for two arbitrary native T banks

[Signed-law theorem](../TWO_BANK_SIGNED_LAW.md) · [Syndrome parity](SYNDROME_PARITY.md)

## Completed axis charts

Let P,Q be the isotropic spans of the transported axes of the two middle T banks, in their actual
independent native axis bases of sizes d_P,d_Q. Arbitrary signs are allowed, and many wires can be
inactive. The cross-commutation matrix M has entries `[p_i,q_j]`. In the actual axis coordinates put

```math
\begin{aligned}
 U_P&=\mathrm{im}\,M\subseteq\mathbb F_2^{d_P},&
 U_Q&=\mathrm{im}\,M^{\mathsf T}\subseteq\mathbb F_2^{d_Q},\\
 I_P&=U_P^\perp,& I_Q&=U_Q^\perp.
 \end{aligned}
```

The perpendiculars use ordinary binary dot product in the stated axis coordinates. These hull
dimensions are properties of the active axis bases, not just the isotropic subspaces. Both U spaces
have dimension h, the cross-commutation rank. Although this definition works even when neither bank
is full, for full banks I_P and I_Q are simply the two axis-coordinate representations of P
intersect Q.

Choose symplectic Lagrangian completions P_hat,Q_hat of P,Q with common remainder L_0 by choosing
paired h-dimensional spaces P_1,Q_1 in the two linear spans with nondegenerate cross-pairing. Their
direct sum is nondegenerate. The remaining radicals P_0, Q_0 commute with each other and both paired
spans, hence lie together in a Lagrangian L_0 of the symplectic complement. Set P_hat=P_1+L_0 and
Q_hat=Q_1+L_0. When forming a basis for either completion, keep all actual native axes and append
the remaining basis vectors from L_0. Hence the computational Fourier image of P_hat in Q_hat's
chart is exactly U_Q with zeros in inactive coordinates, and conversely for Q_hat and U_P. These
completions only choose coordinates. They do not modify the physical circuit.

Let h be the rank of the cross-pairing. In these charts the normalized
central Choi ket has flat affine support. Its direction consists of a
duplicated common coordinate of dimension q−h and independent residuals
U_P and U_Q. The common tests come from the intersection of the two
completed Lagrangians. The flat Clifford phases and the two diagonal
native banks give a stabilizer quadratic plus two signed unary phases
modulo eight. Throughout, the Fourier space of a Clifford is the image
of the Z-input to X-output block of its symplectic matrix.

## 1. Physical twirl and the one-bank Fourier test

Work in a common transport frame where the middle is D_P D_Q and absorb the remaining fixed Clifford
into the probe on the Q side. Set

```math
A=D_P^\dagger C_yD_P,\qquad B=D_QK_yD_Q^\dagger,\qquad m(y)=\tau(AB).
```

Here C_y and K_y are the genuine separate physical Clifford probes, tau is normalized trace, and
each probe and each of A,B is Hermitian. Write eta0 for a significance threshold,
$`t=1+\log_2(1/\eta_0)`$, and consider a label y with $`|m(y)|\ge\eta_0`$.

Twirl over the Hermitian Pauli labels R in P_hat, which commute with D_P. Trace cyclicity and Pauli
orthogonality give

```math
\mathbb E_R\tau(ARABRB)=\mathbb E_R\tau(RABRBA)
 =\sum_{s\in\widehat P}|\widehat{AB}(s)|^2\ge |m(y)|^2.
```

Every summand is real in [-1,1], since A R A and B R B are Hermitian unitaries. Thus at least
$`\eta_0^2/2`$ of the R have summand at least $`\eta_0^2/2`$. Since R commutes with D_P, A R A is
Clifford. Also

```math
BRB=D_QG_RD_Q^\dagger,\qquad G_R=K_y(D_Q^\dagger RD_Q)K_y^\dagger.
```

is a Clifford decorated by one conjugated diagonal bank. The claim that D_Q conjugates any Pauli
into a Clifford follows from the per-axis quarter-turn formula, and the signs on the D_Q axes do not
change its symplectic tableau.

Compare the two Clifford computational kernel charts in Q_hat's basis keeping the active Q axes
first. Their row/column supports are symmetric because the operators are Hermitian. For the
decorated operator, D_Q only modifies entry phases, so supports and their constant magnitudes agree
with those of G_R. On the matched affine chart the extra phase is `g(x)-g(x')` where
$`g(x)=\sum_{i\ \mathrm{active}}\sigma_i x_i\pmod 8`$ and every such sigma_i is odd. The Fourier
image of A R A lies in U_Q: its symplectic map is a product of transvections on some of the actual P
axes, each with X coordinate in U_Q. Thus the common Fourier directions of the matched chart lie
entirely in the active coordinates. The normalization is at most one, by the matched-kernel formula
below. The Lampert biased-cubic restriction proved below gives a vertical subspace M of codimension
O(t) within the common Fourier directions, and a projection X of codimension O(t) in the full
computational label space, with `T_g(M,X,X)=0`. The Fourier-image dimension of G_R exceeds dim M by
O(t), by significance of the paired chart. Since $`T_g(u,a,b)=\sum_{i\ \mathrm{active}}u_i a_i b_i`$
and u lies in U_Q, this forces
$`\mathrm{wt}(u)=\mathrm{rank}\,\mathrm{diag}(u)\le 2\,\mathrm{codim}\,X=O(t)`$ for every u in M. A
linear space M has a word of weight at least dim M, by putting ones at all pivot coordinates.
Therefore G_R has Fourier rank O(t) on at least an eta0^2/2 fraction of R. Constants are uniform in
width and sign choices.

## 2. Turn the twirl into a residual dimension bound

In Q_hat's computational chart let B_y denote the Z-to-X block of K_y's unsigned symplectic map.
This block is symmetric because the Clifford probe is involutory up to global phase: an involutory
symplectic matrix equals its symplectic inverse. Write v_i for its i-th column. The active
Q-syndrome h(R) with entries `[R,q_i]` is uniform on U_Q, by construction of the completions. Its
annihilator consists exactly of active combinations of q_i that lie in L_0.

The unsigned conjugation of D_Q^dagger R D_Q on a symplectic Pauli label is the product of commuting
transvections on axes q_i selected by this syndrome. After conjugation by K_y, the axes become K_y
q_i and have X components v_i. Therefore G_R has Fourier block

```math
M(h)=\sum_{i\ \mathrm{active}}h_i v_i v_i^{\mathsf T}.
```

The previous probability bound gives $`\mathbb E_{h\in U_Q}2^{-\mathrm{rank}\,M(h)}\ge 2^{-O(t)}`$.
The expectation is exactly the bias of the binary trilinear form

```math
\Theta_y(h,a,b)=a^{\mathsf T}M(h)b=\sum_{i\ \mathrm{active}}h_i(B_ya)_i(B_yb)_i.
```

on $`U_Q\times\mathbb F_2^q\times\mathbb F_2^q`$. Indeed averaging over b tests whether M(h)a
vanishes. Hence the analytic rank is O(t). By Lampert's linear slice-rank bound the form vanishes on
$`U_0\times Y\times Y`$ with $`\mathrm{codim}_{U_Q}U_0=O(t)`$, $`\mathrm{codim}\,Y=O(t)`$. First
take the three factor-wise kernel intersections of the low-slice-rank representation and then
intersect both latter factors to make Y common. Set a=b to obtain

```math
\mathrm{pr}_{\mathrm{active}}(B_yY)\subseteq U_0^\perp,
 \qquad \mathrm{pr}_{\mathrm{active}}(V_y)\subseteq I_Q+\text{a subspace of dimension }O(t).
```

The second inclusion follows because $`I_Q=U_Q^\perp`$ has codimension O(t) in $`U_0^\perp`$ within
the active space and passing from `B_y Y` to $`V_y`$ adds at most codim Y. This step concerns
quotient dimensions and does not assert projection onto a coordinate sublist. The analogous physical
Q/P reversal gives the P-side bound for the other probe, with U_P and I_P.

## Matched kernel normalization

Consider two flat Clifford kernels on one q-bit chart, with one kernel conjugated by a cubic
diagonal phase. Write C and E for the underlying Hermitian Cliffords.
They are Hermitian involutions. If their computational Fourier
ranks are r_C,r_E and their column translation spaces are U_C,U_E,
the positions of every computational column are affine cosets of
those spaces, with nonzero entry magnitudes 2^(−r_C/2) and
2^(−r_E/2), respectively. This follows from the Clifford Choi
affine-support normal form or from the image of its input Z checks.

Let H=U_C∩U_E, h=dim H. The feasible x for which both columns
have at least one common position form an affine set A of
codimension a when nonempty. For each feasible x, the common
output positions x' form an affine coset of H. The set R of
matched pairs (x,x') is itself affine. On it, each column phase
has additive degree at most two. The signed endpoint moment is

```math
\begin{aligned}
 \langle D_f|C\otimes E^{\mathsf T}|D_f\rangle
 &=2^{h-(r_C+r_E)/2-a}\mathbb E_{(x,x')\in R}\,\omega^{P(x,x')},\\
 P(x,x')&=f(x)-f(x')+q_C(x,x')-q_E(x,x').
 \end{aligned}
```

with a fixed transpose and conjugation convention as in R106.
Indeed, the trace expression is the sum of overlapping matrix entries
for C and E, with one complex conjugated. There are 2^(q−a+h)
pairs. Empty R gives a zero moment. The prefactor is at most one
even at extensive Fourier rank, because h≤min(r_C,r_E).
Significance forces

```math
a+(r_C+r_E-2h)/2\le\log_2(1/\eta),\qquad |\mathbb E_R\omega^P|\ge\eta.
```

As C,E are Hermitian, swapping x and x' preserves R. The
projections of its direction space to either factor both have
codimension a.

By the biased cubic lemma below, the direction space
of R has a subspace Z of codimension O(t) on which the cubic tensor
of P vanishes. Write X=pr₂(Z) and M={u:(0,u)∈Z}. Then

```math
\mathrm{codim}\,X=O(t),\quad M\subseteq H,\quad \mathrm{codim}_H M=O(t),\quad T_f(M,X,X)=0.
```

For the last identity insert a vertical vector and two arbitrary
vectors of Z into the cubic tensor of P. The Clifford phases
have no cubic tensor, and the f tensor on the input coordinate
has a zero argument. This also proves that the test uses literal
signed moments rather than magnitudes alone.

## The biased-cubic restriction

Use the additive derivative Δ_h f(x)=f(x+h)-f(x), with domain over F₂
and phase values in Z₈. The degree condition means fourth derivatives
vanish. This condition holds for every weighted sum of integer lifts
of affine Boolean functions. A derivative along a direction that
changes an affine bit acts by multiplying its nonconstant part by
−2. Three such derivatives gain a factor 4, and the fourth vanishes
modulo 8. Weighted cubics are closed under affine substitutions.

The third difference is independent of x. The identity
Δ_{a+b}=Δ_a+Δ_b+Δ_aΔ_b proves that it is additive in each
direction, and its values therefore lie in {0,4}. Define the
trilinear form T(a,b,c)=Δ_aΔ_bΔ_c f/4 in F₂. The Gowers product
identity and successive Cauchy–Schwarz inequalities give

```math
\mathbb E_{a,b,c}(-1)^{T(a,b,c)}=\|\omega^f\|_{U^3}^8
 \ge |\mathbb E_x\omega^{f(x)}|^8.
```

If the right-hand bias is β>0, T has analytic rank at most
8 log₂(1/β). Lampert, *Slice Rank and Analytic Rank for Trilinear
Forms*, Theorem 1.2, bounds its slice rank by
5 arank + 4 log₂(arank+1) + 29 over F₂. See [the published theorem](https://doi.org/10.19086/da.145198).
For each slice summand take the kernel of its singled-out linear
factor, interpreted in the common domain of the three inputs.
Intersecting these kernels gives a subspace U of codimension
s=O(1+log₂(1/β)) on which T|U³=0.

## Support-check twirl

Let L be any affine computational support of a normalized flat ket $`\psi_f`$, with weighted-cubic
phase, and let G be any Clifford on its physical wires. Assume
$`|\langle\psi_f|G|\psi_f\rangle|\ge\eta`$, and set $`t=1+\log_2(1/\eta)`$. For each signed
computational stabilizer check R_s of L, let v(s) be the binary X shift of $`G^\dagger R_sG`$. It is
a linear function of the check label s.

There is a subspace of check labels of codimension O(t) on which `v(s)` lies in the direction of L,
and a further such restriction with

```math
T_f(v(S_0),X,X)=0.
```

where X is a subspace of the direction of L of codimension O(t). Constants are absolute. Thus a
significant overlap makes the pulled-back support translations an approximate common cubic radical,
regardless of the matched-chart excess normalization.

Projection onto the computational support L is the uniform average of its signed check Paulis. Cauchy–Schwarz gives

```math
\eta^2\le\langle\psi_f|G^\dagger\Pi_LG|\psi_f\rangle
 =\mathbb E_s\langle\psi_f|G^\dagger R_sG|\psi_f\rangle.
```

The Pauli moment is zero when `v(s)` is outside the direction of L. The matching set S is linear and
thus has codimension at most $`2\log_2(1/\eta)`$ by bounding each term by one. For v in the
direction of L, the Pauli moment is a weighted-quadratic phase bias on L from the additive
derivative `f(x+v)-f(x)`, combined with a linear Pauli phase. Its magnitude is zero or
$`2^{-\mathrm{rank}(T_f(v,\cdot,\cdot))/2}`$. This is the stabilizer quadratic Gauss-sum rule,
including the repeated-index terms of the weighted Clifford phase. Therefore, by Jensen or
Cauchy–Schwarz on the uniform s in S,

```math
\mathbb E_{s\in S}\,2^{-\mathrm{rank}(T_f(v(s),\cdot,\cdot))}\ge\eta^4.
```

This is exactly the bias of the trilinear form $`(s,x,x\prime)\mapsto T_f(v(s),x,x\prime)`$, since
averaging one latter factor tests the kernel of the displayed matrix. Apply the linear slice-rank
versus analytic-rank bound from Lampert, and intersect the last two kernel spaces to obtain X as
stated. The codimension loss of S is already O(t).
