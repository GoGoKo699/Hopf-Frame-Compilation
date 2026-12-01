# A source-count barrier for symplectic commutator readout

[Full-input algebra extraction](ALGEBRA_QUERY_EXTRACTION.md) ·
[Earlier translation-carrier bound](SCALAR_REPRESENTATION_PRODUCT.md#5-a-source-cost-barrier-survives-pauli-carrier-compression) ·
[Conditional query interface R98](QUERY_DEPTH_FRAME_TRANSFER.md)

Compressing a full-table extraction into an arbitrary linear Pauli
carrier does not remove its separately paid source cost. A degree-d
matrix coefficient of an elementary abelian symplectic representation
requires at least $`2^{d-1}`$ carrier qubits and that many T gates in a
source producing the representation by Pauli conjugation. The carrier
need not be an algebra quotient, a regular representation or a specified
Pauli orbit.

The same numerical barrier was already known for the narrower Clifford
translation-carrier architecture. The result here removes that orbit
hypothesis. It remains a source-architecture theorem. Two independent
half-address representations escape its single-representation premise;
section 5 gives a completely charged witness. Sections 6--7 show that
universal Pauli probes still contain the complete dirty-indicator task,
even for noncommuting probe labels, and transfer a hypothetical faster
probe compiler to every R98 output length and dirty allocation. No faster
probe compiler, unrestricted query lower bound or improved R98 depth is
claimed.

## 1. The readout contract and theorem

Let $`V=\mathbb F_2^{2w}`$ be a w-qubit Pauli-label space with its usual
nondegenerate alternating pairing. Let

```math
S:\mathbb F_2^a\longrightarrow\mathrm{Sp}(V),\qquad
S_{x+y}=S_xS_y,\qquad S_0=I
```

be any binary symplectic representation. No choice of computational
coordinates, carrier subspace, native axes or quotient is imposed.
For fixed probe labels u,v, consider the Boolean function

```math
h(x)=\langle u,(S_x-I)v\rangle.                         \qquad(1)
```

This is exactly the scalar exposed by a nested Pauli commutator. If C_x
is any Clifford lift of S_x, and the Pauli probes use their actual
unitary adjoints, then

```math
K_x=C_xP_vC_x^\dagger P_v^\dagger,\qquad
K_xP_uK_x^\dagger P_u^\dagger=(-1)^{h(x)}I.           \qquad(2)
```

K_x is a Pauli up to its literal scalar. That scalar cancels with its
actual adjoint in the second commutator. Thus (1) does not borrow an
address-dependent phase from the Clifford lift. Conversely, a different
readout involving an additional signed phase or nonlinear function of the
tableau is not covered merely because it also uses Cliffords.

**Theorem.** If h has Boolean degree $`d\ge1`$, then

```math
w\ge2^{d-1}.                                          \qquad(3)
```

For each direction in a chosen degree-d monomial, after restricting the
other address coordinates to zero, one also has

```math
\mathrm{rank}(S_{e_i}-I)\ge2^{d-1}.             \qquad(4)
```

Suppose, in addition, a fixed physical source F and a linear-label Pauli
family P_x satisfy $`C_x=FP_xF^\dagger`$ with every C_x Clifford on the
entire physical carrier. Then every exact Clifford+T implementation of
F, including any extra arbitrary returned helpers, obeys

```math
T(F)\ge2^{d-1}.                                       \qquad(5)
```

It suffices that the relevant input Pauli subgroup has Clifford images;
F need not be C3 on all probes and its inverse need not be C3. The P_x
may have their fixed Pauli multiplication cocycle: conjugation preserves
it, and the symplectic matrices still form the displayed representation.
A source specified only on an initialized sector is outside this theorem.

## 2. A free cyclic module is forced by the top coefficient

Restrict to the coordinates of a degree-d monomial and relabel them
$`1,\ldots,d`$. Put $`N_i=S_{e_i}-I`$. The representation law gives

```math
N_i^2=0,\qquad N_iN_j=N_jN_i,\qquad
S_x=\prod_{i=1}^d(I+x_iN_i).
```

The top coefficient of (1) is one, so
$`\langle u,N_1\cdots N_dv\rangle=1`$. In particular its vector
$`N_{[d]}v`$ is nonzero. All $`2^d`$ vectors

```math
N_Av:=\prod_{i\in A}N_i v,\qquad A\subseteq[d]
```

are linearly independent. To prove this, take a nonzero relation and
choose a supported A of minimum cardinality. Multiply the relation by
$`N_{[d]\setminus A}`$. A term B not contained in A vanishes because a
square-zero factor is repeated. A proper subset B of A has zero
coefficient by minimality. Only the A term remains, giving the
contradiction $`N_{[d]}v=0`$.

Thus their span is a free cyclic module for
$`\mathbb F_2[e_1,\ldots,e_d]/(e_1^2,\ldots,e_d^2)`$, embedded in V.
It has dimension $`2^d`$, proving (3). On this independent basis, N_i
maps each A not containing i to $`A\cup\{i\}`$ and kills all remaining
vectors. Its rank on this subspace is $`2^{d-1}`$, proving (4).

The proof requires neither regularity of the full carrier nor a prior
algebra-quotient description. It also applies whenever any linear
functional of S_x has degree d: the corresponding top matrix coefficient
is nonzero, so choose v on which that matrix is nonzero. In particular,
XORing any fixed collection of probe readouts for the same representation
does not bypass (3)–(4).

## 3. The actual source cost, including approximation scope

A Clifford C with symplectic matrix S has exactly
$`2^{\mathrm{rank}(S-I)}`$ nonzero Hermitian-Pauli coefficients,
all of the same magnitude in normalized Hilbert–Schmidt coordinates.
The retained [Pauli-support proof](SCALAR_REPRESENTATION_PRODUCT.md#52-a-physical-t-gate-can-at-most-double-pauli-support)
applies without a translation-orbit premise: fixed labels confine support
to one coset of $`\mathrm{im}(S-I)`$, and the Clifford intertwining
relation makes the whole coset occur.

Conjugating one Pauli through F, with t physical T/T-dagger gates,
produces at most $`2^t`$ terms. Every T conjugation splits a term into
at most two, and every Clifford only permutes terms. Applying this to
$`FP_{e_i}F^\dagger=C_{e_i}`$ and using (4) proves
$`t\ge\mathrm{rank}N_i\ge2^{d-1}`$. The count here is T(F),
not twice T(F): one conjugation through a physical T gate doubles the
support once. Returned arbitrary helpers tensor the target image with
identity and change neither its support nor its displacement rank.

The same retained support argument covers full-operator source
approximation. If a native W is within delta in operator norm of F tensor
helper identity, with $`\delta\lt 1/2`$, then

```math
T(W)\ge2^{d-1}+\log_2(1-4\delta^2).
```

For $`\delta\lt 1/(2\sqrt2)`$, integer T-count is still at least
$`2^{d-1}`$. This is a guarantee about the whole source on every input.
Small error of a final commutator alone does not imply it.

For a full-degree a-address table, the eight separately implemented
source calls of the [algebra extraction](ALGEBRA_QUERY_EXTRACTION.md)
therefore require at least $`8\cdot2^{a-1}=4Q`$ T gates, where
$`Q=2^a`$. The inverse has the same minimum count by native reversal.
Even an optimal compressed carrier and an optimal implementation of each
complete source cannot meet R98's $`O(\sqrt Q)`$ count at square-root
or larger dirty width by this route. This strengthens the earlier
algebra-quotient diagnosis to arbitrary linear Pauli carriers under (1).

This lower bound must not be charged after a compiler fuses and
resynthesizes the entire scalar word. Such a circuit need not implement
any of the separately specified sources. The theorem gives no growing
T-depth lower bound and no lower bound for a different query mechanism.

## 4. The binary carrier bound is sharp

The dimension and rank statements are sharp as binary representation
claims. On the $`2^d`$-dimensional square-zero algebra R_d, define

```math
\langle b,c\rangle=[e_{[d]}](bc),\qquad
S_xb=\left(\prod_{i=1}^d(1+x_ie_i)\right)b.
```

Complementary basis subsets pair to one, so the form is nondegenerate.
It is alternating: every square b squared is its constant coefficient,
which has zero top coefficient for positive d. Multiplication by each
unit preserves the pairing because its square is one. Thus this is a
symplectic representation on exactly $`w=2^{d-1}`$ qubits' label space.
With $`u=v=1`$, (1) is precisely the degree-d conjunction, and every
N_i has rank $`2^{d-1}`$.

This witnesses the binary bound, not an optimal native source. No
simultaneous Clifford lift, Pauli-conjugating source or synthesis with
exactly that T-count is inferred from the matrices alone.

## 5. Two half-address families escape the premise

Split the address into u,v with lengths p,q. Put $`m=2^p`$ and
$`n=2^q`$, so $`mn=Q`$. For an arbitrary m-by-n truth table D, use
m arbitrary carrier qubits A_i and n arbitrary carrier qubits B_j.
Define

```math
\gamma_u=X_{A_u},\qquad
\delta_v=Z_{B_v}\prod_i Z_{A_i}^{D_{iv}}.
```

Their literal commutator is $`(-1)^{D_{uv}}I`$ on every carrier input.
Both families have explicit Clifford translations. Let P_u^A and P_v^B
be the wire permutations adding the half-address to the corresponding
bank index. Let

```math
C_D=\prod_{i,j:D_{ij}=1}\mathrm{CX}(A_i;B_j).
```

These cross-bank CNOTs commute; its actual inverse is their reversed
word. It uses exactly wt(D) elementary Cliffords, at most Q. Then

```math
\gamma_u=P_u^A X_{A_0}(P_u^A)^\dagger,\qquad
\delta_v=C_D P_v^B Z_{B_0}(P_v^B)^\dagger C_D^\dagger.
```

The two symplectic translation representations generally do not commute
with each other. Their joint product is not the representation required
in section 1. This is a real escape from that premise: for a balanced
split the carrier has $`m+n=O(\sqrt Q)`$ qubits, even for a full-degree
table. These half-translation families need not have the extra source
form $`FP_xF^\dagger`$; for example, a nontrivial wire permutation can
have nonzero trace, whereas a conjugated nonidentity Pauli has zero trace.
Thus (5) is not being applied to these sources. No claim about an
unavailable free wire translation is made.

Here is the complete query interface that would use these families.
Let U_A and U_B be actual coherent controlled wire-translation sources
on their respective half-address and bank, each with its own supplied
native word, actual inverse and arbitrary-helper-return certificate.
They may change those addresses internally but return them at each
completed source call. They do not include the original output z.
Build the controlled moving probe

```math
A_z=U_A\mathrm{CX}(z;A_0)U_A^\dagger
```

and the moving phase probe

```math
B=C_DU_B Z_{B_0}U_B^\dagger C_D^\dagger.
```

Chronologically apply $`A_z,B,A_z^\dagger,B^\dagger`$, with Hadamards
on z at both ends. Its action is the literal XOR of $`D_{uv}`$ into z,
with both carrier banks, both half-addresses and all helpers returned.
The controlled probe uses the arbitrary z itself, not a copied control.
Let $`T_A,G_A,d_A,b_A`$ and $`T_B,G_B,d_B,b_B`$ be common bounds
for each supplied source word **and its actual native inverse**. This
matters because a positive-S alphabet need not give equal raw Clifford
counts under reversal. The full native ledger is

```math
\begin{aligned}
T&\le4T_A+4T_B,\\
G&\le4G_A+4G_B+4\mathrm{wt}(D)+8,\\
D_T&\le4d_A+4d_B,\\
B_{\mathrm{extra}}&\le m+n+\max(b_A,b_B),\qquad a_{\mathrm{clean}}=0.
\end{aligned}                                                   \qquad(6)
```

The four C_D occurrences, four top-level source inverses, two controlled
probe CNOTs, two $`Z=S^2`$ words and two output Hadamards are all included.
The source-helper pool is separate from both carrier banks and reused
only after complete return. The actual inverse has the same displayed
ledger after adjacent S-power reduction. Identity actions for zero
half-addresses are included in the full-source promises, not omitted
from a coherent controlled call.

There is an existing paid but insufficient source baseline: execute one
batch of controlled disjoint swaps per half-address bit. Literal Fredkin
words give $`T_A,G_A=O(pm)`$, $`d_A=O(p)`$, and no extra work; similarly
for B. With a balanced split this has $`O(a\sqrt Q)`$ T count and O(a)
depth, although its total Clifford count is O(Q) and carrier width is
$`O(\sqrt Q)`$. The native batches share bank wires and cannot be declared
simultaneous merely because the ideal permutations commute.

The retained [R91 dirty-indicator mechanism](PARALLEL_BILINEAR_WORD_QUERY.md)
already implements the same scalar table query with
$`O(\sqrt Q)`$ T count, O(Q) Cliffords and logarithmic address depth.
That construction already supplies the appropriate fair baseline. The
first missing operation here is a complete selector or probe-transport
implementation with the same count and width and sublogarithmic depth;
rewriting the table as a commutator does not pay it. Section 7 supplies
the joint multi-output schedule under a uniform complete probe-source
hypothesis, including all R98 count/width budgets and shared addresses.
That conditional reduction still requires the faster source itself.

## 6. Universal Pauli probes contain a complete dirty indicator

The single-representation bound does not apply to Section 5's two
families. There is nevertheless a precise reduction for this more general
architecture. Let $`m=2^p`$, $`n=2^q`$, and let gamma_u and delta_v
be fixed Pauli labels on w carrier qubits, independent of the prescribed
table. Suppose every binary m-by-n table D can be programmed by a fixed
carrier Clifford C_D so that

```math
D_{uv}=\langle\gamma_u,S_D\delta_v\rangle.             \qquad(7)
```

The labels within either family need not commute. The premise concerns
this exact bilinear readout; an additional table-dependent scalar oracle
or table-dependent probe family is not included.

**Independence consequence.** The m labels gamma_u are linearly
independent, as are the n labels delta_v. Indeed, a fixed nonzero relation
among the gamma labels would give the same relation among every column
of every D in (7). Choosing a column violating it is a contradiction.
The argument for delta is the corresponding row argument. Thus a
universal table program cannot compress either label list by linear
relations, even when the two families do not form a joint representation.

### 6.1. Exact conversion without commuting dual probes

Only independence is needed for the following conversion. Suppose an
actual native source M, with arbitrary returned helpers d, implements

```math
M|u,A,d\rangle
 =e^{i\phi(u)}|u\rangle P_{\gamma_u}|A\rangle|d\rangle .
                                                               \qquad(8)
```

The carrier A has w qubits. M may change the address internally but
returns it on every completed physical input. The source's literal
address-dependent scalar is allowed; its actual inverse is supplied.
Every carrier and helper input is arbitrary. No source is assumed on
an initialized sector only.

Symplectic duality supplies labels q_j with
$`\langle q_j,\gamma_u\rangle=\mathbf1[j=u]`$ for
$`0\le j,u\lt m`$. Choose their positive Hermitian tensor-Pauli
representatives. On a separate arbitrary m-bit output Y, let C be the
fixed Clifford word consisting of controlled-$`P_{q_j}`$ operations,
controlled by $`Y_j`$, in one fixed order. For each computational Y,
its carrier action C_Y is an ordered Pauli product. The q_j may
anticommute, so that product may have a nonreal scalar. Actual
conjugation nevertheless gives

```math
C_YP_{\gamma_u}C_Y^\dagger
  =(-1)^{\sum_jY_j\langle q_j,\gamma_u\rangle}P_{\gamma_u}
  =(-1)^{Y_u}P_{\gamma_u}.                              \qquad(9)
```

Chronologically execute

```math
H_Y,\quad C,\quad M,\quad C^\dagger,\quad M^\dagger,
\quad H_Y.                                             \qquad(10)
```

The inner commutator is exactly $`(-1)^{Y_u}`$. Equation (10) is
therefore the full-input dirty indicator

```math
|u,Y,A,d\rangle\longmapsto|u,Y\mathbin\oplus e_u,A,d\rangle.
```

Both the scalar in C_Y and phi(u) cancel against actual adjoints.
The carrier, helpers and address all return, including reference
correlations. Y is the indicator's arbitrary **output** register; it
is not a prepared one-hot state or an initialized helper.

### 6.2. Compiled forward and actual-inverse ledgers

Every controlled tensor Pauli in C is an elementary Clifford word.
A controlled X uses one CNOT, a controlled Z uses H/CNOT/H, and a
controlled Y uses $`S\,\mathrm{CX}\,S^\dagger`$ on its target.
In the positive-S alphabet these cost at most one, three and five
Clifford gates, respectively. There is no extra controlled sign because
the q_j representatives were chosen positive. Reversing the actual word
and reducing adjacent S powers gives the same bounds for its inverse.
Consequently

```math
G(C),G(C^\dagger)\le5mw.
```

Let $`T_M,G_M,d_M,b_M`$ be common upper bounds for M and its actual
inverse; b_M excludes its p-bit address and w-bit carrier. Then (10)
and its actual native inverse have the simultaneous bounds

```math
\begin{aligned}
T&\le2T_M,\qquad D_T\le2d_M,\\
G&\le2G_M+10mw+2m,\\
B_{\mathrm{extra}}&\le w+b_M,\qquad a_{\mathrm{clean}}=0.
\end{aligned}                                                   \qquad(11)
```

The indicator output Y is excluded from its extra work count. When it
is later used as a dirty bank inside a word query, those m wires must
also be included in that query's simultaneous allocation. No fresh
copy of an address control is used. Binary linear solving supplies the
q_j and hence a terminating Clifford-wrapper compiler.

If a source F supplies (8) through $`M=FP_0F^\dagger`$, the
conversion uses four actual F/F-dagger calls and two fixed probe words.
For common source/inverse bounds $`T_F,G_F,d_F,b_F`$ and a fixed
Pauli word whose two orientations each cost at most g_0 Cliffords, this
gives

```math
T\le4T_F,\qquad G\le4G_F+2g_0+10mw+2m,\qquad
D_T\le4d_F,\qquad B_{\mathrm{extra}}\le w+b_F.
```

It does not assume that F implements a full selected wire permutation.

The [native fixtures](../../tests/test_symplectic_module_query_barrier.py)
compile two small sources explicitly. With rightmost factors acting
first, the one-address source is

```math
M_1=T_xX_tS_x\,\mathrm{CZ}(x;t),
```

whose probe labels are X and Y. The two-address source uses a literal
Fredkin F swapping two carrier wires under $`x_1`$:

```math
M_2=T_{x_0}F^\dagger
       [X_{A_0}S_{x_0}^\dagger\mathrm{CY}(x_0;A_0)]F.
```

Its labels at $`u=x_0+2x_1`$ are
$`X_{A_0},Z_{A_0},X_{A_1},Z_{A_1}`$. Both sources retain the
scalar $`\omega^{x_0}`$ (x in the first fixture). The Fredkin is
fully compiled using the retained 7-T, 14-Clifford, five-band word;
no controlled native source is supplied for free. The resulting emitted
ledgers are:

| Native fixture | Source T | Source G / actual-inverse G | Source T-depth | Indicator T | Indicator G / actual-inverse G | Indicator T-depth |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| $`p=1,m=2,w=1`$ | 1 | 8 / 10 | 1 | 2 | 34 / 34 | 2 |
| $`p=2,m=4,w=2`$ | 15 | 40 / 38 | 11 | 30 | 102 / 102 | 22 |

All 16 and 256 physical input columns, respectively, and the actual
inverse words are checked exactly. These are phase and interface
fixtures, not count or depth optima; the one-address indicator itself
is Clifford. Their explicit source phases test the cancellation that
an abstract unsigned-label calculation would miss.

<a id="nonmonomial-rank-lift-selector"></a>

### 6.3. A linear non-Pauli lift can still require a complete selector

Let f be a prescribed binary table with $`m=2^p`$ rows and n columns.
Suppose distinct rows have normalized Hamming distance at least $`\rho>0`$.
The Walsh table $`f(u,v)=u\cdot v`$ has $`\rho=1/2`$. On w arbitrary
carrier qubits consider complete Hermitian unitary probes

```math
R_u=\sum_i a_{ui}\Gamma_i,\qquad S_v=\sum_j b_{vj}\Delta_j,
```

with real coefficients and fixed signed Hermitian Pauli lists. The lists
and probes may depend on f. Assume the $`\Gamma_i`$ are pairwise
anticommuting with independent binary labels. Assume all cross-products
$`\Gamma_i\Delta_j`$ have distinct Pauli labels up to phase. This holds
when the union of the two label lists is independent. The $`\Delta_j`$
need no internal anticommutation. Suppose uniformly over u,v that

```math
\|R_uS_vR_u^\dagger S_v^\dagger-(-1)^{f(u,v)}I\|\le\eta.
```

A complete zero-clean native source for the family $`R_u`$ then supplies
the dirty indicator with error at most $`\eta\sqrt{2/\rho}`$. Only R and
its actual inverse are called in this extraction.

**Row assignment.** Let $`c_{ij}`$ be the commutation bit of
$`\Gamma_i,\Delta_j`$ and put $`p_u(i)=a_{ui}^2`$, $`q_v(j)=b_{vj}^2`$.
Each distribution sums to one by unitarity and Pauli orthogonality.
Right multiplication of the error by $`S_vR_u`$ gives the additive
error below. Distinct cross-product labels give the exact normalized
Hilbert--Schmidt expansion

```math
\|R_uS_v-(-1)^{f(u,v)}S_vR_u\|_{2,\mathrm{tr}}^2
=4\sum_{i,j:c_{ij}\ne f(u,v)}p_u(i)q_v(j)\le\eta^2.
```

For each i define $`h_i(v)=\sum_j q_v(j)c_{ij}`$ and
$`\ell_{iu}=n^{-1}\sum_v|h_i(v)-f(u,v)|`$. Averaging gives
$`\sum_i p_u(i)\ell_{iu}\le\eta^2/4`$. Assign i to a nearest row
d(i), breaking ties in a fixed order. If $`d(i)\ne u`$, the triangle
inequality gives $`\rho\le\ell_{iu}+\ell_{i,d(i)}\le2\ell_{iu}`$. Thus

```math
\sum_{i:d(i)\ne u}a_{ui}^2\le\frac{\eta^2}{2\rho}.
```

At zero error the probe supports are disjoint, and if there are
exactly m axes each probe uses one. The assignment is classical.
For an emitted algebraic source R and rational error promise, a
terminating compiler can also search all assignments for the mass
bound directly, without implementing the second probe.

**Native extraction.** Binary duality supplies a positive Pauli
$`D_s`$ pairing with each $`\Gamma_i`$ by $`[d(i)=s]`$. Apply the
$`D_s`$ in a fixed order, each controlled by an arbitrary output bit
$`Y_s`$, to make a Clifford $`C_Y`$. It negates $`\Gamma_i`$ by
$`(-1)^{Y_{d(i)}}`$. Pairwise anticommutation gives the Euclidean
operator norm of any real linear combination of these axes. Therefore

```math
\|C_YR_uC_Y^\dagger-(-1)^{Y_u}R_u\|
\le2\sqrt{\sum_{i:d(i)\ne u}a_{ui}^2}\le\eta\sqrt{2/\rho}.
```

Use $`C_YR_uC_Y^\dagger R_u^\dagger`$ between output Hadamards.
The bound is uniform in u,Y and includes arbitrary work and reference
inputs. The ideal action returns the carrier. Reusing (11), the two
R calls double T-count and depth and add at most $`10mw+2m`$ Cliffords
beyond their costs, with the same carrier and helper pool. Every
inverse is the actual native reverse. Uniform full error $`\epsilon`$
in R and its reverse adds at most $`2\epsilon`$ to the result.

The statement allows non-Pauli probes for one well-separated table.
Coincident cross-product labels may interfere, and a joint scalar
word may avoid separately synthesizing the row probe. Neither case
is included in this reduction to a complete selector.

<a id="sparse-majorana-selector"></a>

### 6.4. Bounded-support row probes can also tolerate collisions

Keep the first Pauli list and real unit coefficient vectors $`a_u`$
of §6.3, but allow arbitrary cross-product collisions and any complete
Hermitian involutions $`S_v`$. Suppose the prescribed rows are distinct
and the complete commutator error is at most eta. If each $`a_u`$ is
within Euclidean distance sigma of a real K-sparse unit vector $`b_u`$,
a paid native R gives an approximate complete indicator. At fixed K,
the error is $`O_K(\sqrt{\eta+\sigma}+\delta)`$ for fixed additional
frame precision delta. The overhead is constant native depth,
$`O_{K,\delta}(m)`$ T gates and $`O(m)`$ dirty wires, and
$`O_{K,\delta}((w+m)^2)`$ Cliffords, in addition to two R calls.
The comparison is useful when eta and sigma are sufficiently small at
fixed K. No native calls to $`S_v`$ are needed.

The [two-band concentration theorem](WHOLE_WORD_MAJORANA_LIMITS.md#two-physical-band-majorana-spread)
gives $`K=4`$ for exact transported Majoranas through two actual bands.
If the **Pauli image** comparison in that theorem has error $`\eta_P`$,
normalize the four largest coefficients. Their squared mass is at least
$`1-2\eta_P^2`$, so the Euclidean distance is at most $`2\eta_P`$.
The physical source error is separately charged in the echo.

**Orthogonality and mode conflicts.** Let $`H_v`$ be the real symmetric
contraction on the first Pauli span with matrix entries
$`\tau(\Gamma_i S_v\Gamma_jS_v)`$, where tau is normalized work trace.
It compresses conjugation by $`S_v`$. The commutator bound gives
$`(-1)^{f(u,v)}a_u^{\mathsf T}H_va_u\ge1-\eta^2/2`$. For two distinct
rows choose a column of opposite signs and put
$`E=(I+(-1)^{f(u,v)}H_v)/2`$. Their expectations of $`I-E`$ and E,
respectively, are at most $`\eta^2/4`$. Cauchy--Schwarz in those two
positive forms gives $`|a_u^{\mathsf T}a_{u'}|\le\eta`$. Thus the
K-sparse vectors have pair overlaps at most $`\alpha=\eta+2\sigma`$.

Retain only coefficients of $`b_u`$ of magnitude at least
$`\beta=\sqrt{2K\alpha}`$ and normalize to $`r_u`$. For alpha zero keep
each nonzero coefficient. The Euclidean change is at most
$`2K\sqrt\alpha`$. A fixed retained mode i belongs to only $`O_K(1)`$
rows. To see this, use the original supports before thresholding.
Any $`K+1`$ supports containing i and having pairwise the same
intersection have a common core containing i. The restricted vectors
have norms at least beta, and mutual overlaps at most alpha because
the petals are disjoint. Their normalized Gram is strictly diagonally
dominant, contradicting dimension at most K. At alpha zero the
restrictions are orthogonal. Identical original supports occur at
most K times by the same dimension argument on unit vectors. A family
of distinct d-element supports without $`K+1`$ sets of common pairwise
intersection has size at most $`d!K^d`$. A maximal disjoint family has
union of size at most dK meeting every set. Delete one element in a
subfamily that contains it and use induction, starting at d zero.
Sum over sizes up to K. The graph of intersecting retained supports
therefore has $`O_K(1)`$ degree and can be colored in $`O_K(1)`$ layers.

**The rounding frame and its native error.** Add two fresh independent
Majoranas $`\Lambda_u,\kappa_u`$ for each u. Binary duality gives a
Pauli anticommuting with every original axis. Tensor it with a fresh
Majorana list on m arbitrary qubits while extending old axes by
identity. The combined list is independent and pairwise anticommuting.
In coefficient space, rotate by pi in the plane of
$`(r_u-\Lambda_u)/\sqrt2,\kappa_u`$. This operation is special
orthogonal, touches at most $`K+2`$ modes, and maps $`r_u`$ to
$`\Lambda_u`$. Apply all these rotations by colors of the support graph.
For fixed u, compare the order with only its rotation retained. Before
its color the ideal comparison vector is $`r_u`$. Only $`O_K(1)`$
other planes have nonzero overlap with it, each of size
$`O_K(\sqrt\alpha)`$. Within its color the other supports are disjoint.
Afterward every remaining plane fixes $`\Lambda_u`$. The unitary
hybrid gives uniform coefficient error $`O_K(\sqrt\alpha)`$ for the
entire frame on $`a_u`$, including the initial truncations.

Lift each local frame to finitely many Givens rotations about the
even axes $`i\Gamma_i\Gamma_j`$ of its block. Approximate them by
native one-qubit words on two anticommuting even axes using a third
mode of the block. Each actual local word is even and fixes all
outside Majoranas exactly. In each slot of a color, Pauli axes of
disjoint blocks are independent and commute. An actual Clifford
tableau frame and its reverse put them on disjoint physical T targets
at quadratic Clifford cost. There are constantly many slots at fixed
K and delta. The conjugation error of a whole color has no factor
for its number of blocks. The local errors are Hermitian odd block
operators, which anticommute across blocks. Each has norm at most
twice delta times the Euclidean norm of its input block coefficients,
so the total norm is at most twice delta on a unit Majorana vector.
Telescoping compares the complete conjugated row probe to the fixed
$`\Lambda_u`$ with the claimed error, on arbitrary work and references.
Use the Clifford-dual echo of §6.1 with the actual inverse, returning
all added work in the ideal comparison. The frame occurs four times
and the original R twice. A full-operator R approximation adds at
most twice its error. Fixed input palettes are obtained offline.
For an emitted algebraic R, its Pauli coefficients are computable.
For an approximate R, projecting its actual coefficients onto the
first Pauli span and taking their largest K gives a sparse distance
of order sigma plus the source error to the ideal coefficient vector. Finite
search with rational slack handles thresholds, ties and rotation
precision. The construction places no bound on a row source of
unbounded Pauli support.

## 7. The complete R98 word-query interface follows conditionally

The reduction has enough Clifford allowance to cover all output lengths,
not just Section 5's one-output square split. Let d be nondecreasing
with $`d(p)\ge1`$. Assume a terminating classical compiler supplies,
for every positive p, a source (8) with $`m=2^p`$ independent known
probe labels and common forward/actual-inverse bounds

```math
T_M=O(m),\qquad G_M=O(m^2),\qquad
w+b_M=O(m),\qquad d_M=O(d(p)),                         \qquad(12)
```

with absolute constants and no initialized work. Section 6 gives an
indicator with linear T-count and dirty width, quadratic Clifford count,
and depth $`O(d(p))`$. For p zero, use the single Clifford X directly.
Its completed source calls may change their addresses internally.

**Conditional word-query consequence.** For every a-bit address,
$`Q=2^a`$ rows, q-bit table with $`q\ge1`$, and extra dirty
allocation $`B\ge C(a+2)`$, there is a terminating exact native
query compiler with

```math
T=O(\sqrt{Qq}+Qq/B),\qquad G=O(Qq),\qquad
D_T=O(d(a)+Qq/B^2),                                  \qquad(13)
```

using at most B arbitrary dirty qubits, no clean work, and complete
literal address/helper return. Thus (12) is sufficient for the full
[conditional R98 interface](QUERY_DEPTH_FRAME_TRANSFER.md#1-a-precise-query-hypothesis-and-conditional-theorem).
It is an additional source hypothesis, not a faster-source construction.

To prove (13), use the already paid
[R91 bilinear word query and allocation](PARALLEL_BILINEAR_WORD_QUERY.md#4-an-allocation-at-every-sufficient-dirty-width),
replacing only its indicators. Enlarge its absolute linear indicator
constant to include the new live carrier, helpers and indicator output.
The T-count and simultaneous-width proof is then unchanged. The only
new resource term is quadratic in the indicator lengths.

Write t for R91's power-of-two allocation proportional to B. In its
direct full-indicator branch, $`q\ge Q`$ and $`Q\le t`$, so
$`Q^2\le Qq`$. The new indicator Clifford cost fits immediately.
Otherwise its allocations are

```math
\begin{aligned}
J&=\mathrm{pow2floor}\min\{Q,\sqrt{Qq},t\},\qquad g=\min\{q,t\},\\
H&=\mathrm{pow2floor}\min\{Q/J,t/g\},\qquad K=Q/(HJ).
\end{aligned}
```

In every branch the additional Clifford cost is $`O(H^2+J^2)`$.
The power-of-two rounding is retained in these bounds:

| R91 allocation branch | Indicator Clifford allowance |
| --- | --- |
| $`t\ge\sqrt{Qq}`$ | $`J^2\le Qq`$ and $`H\lt2\sqrt{Q/q}`$, hence $`H^2+J^2\le5Qq`$ |
| $`t\lt\sqrt{Qq}`$ and $`q\le t`$ | $`J=t`$, $`H\le t/q`$, hence $`H^2+J^2\le2Qq`$ |
| $`q\gt t`$ and $`Q\gt t`$ | $`J=t`$, $`H=1`$ and $`t^2\lt Qq`$, hence $`H^2+J^2\le2Qq`$ |

The existing native bilinear/traversal Clifford count is already O(Qq).
Each of the two indicators is called only twice, outside all output
batches. Their four complete calls are sequential, so no parallel
interleaving on temporarily changed shared addresses is assumed.
The remaining traversal updates have bounded arity and contribute to
$`K\lceil q/g\rceil=O(1+Qq/B^2)`$. There is no further logarithmic
address-depth term in that schedule. Monotonicity bounds the shorter
indicator depths by d(a), and $`d(a)\ge1`$ absorbs the constant floor.
This proves all simultaneous resource bounds in (13), including the
actual inverse circuits and all non-power-of-two output lengths.

Universal fixed-family bilinear Pauli readout therefore still contains
the indicator task, while a faster independent-Pauli-probe family with
(12) would be enough for the entire word-query interface. Table-dependent
probe families, non-Pauli intermediate readout, and a fully fused native
word lie outside this reduction. No assertion is made that those scope
exits already supply a useful circuit. The first missing operation in
the present architecture remains the faster complete probe or indicator
itself, not its scalar commutator or its multi-output assembly.

### 7.1. A dense Walsh phase program does not supply the faster source

The quadratic Clifford allowance pays a natural parity network, but not
its phase operations. For $`p\ge1`$ and $`m=2^p`$, the exact integer
identity

```math
mY_x=\sum_{u,a\in\mathbb F_2^p}
       (-1)^{a\cdot u}(Y_u\mathbin\oplus a\cdot x)
```

holds for every address x and arbitrary output bank Y. Indeed,
$`(Y\mathbin\oplus b)-b=Y(-1)^b`$, and summing the binary characters
over a selects u equal to x; the subtracted b terms sum to zero.

Temporarily allow the **formal**, generally nonnative primitive
$`R(\theta)=\mathrm{diag}(1,e^{i\theta})`$. Enumerate a in cyclic
binary Gray order. At each vertex, apply
$`R((-1)^{a\cdot u}\pi/m)`$ to every wire holding
$`Y_u\mathbin\oplus a\cdot x`$. Between vertices, CNOT the changed
address bit into every Y wire, including the final edge back to zero.
The identity proves the literal complete action $`(-1)^{Y_x}`$,
with all computational coordinates returned and no helpers. The word
has $`m^2`$ formal rotations, $`m^2`$ CNOTs and m formal rotation
bands. Hadamards on Y at both ends add $`2m`$ Cliffords and turn this
into the complete indicator. Actual reversal negates every rotation
angle and reverses the CNOTs, with the same ledger. These are counts
and depths in the formal rotation alphabet, **not native T-depth**.

For $`p\ge3`$, the first individual phase
$`e^{i\pi/m}=\zeta_{2m}`$ lies outside $`\mathbb Q(\zeta_8)`$:
its cyclotomic degree is $`m\gt4`$. Every Clifford+T matrix entry
lies in that latter field, so even an irrelevant common scalar cannot
make the relative phase of this gate exact. Exactly returned arbitrary
helpers do not change the matrix-entry-ratio argument. Moreover, even
if the formal rotations were supplied, this schedule uses quadratic
non-Clifford count and m phase bands, exceeding the desired linear
count and sublogarithmic depth.

Resynthesis confined to CNOT/X/S/T parity programs cannot repair it.
Their mod-eight exponents are integer sums of affine parities and have
weighted degree at most three, regardless of Clifford count or dirty
width. Set all but one Y coordinate to zero and retain the remaining
coordinate as a variable: the indicator phase restricts to a
$`(p+1)`$-variable minterm sign. For $`p\ge3`$, a further restriction
gives a four-variable sign whose fourth finite difference is four
modulo eight, whereas every affine-parity phase has difference zero.
Returned dirty inputs may be fixed to zero in this argument.

The [exact fixture](../../tests/test_symplectic_module_query_barrier.py)
checks the emitted formal word, its actual inverse and ledger on every
physical input for $`p=1,2,3`$, together with the finite-difference
witness. This rejects this concrete Walsh/parity route; it does not
preclude joint synthesis using general Clifford/Hadamard interference.
The first missing operation would be such a complete native synthesis
with the simultaneous source budgets (12). The resource frontier is
unchanged.

## 8. Evidence and research consequence

The [exact fixtures](../../tests/test_symplectic_module_query_barrier.py)
check the free-module ranks and top coefficient in
mixed symplectic coordinates, a sharp binary carrier, the general
Clifford-support law on small matrices, and every physical column of a
native two-half query and its actual inverse. A wider binary fixture
exhibits a full-degree table on a carrier smaller than (3), together with
noncommuting half-address representations, preventing misuse of the bound.
The added native probe fixtures retain noncommuting dual labels, literal
address phases, asymmetric forward/inverse Clifford costs and complete
carrier return. An exact allocation regression covers all four R91
branches and the quadratic indicator Clifford allowance. The universal
independence and all-size conditional transfer are proved analytically.

The source compression question has a definite answer under (1): changing
the carrier basis or module cannot supply the missing R98 counts. A
constructive continuation must change the readout/source arrangement,
fuse the native word without separately realizing that source, or solve
the complete probe task in Section 7. Its conditional word-query assembly
is paid; the faster probe remains unconstructed. The unrestricted depth
question remains open.
