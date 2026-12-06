# A necessary intersection between the two middle T banks

[Six-layer lower bound and hard distribution](CHOI_SIX_LAYER_LOWER_BOUND.md) · [Current frontier](../../docs/OPEN_PROBLEM.md)

The subsequent [signed two-bank law](TWO_BANK_SIGNED_LAW.md#depth-floors)
excludes six layers for typical targets of this ensemble. The conditional
intersection and arbitrary-depth interior-count arguments below concern
the physical bank geometry.

A six-layer realization of a typical hard complex frame must make many
independent products of the Pauli axes of its third bank coincide with
products of the axes of its fourth bank. At middle T-count $`O(\sqrt N)`$,
the common span has dimension $`\Omega(\sqrt N/(n+1))`$, even with
arbitrarily many dirty qubits. A bound on the number of gates in the
four outside banks is unnecessary.

The projected-state representation, the product-magic rank-stability
lemma, and the common-image reconstruction below come from Sections 2 and 6
of the independent report *Testing five T layers against complex
binary-tree frames* (3 December 2026). Its square-root-width conclusion
follows here from a bound in terms of the active middle gates alone.

<a id="middle-bank-intersection"></a>

## 1. Statement and model

The [partition theorem](TWO_BANK_RELATION_COMPONENTS.md#middle-bank-partition-bound) constrains the distribution of these relations. The [stabilizer extent theorem](STABILIZER_TRANSITION_RECORDS.md#middle-stabilizer-extent) constrains the central state even when its relation matroid is connected.

Use the R106 distribution on $`N=2^n`$ dimensional complete frames.
The first $`n-4`$ tree levels are identities. In each of the
$`N/16`$ remaining blocks, the fifteen rotation angles are independent
uniform elements of $`2\pi\mathbb Z/1024`$ modulo $`2\pi`$.
The sixteen row phases are independent uniform fourth roots of unity.
All blocks are independent. A circuit on the system, $`b`$ arbitrary
dirty qubits and one clean qubit implements $`W`$ when

```math
\|VJ-J(W\otimes I_b)\|_{\rm op}\le 1/64,
\qquad J|\Psi\rangle=|\Psi\rangle|0\rangle .
```

This is the complete operator contract, including dirty inputs entangled
with a reference, clean return, leakage and the prescribed scalar phase.

Pad a circuit of at most six native T layers to six banks of transversal
T or T-dagger gates, with Clifford interlayers. Write its two middle
banks and their intervening Clifford as $`D_2 C D_1`$, in chronological
order $`D_1,C,D_2`$. On the output side of $`C`$, let $`P`$ be the
binary span of the active Pauli Z axes of $`D_2`$. Let $`Q`$ be the
span of the active Z axes of $`D_1`$ transported through $`C`$.
Each bank separately has independent labels. Define

```math
a=\dim P+\dim Q,\qquad r=\dim(P\cap Q).
```

Thus $`a`$ counts native T and T-dagger occurrences in the two middle
banks together. These parameters refer to the specified presentation of
the circuit.

**Theorem R107 (middle-bank intersection).** For every fixed $`K\gt 0`$ there
are $`c_K\gt 0`$, $`c\gt 0`$ and $`n_0(K)`$ such that, for
$`n\ge n_0(K)`$, with probability at least $`1-e^{-cN}`$ over the
frame, every six-bank realization with $`a\le K\sqrt N`$ satisfies

```math
r\ge c_K\,\frac{\sqrt N}{n+1}.
```

The event quantifies simultaneously over every finite dirty width,
every middle Clifford, and all target-dependent gate and layout choices.
For total physical width $`q\le K'\sqrt N`$, one has $`a\le2q`$.
For total T-count at most $`K'\sqrt N`$, one has $`a\le K'\sqrt N`$.
Both scenarios are covered.

<a id="coincident-axes"></a>

**Removing individual coincidences.** A binary axis occurring as a single
gate in both lists commutes with every axis in both lists. Move the two
gates together in $`D_2(CD_1C^\dagger)C`$. Their product is a Clifford,
including its scalar. Indeed, if $`T_A`$ gives the eigenvalues
$`1,\omega`$ on the positive and negative eigenspaces of Hermitian A,
then $`T_{-A}=\omega T_A^\dagger`$ and $`T_A^2=S_A`$, with
$`\omega=e^{i\pi/4}`$. This covers both signs of the transported axis
and both dagger choices. Absorb the product into the exterior Clifford
and keep the remaining native middle gates and the same $`C`$.
The theorem therefore applies also to the intersection computed after
all such individual pairs have been removed. The remaining intersection
can involve products of several distinct axes. If $`m`$ pairs are
removed, their common label span has dimension $`m`$ and is disjoint
from each bank's remaining span. Within $`P\cap Q`$, restricting both
sides to the remaining spans imposes at most $`2m`$ conditions, and
the common removed span accounts for at least $`m`$ lost dimensions.
Consequently

```math
r-2m\le r_{\rm rem}\le r-m .
```

For instance, the lists $`(Z_1,Z_2)`$ and $`(Z_1,Z_1Z_2)`$ have
$`r=2`$. Removing the common $`Z_1`$ leaves $`r_{\rm rem}=0`$.
The count condition and lower bound can be applied directly to the
remaining counts $`a-2m`$ and $`r_{\rm rem}`$.

## 2. The central Choi state is projected product magic

Let $`|C\rangle=(C\otimes I)|\Phi_q\rangle`$, with the maximally
entangled ket normalized. The central Choi ket is
$`(D_2\otimes D_1^T)|C\rangle`$. The stabilizer ket
$`|C\rangle`$ has constant amplitude magnitude on an affine binary
support, with a Clifford quadratic phase on that support. To see the
normal form, its diagonal stabilizers specify affine parity checks.
The remaining stabilizers translate all points in the support
transitively, and their Pauli signs prescribe linear phase ratios.
In independent support coordinates the resulting phase is a product
of powers of i on individual bits and quadratic signs.

Projection of the affine support to the $`a`$ active coordinates has
codimension $`r`$. A parity relation on these coordinates is a
diagonal Pauli that fixes $`|C\rangle`$ up to sign. By the
maximally entangled state identity, its output and input Pauli labels
agree after transport through $`C`$. Each side has an independent
list of active axes, so choosing such a relation is equivalent to
choosing its common label in $`P\cap Q`$.

Temporarily use one active wire per active coordinate, in the original
computational basis. The product of equatorial states $`T^{\pm1}|+\rangle`$
has uniform computational probabilities. A projector onto the
$`r`$ signed diagonal relations accepts it with probability $`2^{-r}`$.
The normalized projection has exactly the desired transversal
T phases on the affine active support. Extend coordinates for that
support by coordinates for the kernel of projection from the full
support. These extra coordinates are independent uniform bits.
An affine reversible encoding, with plus and zero stabilizer inputs,
identifies the resulting support with the full Choi support. Its
quadratic phase extends from independent support coordinates to a fixed
diagonal Clifford after a binary change of basis. This gives the
central Choi ket up to a fixed Clifford and a common scalar. The scalar
drops from every expectation.

A single-site Clifford maps each equatorial magic ket to
$`h=\cos(\pi/8)|0\rangle+\sin(\pi/8)|1\rangle`$, up to phase.
Absorb these Cliffords and the spectator preparations into the fixed
encoding. Transporting the tests by the encoding gives the test state

```math
|\zeta\rangle=2^{r/2}\Pi|\xi\rangle,\qquad
|\xi\rangle=|h\rangle^{\otimes a}|0^s\rangle ,
\qquad a+s=2q.
```

Here $`\Pi`$ acts only on the active qubits and consists of $`r`$
independent commuting signed Pauli checks. Its acceptance is still
$`2^{-r}`$. Kernel coordinates fit into the $`s`$ spectators since
the dimension of the kernel is at most the number of inactive physical
coordinates.

By the endpoint reduction in R106, the first and last T banks admit a
commuting joint Pauli measurement on the physical Choi state. Compressing
it to the copied-prefix, dirty-Bell and clean-zero code supplies a complete
oriented logical stabilizer basis on $`\ell=n+4`$ qubits. For each
logical moment the first and last banks commute past the test and cancel.
The two adjacent banks conjugate its Pauli factors to signed Cliffords.
Only the central ket changes from the five-layer calculation. Its probe
is an exact representation $`y\mapsto G_y`$ of $`\mathbb F_2^\ell`$,
with symplectic action $`T_y=I+A_y`$, where $`A_y`$ is linear in y.
Indeed each active X bit in a test activates a fixed transvection under
conjugation by a T bank. Fixed changes of Clifford frame preserve this
property. Input transposition reverses commuting products and inverts
their involutory symplectic maps. The selection of an oriented logical
generator basis costs $`O(\ell^2)`$ bits. See
[R106, endpoint statistics](CHOI_SIX_LAYER_LOWER_BOUND.md#endpoint-statistics).

Given $`0\lt\eta\le1`$, call y significant when its tested moment has
absolute value at least $`\eta`$. Write the projector as the signed
stabilizer average over its group $`\mathcal P`$, including signs.
For significant y,

```math
\eta\le
\left|2^{-r}\sum_{U,V\in\mathcal P}
 \langle\xi|U G_y V|\xi\rangle\right|
\le 2^r \max_{U,V\in\mathcal P}
 |\langle\xi|U G_y V|\xi\rangle| .
```

Thus some Pauli dressing has product-state overlap at least
$`\eta'=2^{-r}\eta`$. Only the threshold changes. Both dressings
act solely on the active qubits and preserve the probe's binary
symplectic map. Put $`t=1+\log_2(1/\eta')`$.

<a id="rank-stability"></a>

## 3. Product overlap forces closeness in binary rank

We need a stronger structural statement than the six-subspace counting
estimate used in R106. If a k-qubit Clifford with symplectic matrix S
sends $`h^{\otimes k}`$ to a ket of overlap at least $`\eta'`$ with
a product ket, then

```math
\mathrm{rank}(S-U)=O(t)
```

for some site permutation composed with single-site symplectic maps U.
All ranks in this section are over $`\mathbb F_2`$, and the constants
are absolute. For $`k=0`$ the statement is immediate.

Let $`V_A`$ be the label space on a set A of sites, $`E_A`$ its
coordinate projector and J the standard symplectic matrix. Independently
sample one X or Z axis on each site with equal probability, giving the
product Lagrangian L. A uniform label in L has the Pauli characteristic
law of $`h^{\otimes k}`$. On one site the probabilities of I, X, Z, Y
are $`1/2,1/4,1/4,0`$. If $`\rho_A`$ is the Clifford output reduced
to A, Pauli orthogonality gives

```math
\mathrm{Tr}(\rho_A^2)
=\mathbb E_L\,2^{\dim(SL\cap V_A)-|A|}
\ge(\eta')^4 .
```

The largest Schmidt coefficient across this cut is at least the product
overlap. On L the form $`K_A=S^TJ E_A S`$ has rank
$`2(|A|-\dim(SL\cap V_A))`$. Indeed the orthogonal complement in
$`V_A`$ of the projection of $`SL`$ to $`V_A`$ is $`SL\cap V_A`$,
and this intersection is the radical of the projected form. The purity
bound thus gives probability at least $`(\eta')^4/2`$ that the rank
restricted to L is $`O(t)`$. For example, discard the terms in the
expectation smaller than $`(\eta')^4/2`$.

Take a submatrix of $`K_A`$ with disjoint row and column site sets
and rank R. Select independent rows and keep at most one per site,
retaining at least $`R/2`$. Select independent pivot columns and
again keep one per site, then restrict to matching pivot rows. This
gives an invertible minor of size $`u\ge R/4`$ with all its sites
distinct. The random choice of axes selects a binomial
$`\mathrm{Bin}(u,1/2)`$ number of its rows. Conditional on these
rows, pick equally many independent column pivots. Their sites are
disjoint from the rows, so the number of selected pivots has the
conditional binomial law with success probability $`1/2`$. The
restricted rank therefore dominates $`\mathrm{Bin}(u,1/4)`$.
Its lower-tail estimate contradicts the preceding good probability if
$`R\gt Ct`$ for a sufficiently large absolute C. The same disjoint-site
rank bound holds for $`M_A=S^{-1}E_A S`$, as $`K_A=J M_A`$ and J
only exchanges the two coordinates of each site.

Here is the required matrix completion argument. In a binary matrix
whose disjoint-site ranks are bounded, choose a largest invertible
minor on disjoint row and column site sets, of size u. It meets at
most $`2u`$ sites. For outside indices i,j on different sites,
adjoining that row and column cannot give an invertible larger minor.
The entry therefore equals the rank-u Schur-complement prediction
from the chosen rows and columns. Choose the subtracted diagonal
two-by-two blocks on every outside site so the residual agrees there
also with this prediction. The outside residual has rank at most u.
Restoring the rows and columns of the incident sites adds at most
$`8u`$ ranks. This argument includes the empty minor.

Apply completion to $`M_A`$. It differs from a block diagonal $`B`$
by rank $`O(t)`$. It is idempotent and symplectically self-adjoint.
The ranks of $`B^2-B`$ and of the self-adjointness defect of B are
$`O(t)`$, by the rank triangle inequality and submultiplicativity.
Only $`O(t)`$ two-by-two blocks can violate these identities.
A self-adjoint idempotent on a symplectic plane has nondegenerate
image, hence is zero or identity. Replacing the exceptional blocks
gives a set $`\varphi(A)`$ with
$`\mathrm{rank}(M_A-E_{\varphi(A)})=O(t)`$, uniformly over A.

The maps $`A\mapsto M_A`$ preserve binary addition, intersection
and rank $`2|A|`$. Rank distance between two coordinate projectors
is twice the Hamming distance between their sets. Thus $`\varphi`$
preserves XOR, intersection and cardinality to uniform Hamming or
absolute error $`u_0=O(t)`$. To turn this into a single site
permutation, for each output bit let f be its sign function, with
additive-test failure probability e over independent uniform inputs.
Normalized Fourier coefficients obey

```math
1-2e=\sum_\alpha\widehat f(\alpha)^3
\le\max_\alpha\widehat f(\alpha),
\qquad \sum_\alpha\widehat f(\alpha)^2=1.
```

The bit differs from a linear bit on a fraction at most e. Sum over
bits to find a linear map within mean Hamming error $`u_0`$.
Splitting any fixed input as the sum of two uniform translates gives
uniform error at most $`3u_0`$. The resulting linear map therefore
also preserves intersection to uniform error $`O(t)`$. Any linear
output bit depending on at least two inputs fails the intersection
identity with probability at least $`1/4`$ on independent uniform
inputs. Its defect is a nonzero bilinear form. At least half of first
inputs leave a nonzero linear function of the second, which is one
with probability one half. Summing the failures gives at most $`O(t)`$
such output rows. Cardinality at the all-ones input bounds the number
of zero rows by $`O(t)`$. All other rows select just one input. Apply
cardinality preservation to the set of unselected inputs. Only the
$`O(t)`$ exceptional rows can see it, so there are $`O(t)`$ missing
inputs. Repair repeated and exceptional rows by those missing inputs.
The resulting permutation agrees with $`\varphi`$ to uniform Hamming
error $`O(t)`$.

Compose S with the corresponding site permutation so that conjugating
each $`E_A`$ changes it by rank $`O(t)`$. Thus every commutator
$`S E_A-E_A S`$ has rank $`O(t)`$. Any submatrix of S on disjoint
row and column site sets lies across such a cut and has this same
rank bound. Matrix completion again makes S block diagonal up to rank
$`O(t)`$. Since S is invertible, the sum of the nullities of its
approximating blocks is $`O(t)`$. Replace the singular blocks by
identities at total rank cost $`O(t)`$. Every invertible two-by-two
matrix over $`\mathbb F_2`$ is symplectic. Undoing the site permutation
proves the structural statement.

<a id="common-image"></a>

## 4. One record for the signed probe generators

Select a basis $`y_1,\ldots,y_v`$ from the significant indices for
their span H, with $`v\le\ell`$. Moments outside H will be
reconstructed as zero. Let $`S_0`$ be the pure spectator Z label space.
For each selected generator $`F_i=G_{y_i}`$ define its spectator defect

```math
d_i=\mathrm{codim}_{S_0}(S_0\cap T_i^{-1}S_0),
\qquad T_i=T_{y_i}.
```

We first show $`d_i=O(t)`$. Take the active Pauli dressing of
$`F_i`$ having product overlap at least $`\eta'`$. Its squared
overlap is bounded by the probability of passing the pulled-back
output spectator Z checks on $`|\xi\rangle`$. Suppose the image of
these checks on spectator X has dimension e. Only fraction $`2^{-e}`$
of the signed projector sum can contribute. In the zero-syndrome
subgroup, quotienting by the pure spectator Z checks leaves
$`f=d_i-e`$ independent commuting active Paulis. To bound their
average modulus, select f independent binary coordinate pivots, then
one per occupied site, retaining at least $`f/2`$. On a uniform label
of this subgroup the retained bits are independent and uniform.
Each nonzero retained bit costs a factor at most $`1/\sqrt2`$ in the
absolute product-magic expectation. Hence

```math
(\eta')^2\le2^{-e}\left(\frac{1+1/\sqrt2}{2}\right)^{f/2}.
```

The bound depends only on the binary map, which is the same for the
original generator and its dressing.

### 4.1. Common and individual spectator checks

Intersect all $`S_0\cap T_i^{-1}S_0`$ to form $`S'`$.
Its codimension in $`S_0`$ is $`p=O(\ell t)`$. Linearity of
$`A_y`$ shows that $`S'`$ consists of the spectator Z labels
sent to spectator Z by *every* $`T_y`$ with $`y\in H`$. The group
law then gives invariance under each such map. Each selected
$`F_i`$ preserves the positive signs on $`S'`$ because both its
input and the bra in the significant overlap are supported on the
positive spectator code. A sign flip would give zero overlap.

A spectator CNOT coordinate change carries $`S'`$ to trailing Z
checks and fixes the zero ket. Restrict the selected generators to
the positive code and discard these trailing coordinates. Their
restrictions are exact signed Cliffords on $`a+p`$ qubits. Indeed
each induces an automorphism of the Pauli normalizer modulo the
deleted checks. Relative to a native lift of this automorphism the
remaining scalar is an eighth root. A nonzero native Clifford
matrix entry is an eighth root times $`2^{-j/2}`$ because its columns are
stabilizer kets, or equivalently one may evaluate a quadratic binary
Gauss sum for the entry. Restriction selects a submatrix and the
induced map is unitary, so comparison to a native lift fixes its
remaining phase. The change of spectator coordinates leaves the
active projector $`\Pi`$ fixed. Restriction preserves products,
the projected overlap and the product overlap of each dressing.

Write $`S_0`$ now for the remaining p spectator Z labels. The
individual defect of each reduced generator is still $`O(t)`$ by
the same overlap argument. To bound its active-to-active symplectic
block $`B_i`$, temporarily delete this generator's own invariant
subgroup $`S_0\cap T_i^{-1}S_0`$. It is invariant since
$`T_i^2=I`$, and its signs are positive by the same significance
argument. The spectator coordinate change and deletion leave $`B_i`$
unchanged. At most $`d_i=O(t)`$ spectators remain in this
individual calculation.

On $`a+d_i`$ sites take the zero-to-zero spectator block of the
dressed generator. It is a nonzero map of the form
$`K_i=\gamma C_i\Pi_i`$, with $`|\gamma|\le1`$, an active Clifford
$`C_i`$, and a stabilizer projector $`\Pi_i`$ with at most $`d_i`$
checks. To obtain this factorization, impose the pulled-back spectator
checks one at a time on the input code. A commuting check is
redundant, inconsistent, or a logical projector. An anticommuting
check replaces an old check by the new one, with a factor
$`1/\sqrt2`$ times a Clifford isometry on the old code. For example,
for old and new positive checks A,B that anticommute, the Clifford
$`(I+BA)/\sqrt2`$ equals $`(I+B)/\sqrt2`$ on the old code.
Transport successive logical projectors back to the input. They
cut nested stabilizer codes, with total codimension at most the
number of checks imposed. Completing symplectic bases gives the
active Clifford extension of the resulting code isometry.

Expanding $`\Pi_i`$ shows that some Pauli-dressed $`C_i`$ has
product-magic overlap at least $`\eta'`$. Section 3 bounds the
rank distance of its symplectic matrix $`S_{C_i}`$ from a site
permutation times single-site maps by $`O(t)`$. Active input labels
u whose image under the full generator has zero spectator X form
a subspace of codimension at most $`d_i`$. On this subspace
$`K_iP_u=\pm P_{B_i u}K_i`$. The identity implies $`P_u`$
preserves the input projector, and $`P_{B_i u}`$ agrees up to sign
with $`C_iP_uC_i^\dagger`$ on the output code. Their label
difference is an output stabilizer in a space of dimension at most
$`d_i`$. Thus $`\mathrm{rank}(B_i-S_{C_i})\le2d_i`$.
The active block of the original, commonly reduced generator is
therefore within rank $`O(t)`$ of a site permutation and local maps.
All individual deletions were used solely to prove this estimate.

### 4.2. Reconstructing the common reduced tableaus

Return to the common $`a+p`$ qubits. The symplectic maps of the
*original* generators satisfy $`T_i=I+A_i`$, where
$`A_i A_j=0`$ for all i,j by the group law and linearity.
Also $`A_i`$ is symplectically self-adjoint since $`T_i^{-1}=T_i`$.
Thus $`L=\sum_i\mathrm{im}\,A_i`$ is isotropic. Write each label
as $`(w,x,z)`$ for its active label and spectator X and Z bits.

The projection of L onto x is all of $`\mathbb F_2^p`$. Otherwise
a nonzero pure spectator Z would be orthogonal to L, hence fixed by
each $`T_i`$ by self-adjointness. Its lift before the common
deletion, still a pure spectator Z, would differ from its images
only by the deleted checks, making it a member of the already deleted
$`S'`$. This contradicts its nonzero quotient label. For each
standard basis vector $`e_j`$ choose $`(b_j,e_j,c_j)\in L`$.
Store the $`(b_j,c_j)`$ once. For every $`(w,x,z)\in L`$,
isotropy gives

```math
z_j=[w,b_j]+x\cdot c_j .
```

In particular $`L\cap S_0=0`$. Store each $`B_i`$ as a site
permutation, local maps and a rank-$`O(t)`$ correction by an
ordinary binary rank factorization. Store also the map $`A_i`$
on all spectator Z inputs. It has rank at most $`d_i`$ since it
maps its codimension-$`d_i`$ subgroup to $`L\cap S_0=0`$.
These data suffice. On an active input the active output is
$`(B_i-I)w`$. Pairing the input with the known images of spectator
Z gives every spectator X output by self-adjointness. The displayed
identity then supplies every spectator Z output. Knowing $`A_i`$
on active and spectator Z inputs similarly determines the active
and spectator X parts of the image of each remaining input by
pairing. The identity supplies the rest. Thus the common data
reconstruct every full $`T_i`$ in one coordinate system.

Store its $`2(a+p)`$ Pauli generator signs and three native scalar
bits to specify each exact $`F_i`$. On H, multiply the stored
generators in basis order and evaluate their signed moments on
the known $`2^{r/2}\Pi h^{\otimes a}|0^p\rangle`$. In particular
the Pauli dressings that witnessed significant product overlaps
need never be stored. The record uses the actual operators and the
projected state for these evaluations. Off H the true moment has
absolute value smaller than $`\eta`$, as required.

<a id="resource-tradeoff"></a>

## 5. Bit cost, rejection and the rank threshold

Put $`\eta=2^{-2\ell}`$, hence $`t=1+r+2\ell`$. Record the
$`r`$ active projector checks with signs using $`O(ar+r)`$ bits.
The once-recorded $`(b_j,c_j)`$ cost $`O((a+p)p)`$. The
per-generator costs include $`O(a\log(a+2))`$ for the site
permutation, $`O(a)`$ for the local maps, $`O(at)`$ for the
active correction, $`O((a+p)t)`$ for the low-rank spectator-Z
input map, and $`O(a+p+1)`$ for signs and phase. Include the
indices $`y_i`$, the oriented logical basis and all reduced
dimensions in the record. Self-delimiting dimension headers fit
in the bound below. The resulting bit cost is

```math
O\!\left((a+p)p+\ell(a+p)(t+\log(a+2))+ar+\ell^2\right),
\qquad p=O(\ell t).
```

One may use the sharper permutation contribution
$`O(\ell a\log(a+2))`$ in this display. The decoder needs no
header for the physical width. All the moments can be evaluated
from $`a,p,\ell`$, the signed data and the active checks.
The bit cost counts possible outcome laws, with unrestricted
classical decoding time.

In particular the sharper permutation contribution and the bound
on p give the following width-independent expression, writing
$`s_n=n+1`$,

```math
B\le C\left(
a s_n\{s_n+r+\log(a+2)\}
+s_n^2(s_n+r)^2+ar+s_n^2
\right)
```

for an absolute C (increasing it for bounded n). Every law admits
a reconstruction with moment error at most $`\eta`$. Walsh inversion
and Cauchy-Schwarz bound the half-l1 error by
$`2^{\ell/2}\eta/2`$. Pick one actual law per occupied record to
obtain genuine probability vectors of radius at most
$`2^{\ell/2}\eta`$, which tends to zero. Distinct physical widths
yielding the same record are covered by the same representative.

R106 proves that for any *fixed* oriented logical stabilizer basis
and any fixed predicted law, the probability of realizing a random
frame with a sufficiently close physical outcome law is at most
$`e^{-\gamma N}`$ for a uniform $`\gamma\gt0`$ and sufficiently large
n. Its rejection proof quantifies over physical circuit lifts. In the
full physical Choi state the input-clean-zero branch has weight one
half, with the other branch unrestricted. In the small prefix-rank
case it compresses the isometry error to each prefix and uses the
normalized dirty partial trace, whose operator norm is contractive.
Both steps apply for every finite number of dirty qubits.
The rejection constant and the allowed eventual radius are independent
of that number. The exact four-bit certificate enters only through this
R106 rejection statement. See
[R106, random-block rejection](CHOI_SIX_LAYER_LOWER_BOUND.md#random-block-rejection).

For $`a\le K\sqrt N`$ and $`r\le\delta\sqrt N/s_n`$, the bit bound is

```math
B\le C'(K\delta+\delta^2)N+o_K(N)
```

uniformly in these parameters, for fixed $`0\lt\delta\le1`$.
Indeed $`a s_n(s_n+\log(a+2))=O_K(\sqrt N\,s_n^2)=o(N)`$,
$`a s_n r\le K\delta N`$, and the only quadratic contribution
of order N is $`s_n^2r^2\le\delta^2 N`$. Variable-length binary
records of length at most B number less than $`2^{B+1}`$.
Choose $`\delta=\delta(K)\gt0`$ small enough that the leading exponent
times $`\log 2`$ is below $`\gamma/2`$. A union bound now gives
probability at most $`e^{-cN}`$ that *any* forbidden presentation
succeeds. This proves the theorem, with its constants uniform over
all finite dirty widths.

The same reasoning gives a resource tradeoff before imposing any cap
on a. With probability $`1-e^{-\Omega(N)}`$, every successful
six-bank presentation has the right-hand side of the width-independent
bit bound at least a fixed positive multiple of N. This follows by
taking the union over all records below that universal length threshold.
Coincident-axis cancellation gives the same assertion with the
remaining central counts and spans. The conclusion places a necessary
condition on the geometry of the two middle banks. Its allowed ranks
still include the case that both central spans have dimension
proportional to $`\sqrt N`$.

<a id="interior-t-count"></a>

## 6. Interior T-count at arbitrary depth

Keep the two outermost T banks at each end and allow any finite circuit
between them, including all Clifford interlayers. Empty banks are allowed,
so a shorter circuit can be padded to this form. Write $`m`$ for the number
of T and T-dagger gates strictly in the middle. The four exterior banks
may have arbitrary sizes.

Move all middle Clifford gates to the output end of the middle circuit,
conjugating each middle T axis into a signed Pauli along the way. Absorb
the resulting terminal Clifford into the test frame. Let $`k`$ be the
binary rank of the list of m transported Pauli labels on the physical
qubits. Both parameters refer to the given presentation. Then
$`k\le m`$.

**Interior-count theorem.** There are absolute $`c,c'\gt0`$ such that,
for all sufficiently large n, with probability at least
$`1-e^{-c'N}`$ over the same R106 frame, every successful presentation
of this form at any finite dirty width satisfies

```math
m(k+1)+(n+1)^2(k+n+1)^2\ge cN .
```

In particular every such presentation needs
$`m=\Omega(\sqrt N/(n+1))`$ interior T gates, regardless of the
outside T-count. If $`m\le K\sqrt N`$ for fixed K, it also needs
$`k=\Omega_K(\sqrt N/(n+1))`$ independent interior Pauli labels.
These are counts of gates and directions, either of which can be large
within a single parallel bank.

### 6.1. A short description of the active middle state

Before applying the transported Pauli rotations on the output half
of the normalized Bell state, its binary stabilizer Lagrangian S has
dimension $`2q`$ in the Pauli space of the two Choi halves. Its
intersection with the output-only label space is zero. Indeed the input
label of a Bell check determines its output label. Since
$`S^\perp=S`$, the syndrome map $`u\mapsto ([u,z])_{z\in S}`$
on one-sided Pauli labels is injective. Its rank on the middle axes
is k. Dually, precisely $`2q-k`$ independent original Bell checks
commute with every middle rotation. Let $`S_{\rm fix}`$ be their
signed positive group. The entire middle Choi evolution stays in
their common eigenspace.

Extend a basis of $`S_{\rm fix}`$ to a signed basis of the original
Bell stabilizer and then to a full symplectic basis. A Clifford change
of coordinates takes $`S_{\rm fix}`$ to trailing positive Z checks
and the original Bell ket to the all-zero ket, up to scalar. Every
transported rotation axis has only identity or Z on the trailing
qubits, since it commutes with those checks. Restricting to their
positive code removes those trailing factors. The resulting middle
state is therefore, up to the fixed encoding and a common scalar,

```math
|\psi_k\rangle|0^{\,2q-k}\rangle ,
```

where $`|\psi_k\rangle`$ is prepared from $`|0^k\rangle`$ by m
ordered signed Pauli T or T-dagger rotations on k qubits. The list
of active binary labels, Hermitian signs and dagger choices uses
$`O(m(k+1))`$ bits. It specifies the residual ket up to its common
phase, including when a restricted axis acts as a scalar. Every
expectation is therefore determined exactly. The Clifford change is
absorbed into the probes.
Neither its tableau nor the size of the discarded physical register
is needed to describe an outcome law. The full implementation retains
the prescribed literal phase in its operator contract.

### 6.2. Counting the probes on an arbitrary residual ket

The exterior banks and their neighboring probes give exactly the
signed representation of Section 2, independently of how the middle
was prepared. Set $`\ell=n+4`$ and $`\eta=2^{-2\ell}`$. For a
significant generator on $`|\psi_k\rangle|0^s\rangle`$, let e
be the rank of the spectator X syndromes of the pulled-back spectator
Z checks. At most the fraction $`2^{-e}`$ of the signed projector
sum can contribute, and the modulus of each surviving expectation
is at most one. Its test probability bounds the squared significant
overlap from above. Hence $`\eta^2\le2^{-e}`$.

After quotienting the zero-syndrome subgroup by its pure spectator
Z intersection, the active labels form an isotropic space because the
spectator restrictions of these commuting checks are all Z. Its
dimension f is at most k for any active ket. As in Section 4, the
spectator defect is thus at most

```math
D=k+2\log_2(1/\eta),\qquad e+f\le D.
```

Intersect the corresponding spectator conditions for the selected
$`v\le\ell`$ significant generators. The signed common subgroup
is invariant, and after restriction only $`p\le\ell D`$ spectator
qubits remain. The individual defects there are again at most D
by the same test on the reduced state. Section 4.2 reconstructs
all the generators in one coordinate system using the isotropic
space $`\sum_i\mathrm{im}\,A_i`$. Here each active-to-active
block can be recorded as its full $`2k`$ by $`2k`$ binary matrix.
For each generator the spectator-Z input map has rank at most D,
so its factorization costs $`O((k+p)D)`$. The common data for the
spectator Z outputs cost $`O((k+p)p)`$ once. Including the basis
indices, orientations, dimensions, signs and scalar phases gives
a probe record of length

```math
O\!\left((k+p)p+\ell\{k^2+(k+p)(D+1)\}+\ell^2\right)
=O\!\left((n+1)^2(k+n+1)^2\right).
```

The decoder uses the saved active preparation and these signed
generators to compute each moment on H exactly and sets moments
off H to zero. As in Section 5, the resulting probability radius
tends to zero. The dimension and list-length headers, including m,
fit in the stated total record length even for $`k=0`$ or $`m=0`$.
There is no dependence on the number of internal banks beyond the
ordered rotation list.

Adding the active and probe records bounds the length by an absolute
constant times the left-hand side of the theorem. R106 rejects each
fixed short record with probability of acceptance at most
$`e^{-\gamma N}`$. A union over all binary records shorter than
a sufficiently small absolute multiple of N proves the simultaneous
claim, including all finite dirty widths and middle depths.

Finally, if $`m\le\delta\sqrt N/(n+1)`$ then $`k\le m`$ makes the
left-hand side at most $`O(\delta^2 N)+o(N)`$ for fixed
$`0\lt\delta\le1`$. If instead $`m\le K\sqrt N`$ and
$`k\le\delta\sqrt N/(n+1)`$, the first term is
$`O_K(\delta N/(n+1)+\sqrt N)=o_K(N)`$ and the second again
has leading order at most $`O(\delta^2 N)`$. Choosing sufficiently
small fixed $`\delta`$ proves both consequences.
