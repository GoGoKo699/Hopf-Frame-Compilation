# Short descriptions of stabilizer transition amplitudes

[Endpoint probes and random-block rejection](CHOI_SIX_LAYER_LOWER_BOUND.md#endpoint-statistics) · [Two-bank relation components](TWO_BANK_RELATION_COMPONENTS.md) · [Current frontier](../../docs/OPEN_PROBLEM.md)

An R106 endpoint measurement commutes through the outermost native T
bank at each end. Conjugating its Pauli factors through the adjacent
banks gives commuting Clifford probes on the Choi state of the
remaining circuit. A transition between two stabilizer states has
a short description for these tests, uniformly in the physical width.
The statement applies at any depth for which this removal is made.
All states and projections used below describe the measurement
mathematically. The compiler keeps its original clean and dirty allocation.

<a id="stabilizer-pair"></a>

## 1. A pair of stabilizer states

Suppose $`y\mapsto G_y`$ is an exact representation of
$`\mathbb F_2^\ell`$ by native Cliffords on any finite number M of
qubits. Its binary symplectic maps have the form $`T_y=I+A_y`$,
with $`A_y`$ linear in y. These are the
[endpoint hypotheses in R106](CHOI_SIX_LAYER_LOWER_BOUND.md#endpoint-statistics).
For normalized stabilizer kets a and b, consider the complex amplitudes

```math
f(y)=\langle a|G_y|b\rangle.
```

**Transition lemma.** For $`0\lt\eta\le1`$ and
$`t=1+\lceil\log_2(1/\eta)\rceil`$, the full table has a description of

```math
O\!\left((\ell+1)^3t^2\right)
```

bits with entrywise complex error at most eta, uniformly in M. With
canonical stabilizer kets, the decoder recovers every stored amplitude
exactly. For $`\ell=n+4`$ and $`\log_2(1/\eta)=O(n+1)`$ the cost
is $`O((n+1)^5)`$ bits for one ordered pair.

### Choose a significant transition

Call y significant if $`|f(y)|\ge\eta`$. A one-bit flag suffices if
the significant set is empty. Otherwise record one significant
$`y_0`$ and set $`|b'\rangle=G_{y_0}|b\rangle`$. Translation gives

```math
f(y_0+x)=\langle a|G_x|b'\rangle.
```

For a stabilizer state v, write $`L_v`$ for the binary space of its
Pauli stabilizers, retaining the actual signs whenever using them as
checks. The squared overlap of two stabilizer states is zero if their
signs disagree on the intersection. Otherwise it is
$`2^{\dim(L_v\cap L_w)-M}`$. This follows by expanding the two density
matrices as uniform signed Pauli sums and taking their trace.

The nonzero anchor overlap gives a common signed check space
$`S_0=L_a\cap L_{b'}`$ of dimension $`M-k`$, with
$`k\le2\log_2(1/\eta)`$. For each translated significant x, the same
formula gives

```math
d_x=M-\dim(L_{b'}\cap T_x^{-1}L_a)\le2\log_2(1/\eta).
```

Intersecting $`L_{b'}`$ with $`T_x^{-1}L_a`$ costs at most $`d_x`$
dimensions on $`S_0\subseteq L_{b'}`$. Replacing the target $`L_a`$
by its codimension-k subspace $`S_0`$ costs at most k more. Consequently

```math
\mathrm{codim}_{S_0}(S_0\cap T_x^{-1}S_0)\le d_x+k.
```

### Delete checks shared by all significant generators

Let H be the span of the translated significant indices. Choose its
basis $`x_1,\ldots,x_v`$ from those indices, with $`v\le\ell`$.
Inside $`S_0`$ retain the checks

```math
S'=\{z\in S_0:T_{x_i}z\in S_0\text{ for all }i\}.
```

The preceding inequality gives $`\dim S'\ge M-k-O(\ell t)`$.
Linearity of $`A_x`$ gives $`T_xS'\subseteq S_0`$ for all
$`x\in H`$. For $`x,x'\in H`$ the identity
$`T_{x'}T_x=T_{x'+x}`$ then gives $`T_x S'=S'`$.
The selected generators preserve its signed checks as well. For
$`z\in S'`$, the positive check with label z fixes b'. Conjugating
this check by $`G_{x_i}`$ gives a check of $`G_{x_i}|b'\rangle`$
whose label lies in $`S'\subseteq L_a`$. A sign opposite to the
corresponding check of a would make the transition amplitude zero.
Each chosen transition is significant, so the signs agree. Products
give sign preservation throughout H.

Use a single Clifford change of coordinates to send the signed checks
of $`S'`$ to trailing positive Z checks. Both kets occupy this code,
and every selected generator preserves it. Delete those trailing zero
qubits. The reduced kets are stabilizer states on
$`m=M-\dim S'=O((\ell+1)t)`$ qubits. Each restricted generator is
a Clifford on these m qubits because its conjugation acts on the Pauli
normalizer modulo the checks. Restriction preserves its products exactly.
Its phase relative to a canonical native lift is an eighth root of unity.
Indeed, restriction selects a submatrix, and each nonzero entry of a
native Clifford is a positive power of $`1/\sqrt2`$ times an eighth
root, allowing exponent zero. Comparing a nonzero entry to a canonical
lift fixes the scalar.

### Decode the complex amplitude

Store $`y_0`$, the basis of H, the reduced stabilizer generators with
their signs for both kets, and the full signed Clifford tableau and
scalar for each reduced $`G_{x_i}`$. Fix the phase of a canonical
stabilizer ket by taking its first nonzero computational amplitude
positive. Native Clifford preparations and the common coordinate change
give eighth-root phases relative to those canonical reduced kets.
Record their **relative** phase in three bits. This preserves interference
between different ordered pairs. For arbitrary initial ket phases,
round the one relative unit scalar to complex error at most eta,
using $`O(t)`$ bits. No coefficient multiplying that unit scalar
has modulus greater than one.

On $`y_0+H`$ the decoder applies the corresponding reduced Clifford
product between the two stored kets and restores their relative phase.
Off that coset the decoder returns zero, with error less than eta.
Each of the $`v\le\ell`$ reduced gates uses $`O(m^2+1)`$ bits,
the two reduced states use $`O(m^2+1)`$ bits, and the index basis
uses $`O(\ell^2+1)`$ bits. The decoder uses only reduced dimensions
and requires no physical coordinate labels or encoding of M. This proves
the claimed count.

<a id="common-image-transition-record"></a>

### Reuse the common image of the probe maps

The pair record can be shortened to $`O((\ell+1)^2t^2)`$ bits.
First choose stabilizer coordinates taking all of $`S_0`$ to spectator
Z checks and then send $`S'`$ to trailing checks by a spectator CNOT
change. After deleting $`S'`$, there are $`k=O(t)`$ active qubits and
$`p=\dim S_0-\dim S'=O(\ell t)`$ remaining spectators. Both reduced
kets have these p spectators in the zero state, so their active parts
and relative phase suffice. The spectator defect of a selected generator
is unchanged by the quotient. Indeed $`S'`$ lies in both $`S_0`$ and
$`T_{x_i}^{-1}S_0`$ and is invariant. The defect on the remaining
spectator labels is therefore at most $`d_{x_i}+k=O(t)`$.

Apply the [common isotropic image construction](TWO_BANK_INTERSECTION.md#common-image)
to this reduced group. Its tableau reconstruction uses the linear shear
and the individual spectator defects just proved. Store the common lifts
of the spectator X coordinates in the isotropic image once, in
$`O((k+p)p)`$ bits. For each selected generator store its active block
directly in $`O(k^2)`$ bits. Its difference from the identity on
spectator Z inputs has rank at most the individual defect, and a
rank factorization costs $`O((k+p)t)`$ bits. Self-adjointness and the
common image reconstruct the other rows and columns. The generator
signs and native phase fit this bound with an additional constant
when the reduced space is empty. Including the two active kets,
their relative phase and the index data gives

```math
O\!\left((k+p)p+(\ell+1)(k^2+(k+p+1)t)+\ell^2\right)
=O\!\left((\ell+1)^2t^2\right).
```

The saving comes from storing the common image once for all generators.
At the R106 tolerance $`\eta=2^{-2(n+4)}`$ this gives an
$`O((n+1)^4)`$ record for each ordered pair, still independent of M.

<a id="connected-central-example"></a>

## 2. A connected middle-bank example with two stabilizer branches

Take even $`q\ge4`$, let $`u=(1,\ldots,1)^T\in\mathbb F_2^q`$,
and set $`B=I+uu^T`$. Since $`u^Tu=0`$, the matrix B is an
involution. Define the CNOT circuit $`C_B|x\rangle=|Bx\rangle`$,
$`D=T^{\otimes q}`$, and the two-bank middle $`U=D^\dagger C_BD`$.

The central Clifford Choi support consists of $`(Bx,x)`$. The active
coordinate forms are $`e_1,\ldots,e_q`$ on the input and
$`b_j=e_j+u`$ on the output. The relation rank is q. Every output form
has weight $`q-1`$, so no input and output generators match. The binary
matroid of these forms is connected. Its fundamental circuit for
$`b_j`$ contains $`b_j`$ and all $`e_i`$ with $`i\ne j`$. The circuits
overlap and together contain every form.

Write $`X^u=\bigotimes_iX_i`$, $`Z^u=\bigotimes_iZ_i`$, and
$`\Pi_\pm=(I\pm Z^u)/2`$. The transformation B fixes even parity
strings and flips every bit of odd parity strings. Hence

```math
C_B=\Pi_+ + X^u\Pi_-
   =\tfrac12(I+Z^u+X^u-X^u Z^u).
```

Conjugating each Pauli in this expression by D gives a Clifford.
Grouping by parity gives an even shorter Choi expansion. With
$`\omega=e^{i\pi/4}`$ the computational phase on the graph $`(Bx,x)`$
is $`\omega^{|x|-|Bx|}`$. It equals one on even parity strings and
$`\omega^{-q}i^{|x|}`$ on odd parity strings. Each parity branch is
uniform on an affine binary support with a Clifford phase. The normalized
branch kets are orthogonal stabilizer states, with coefficient magnitudes
$`1/\sqrt2`$ in the full vector. Every endpoint moment is therefore a sum
of four ordered transition amplitudes with total absolute coefficient
two. Applying the common-image pair bound at tolerance $`\eta/2`$
gives entrywise error at most eta, using $`O((n+1)^4)`$ bits at the
R106 threshold $`\eta=2^{-2(n+4)}`$.
This example has a connected component of full relation rank at every
size while its endpoint laws admit a short description.

<a id="middle-stabilizer-extent"></a>

## 3. Stabilizer extent required in the remaining circuit

Put $`\ell=n+4`$ and $`N=2^n`$. Let $`\xi(z)`$ denote the **stabilizer extent** of a normalized pure state z, the minimum of $`(\sum_j|c_j|)^2`$ over its expansions into normalized stabilizer kets. The definition and sparsification estimate are due to [Bravyi et al., Definition 3 and Section 5.2](https://arxiv.org/pdf/1808.00128). Here the state being measured is the normalized physical Choi ket v of the circuit left between the two exterior banks on each side. The exterior banks give the probes of [R106, Section 5](CHOI_SIX_LAYER_LOWER_BOUND.md#endpoint-statistics) for any choice of this remaining unitary. Moving boundary Cliffords into the state preserves its extent.

**R107, extent bound.** There are absolute constants $`c,h_0,c'\gt0`$ such that, for all sufficiently large n, with probability at least $`1-\exp(-c'N)`$ over the R106 block ensemble, every successful implementation has the following property. For every normalized z within Euclidean distance $`h_0`$ of v, up to a global phase,

```math
\xi(z)\ \ge\ c\,\frac{\sqrt N}{(n+1)^2}.
```

The approximation of the complete frame uses one initialized qubit and operator error $`1/64`$. This conclusion allows arbitrary finite dirty width, arbitrary gate counts, and any number of T layers in the remaining circuit. One may pad by empty exterior banks to specify a cut. The Euclidean distance here measures the stability of the conclusion about v. The compiler is assessed using the original complete-operator error.

**Proof.** The two rejection arguments in [R106, Section 6](CHOI_SIX_LAYER_LOWER_BOUND.md#random-block-rejection) give an absolute radius $`\tau\gt0`$ and rejection exponent $`c_1\gt0`$. For a fixed oriented logical measurement basis and a fixed probability law, except with probability $`\exp(-c_1N)`$ no successful circuit with that basis can have its endpoint law within $`\tau`$ of the fixed law in total variation. Indeed the large-prefix-rank argument has slack $`0.02-1/128`$. In the small-rank argument a fixed positive fraction of cosets exhibits a fixed positive normalized excess, with both fractions uniform once the prefix-rank threshold is fixed. Take $`\tau`$ smaller than both margins. This is where accounting for the unrestricted input-clean-one branch enters the proof.

Fix an extent budget $`1\le B\le\sqrt N`$. Take a decomposition of z with coefficient sum $`L\le\sqrt B`$. To sparsify, sample a stabilizer ket with probability $`|c_j|/L`$ and give it the phase of $`c_j`$ and length L. Its expectation is z. The average of m independent samples has mean squared Euclidean error $`(L^2-1)/m`$. For a fixed positive $`h\le\min(1/32,\tau/32)`$, some average u with $`m=\lceil B/h^2\rceil`$ therefore satisfies $`\|u-z\|\le h`$. This uses $`O(B)`$ stabilizer terms with total coefficient magnitude at most $`\sqrt B`$. Repetitions may be retained. Take $`h_0=h`$ and align the phase of z with v.

Record the complex coefficients by rounding each real and imaginary part to multiples of $`2^{-4\ell}`$. This costs $`O(\ell)`$ bits per term, changes the coefficient vector in the one-norm by $`O(m2^{-4\ell})=o(1)`$, and gives a new ket w with $`\|w-v\|\le 2h+o(1)`$. Let $`P_j`$ be the projectors of the joint endpoint measurement. Applied to w they give nonnegative masses of total $`\|w\|^2`$, with half their total absolute difference from the true law bounded by

```math
\frac12\sum_j\left|\langle w|P_j|w\rangle-\langle v|P_j|v\rangle\right|
\le \frac12(\|w\|+1)\|w-v\|.
```

This follows by polarizing the difference and applying Cauchy--Schwarz to the orthogonal components. In particular the estimate does not grow with the outcome count.

For each ordered pair of the m terms use the [common-image transition record](#common-image-transition-record) at tolerance $`\eta=2^{-4\ell}`$. Combining the records with the rounded coefficients reconstructs each moment of w to error at most $`(\sqrt B+o(1))^2\eta`$. Inverting the Walsh transform costs at most $`2^{\ell/2}/2`$ in half the one-norm, by [R106, Section 2](CHOI_SIX_LAYER_LOWER_BOUND.md#2-binary-paulis-probabilities-and-descriptions). Its contribution to the outcome error tends to zero uniformly for $`B\le\sqrt N`$. The total record uses

```math
O\bigl(m^2(\ell+1)^4+m\ell+\ell^2\bigr)=O\bigl(B^2(n+1)^4\bigr)
```

bits, including the logical basis and the dimensions of each reduced pair. Each pair may use its own physical coordinate reduction. Its table is indexed by the same logical y and includes the complex relative phase, so all pair contributions can be summed in that common index. No physical-width field is needed.

For each occupied record and basis, choose one actual circuit law from that class. Two laws with the same record are within twice the preceding approximation error, hence within $`\tau`$ for all sufficiently large n. The classes and representatives are chosen from the entire circuit family before drawing the target. If $`B=c\sqrt N/(n+1)^2`$ with sufficiently small absolute c, the number of records times $`\exp(-c_1N)`$ tends to zero exponentially. All smaller extents fit the same budget. This proves the stated uniform event.

A single parallel bank can already contain many independent magic states. The extent estimate therefore constrains the state exposed at a proposed cut. Determining how many sequential banks are required to realize the necessary endpoint statistics is a further problem.
