# Pauli-axis overlap across time and robust decision bias

[Three-band bias theorem](ROBUST_DECISION_BIAS.md) ·
[Axis relations and components](AXIS_TRAJECTORY_BIAS.md) ·
[Decision interfaces](PRESCRIBED_SCALAR_TABLES.md)

A circuit with square-root T-count that decides a typical prescribed
table at constant bias needs a square-root-dimensional shared Pauli
span across some cut between its actual native bands. The count uses
the spans of the pulled-back axes, with its cut taken in the actual
chronological order. Address motion, Clifford interlayers, dirty width
and the number of bands are unrestricted. A separate conditioning
argument requires both dense anticommutation and a large pairing
rank across an actual temporal cut. The given width allows all
these quantities to be large, and R96 remains the general upper.

## 1. From a native word to an exact cut contraction

Fix m computational inputs and average over all other inputs. Write
$`b(x)`$ for the expectation of a fixed output Pauli at the fixed input
$`x\in\mathbb F_2^m`$ and maximally mixed remaining wires. Use
the normalized Hilbert–Schmidt inner product
$`\langle A,B\rangle=2^{-w}\mathrm{Tr}(A^\dagger B)`$ on the
$`w`$ physical qubits. Pull the actual Clifford walls towards the output
and absorb their product into the measured Pauli. This leaves
$`d`$ chronological bands in a common Pauli coordinate frame. Band
$`j`$ has $`t_j`$ signed rotations and binary axis span $`L_j`$.
Its axes are isotropic and linearly independent because they are the
images of distinct single-qubit Z labels under one common Clifford.
Discard empty bands and put $`T=\sum_j t_j`$.

Write $`\sigma_q=X^{q_X}Z^{q_Z}`$ for the literal Pauli section.
If the input probe has label $`p(z)`$ and the measured Pauli label is
$`s`$, the Walsh coefficient $`\widehat b(z)`$ is the corresponding
matrix coefficient of the adjoint word on the orthonormal
$`\sigma_q`$ basis. A physical computational input probe is
$`Z^z`$. The same argument works for any affine input label $`p(z)`$
whose literal phase modulo four has binary digits of degree at most
two, as occurs when projecting a Clifford-coordinate probe onto a
tensor factor. The output phase is fixed. Pulling out scalar factors
of T and its inverse is exact in the adjoint.

Let $`L_{\le j}=\sum_{i\le j}L_i`$ and $`L_{>j}=\sum_{i>j}L_i`$.
At cut $`j`$ only labels lying in the intersection below can connect
the two endpoints. Write

```math
\begin{aligned}
E_j(z)&=(p(z)+L_{\le j})\cap(s+L_{>j}),\\
B_j&=L_{\le j}\cap L_{>j},&
b_j&=\dim B_j,& b_*&=\max_j b_j .
\end{aligned}
```

All the sets $`E_j(z)`$ are nonempty exactly on the same affine
domain $`A=\{z:p(z)+s\in\sum_i L_i\}`$. On A choose one affine
solution $`u^0(z)`$ of the full endpoint equation in the concatenated
axis lists. Its partial turns give compatible affine origins
$`q_j^0(z)`$ in every $`E_j(z)`$. Fix any basis for each $`B_j`$,
so cut labels are parametrized by $`y_j\in\mathbb F_2^{b_j}`$.
The initial and final cuts have dimension zero. Project the adjoint
word onto these label sets at the cuts. Paths that leave a cut set
can never reach the measured label, by the two span conditions.
Therefore the Fourier coefficient, up to the literal endpoint
phases, is the scalar product of the projected band matrices
$`K_d(z)\cdots K_1(z)`$. Each projected matrix has operator norm at
most one. This projection is an operation in the proof on an
orthonormal operator basis.

**A literal band entry.** If $`q`$ and $`q'`$ are predecessor and
successor labels, the turn vector $`u`$ is uniquely determined by
$`q+q'=\sum_i u_i p_i`$ in the band's independent axis list
$`(p_i)`$. If there is no such vector the entry is zero. Set
$`\alpha_i=\omega(p_i,q)`$ for the binary commutation form. Since
the axes commute within the band, every activation $`\alpha_i`$
is determined by the incoming label. A turn with $`u_i=1`$ is
allowed only when $`\alpha_i=1`$. At any allowed entry the exact
coefficient has absolute value $`2^{-|\alpha|/2}`$. Its phase is
$`i^\Phi`$, with

```math
\Phi=\sum_i c_i u_i
 +2\sum_{i\gt h}(p_{i,Z}\cdot p_{h,X})u_i u_h
 +2\sum_i(p_{i,Z}\cdot q_X)u_i\pmod4,
```

where $`c_i`$ includes the signed Hermitian Pauli convention and
the orientation of its rotation. Indeed an anticommuting
conjugation maps a Pauli to the sum of itself and its left product
by a signed $`iP_i`$, divided by $`\sqrt2`$. Successively multiplying
these left factors gives the displayed ordered cocycle from
$`\sigma_a\sigma_b=(-1)^{a_Z\cdot b_X}\sigma_{a+b}`$.
On the affine set where the endpoint difference is in $`L_j`$,
both the turns and the activations are affine. The two bits of
$`\Phi`$ then have degree at most one and two, respectively.
The linear sum modulo four has only a pairwise binary carry, and
every other term is twice a binary quadratic.

## 2. An exact description at a T-count budget

For caps T and $`b_*`$, the possible bias functions admit an exact
binary description with

```math
O\bigl(m^2+(m+b_*+1)(T+1)\bigr)
```

bits. The constant is independent of the physical qubit count.
To prove this, store the affine input domain A and endpoint
phases, and choose the cut bases successively as below. Counts,
orders and cut dimensions can be recorded within the bound.
In particular a positive composition of the T-count needs only
O(T) bits to delimit bands.

Put $`n_0=m+b_*+1`$. If $`t_j\ge n_0`$, use the full set of triples
of input z and predecessor and successor coordinates. Its affine
subset on which the endpoint difference is in $`L_j`$ takes
$`O(n_0^2)`$ bits. Store on this domain the affine activation and
turn maps, costing $`O(t_j n_0)`$ bits, and the quadratic phase
data, costing $`O(n_0^2)`$ bits. The decoder evaluates all entries
using Section 1 and contracts the matrices exactly. The
$`O(n_0^2)`$ terms fit $`O(t_j n_0)`$.

The small-band case needs a different encoding to keep the same
per-band bound. Suppose $`1\le t_j\lt n_0`$. Define

```math
K=L_{\le j-1}\cap L_{>j}=B_{j-1}\cap B_j.
```

The codimension of K in each neighboring cut span is at most
$`t_j`$. For the predecessor use
$`B_{j-1}\subseteq L_j+L_{>j}`$ and take the quotient by
$`L_{>j}`$. For the successor use
$`B_j\subseteq L_{\le j-1}+L_j`$ and take the quotient by
$`L_{\le j-1}`$. The quotient bounds charge the newly used band,
regardless of the ambient size of either cut span.

Choose a full-rank equation matrix for K in the current input
basis of $`B_{j-1}`$. Its codimension is $`k\le t_j`$ and its
description costs $`O(t_j b_{j-1})`$ bits. A deterministic choice
of pivot columns aligns the input coordinates with K plus at
most $`k`$ residual coordinates. In detail, each nonpivot basis
vector is corrected by the unique linear combination of the
pivot vectors that places it in the kernel. The decoder keeps the
nonpivot coordinates and updates the residual coordinates using
the equation matrix. Choose the outgoing basis to extend this
common K basis, so its contribution passes through unchanged.

For a candidate turn $`u`$ from an incoming label, subtract the
known origin turn $`u^0_j(z)`$. The remaining displacement
relative to the outgoing origin is the common K component plus
a combination of at most $`k`$ residual input directions and
the $`t_j`$ axis directions. Its membership in $`B_j`$ is determined
by reducing that combination modulo $`L_{>j}`$. The condition
uses at most $`t_j`$ equations on those $`k+t_j`$ coordinates:
all the directions already lie in $`L_j+L_{>j}`$ and inside
$`L_{\le j}`$. On the kernel of that condition, the map of the
combination to outgoing cut coordinates is linear. Store any
linear extension of it, using $`O(b_jt_j)`$ bits. The decoder adds
the unchanged K coordinates. The affine origin turn, activations,
signed axes' pairings and the affine factors $`p_{i,Z}\cdot q_X`$
in the phase together cost $`O(t_jn_0)`$ bits. Here
$`t_j^2\le t_jn_0`$. This allows exact enumeration of the allowed
turns with their phases and destination labels. It avoids storing
a dense change of basis on a large common span at a small band.

Summing over bands proves the exact description bound. The decoder
may take exponential classical time. No gate implementation of a
coordinate change or projected band is assumed.

## 3. A width-free approximate description

There is also a normalized $`L^2`$ net at tolerance
$`0\lt\epsilon\le1/2`$ with logarithmic cardinality
$`O(d n_*^2\log(n_*+2))`$, where
$`n_*=m+b_*+1+\log(d/\epsilon)`$ and $`d\ge1`$. There is no
T-count cap in this statement. Treat a Clifford-only word as an
additional trivial case.

Set $`K_0=\lceil 2b_*+m+2\log_2(4d/\epsilon)\rceil`$. For a
band retain valid entries with at most $`K_0`$ activations. Store
an affine basis chosen from the retained triples and the affine
hull it defines. The hull stays in the shift-matching domain.
On each of its at most $`m+b_{j-1}+b_j+1`$ basis points list the
nonzero activation and turn coordinates in a relabeled common
universe. Each list has at most $`K_0`$ entries, and the union
has size at most $`(m+b_{j-1}+b_j+1)K_0`$. These sparse lists
determine the full affine maps on the hull. The phase data are
quadratic there by Section 1. The hull, lists and phases therefore
fit $`O(n_*^2\log(n_*+2))`$ bits per band.

Evaluate the exact valid entries within the hull and set the rest
to zero. The additional hull points may have more than $`K_0`$
activations, which the decoder evaluates without approximation.
Invalid turns in the hull still yield zero. Every omitted valid
entry has magnitude at most $`2^{-K_0/2}`$. For each input the
Frobenius, and hence operator, error of the band is at most

```math
2^{(b_{j-1}+b_j-K_0)/2}\le
 \frac{\epsilon}{4d}\,2^{-m/2}.
```

Expanding the product around the exact matrices bounds its
error by the product of one plus the individual errors, minus
one. This is at most $`\epsilon 2^{-m/2}`$, including the
possible increases of the approximate matrix norms. Parseval
gives the normalized $`L^2`$ bound on b, taking the real part
of the approximate reconstruction.

**Random tables.** For any one fixed exact bias on the a-bit
address after setting the other $`m-a`$ bits, the Rademacher tail
for its sign-table correlation at threshold $`\gamma`$ is at
most $`2\exp(-2^a\gamma^2/2)`$ because the bias is bounded
by one. Under $`T\le C2^{a/2}`$, $`m=\mathrm{poly}(a)`$ and
fixed positive $`\gamma`$, the exact code and a union bound
imply that typical tables need $`b_*=\Omega_{C,\gamma}(2^{a/2})`$.
The bound holds for each successful native decomposition under
the count cap, with any number of bands. Both sides of a cut
attaining this bound must contain square-root-scale T-count.
For strict pointwise sign, regardless of the margin size, each
exact description realizes at most one Boolean table. This gives
the same order with constants independent of the margin.
For the width-free net, request ambient accuracy
$`\min(1/2,2^{-m/2})`$ so restriction to the configured input bits still
gives error at most $`2^{-a/2}`$. The same counting argument
requires $`d n_*^2\log(n_*+2)=\Omega_\gamma(2^a)`$ for typical
constant-gap tables. These results concern quantitative bias and
also apply if the stronger uniform operator contract implies it.

## 4. Conditioning a commuting radical

There is a separate budgeted screen for a signed gap on every
input of the specified address and clean code. It counts true
noncommuting Pauli pairs even when the total axis span has a
large commuting radical. Include in a binary span L the pulled-back
T axes, the fixed input Z generators and the output Pauli label.
Let $`2r`$ be the rank of the symplectic form on L.

Choose one Clifford coordinate change that puts L on $`r`$
active symplectic pairs and commuting Z labels on separate
radical wires. The simultaneous Pauli coordinate change is
analytical. The fixed input Z generators remain independent
and commute. On the kernel of their projection to the active
pairs they have purely radical labels, and those labels are
independent for an independent kernel basis. Their literal signs
on the kernel form a character because they are commuting Z
products in the new frame. Thus for every prescribed address and
clean bits the kernel constraints on the radical computational
label are consistent. Choose an affine solution $`y(x)`$ across
all addresses. After that choice the other fixed input constraints
give commuting independent active Paulis with affine signed
eigenvalues. Use the maximally mixed state on the common eigenspace
and on any spectators, with the chosen radical eigenlabel.

On the chosen inputs every T-axis orientation and the measured
Pauli sign depend affinely on x. All noncommuting evolution occurs
on $`r`$ active qubits. The bias for this selected input family
is described by the active Pauli labels, the affine orientation
bits, the input active stabilizers with their affine signs and
the measured Pauli. This costs

```math
O\bigl((T+m+1)(r+a+1)\bigr)
```

bits. The selected family is permitted to depend on the circuit.
The full diagonal operator gap on each address holds on it,
so counting these restricted functions still forces
$`r=\Omega_C(2^{a/2})`$ for typical tables at square-root
T-count and polynomially many fixed bits. Removing the input
generators and measured label from L reduces its number of
symplectic pairs by at most $`m+1`$. The same order therefore
holds for the span of the T axes alone under this contract.

There is a variant for a margin promised on each computational
dirty word. Enlarge L by all computational Z labels. Its radical
is then computational Z-diagonal in the original input frame,
since it commutes with every input Z. Conditioning on the
chosen radical label and fixed input bits gives a diagonal mixed
state in that original frame, so the pointwise promise still
applies. The enlarged span's number of symplectic pairs is
exactly the rank of the computational X masks of the T axes
and measured Pauli. This variant constrains that mask rank.
The smaller symplectic span statement uses the full operator
gap, which allows testing coherent dirty inputs.

### The anticommutation graph and its temporal cuts

The active labels of the whole ordered list of T axes, input
generators and output Pauli can instead be recovered from the
binary Gram matrix of their pairings. The map from formal list
coefficients to the nondegenerate quotient of L has kernel exactly
the Gram matrix's kernel. The quotient with its induced form
therefore recovers the listed labels up to a common symplectic
isomorphism. Fix deterministic Pauli coordinates for this
quotient. The Pauli signs from that change of coordinates
are fixed and are included in the stored affine sign bits. The
decoder can evaluate the chosen-input trace exactly. Pairs involving
input and measurement labels are stored entrywise.

Use chronological order for the T occurrences. If E unordered
pairs of them anticommute, their Gram matrix takes
$`O(\log(T+2)+E\log(e(T+1)^2/(E+1)))`$ bits, by describing the
set of E pairs. The remaining data take
$`O((T+m+1)(m+a+1))`$ bits. With $`T\le C2^{a/2}`$,
polynomially many fixed inputs and a strict coherent sign at every
address, a typical table requires $`E=\Omega_C(2^a)`$.
Each exact description realizes at most one strict sign table.
The sparse-graph codes with $`E\le c\,2^a`$ take fewer than
$`2^{a-1}`$ bits for sufficiently small c depending on C. This
forces square-root-scale degrees on a square-root-scale set of
occurrences. Each occurrence is counted at its actual position.

There is also a code in terms of the maximum prefix-suffix
pairing rank across actual band cuts. Let $`G^{(T)}`$ be the
T-axis portion of the Gram matrix. Write $`C_j`$ for the row
space of its block from bands at most j to bands greater than j.
Put $`c_j=\dim C_j`$ and $`c_*=\max_j c_j`$. The Gram matrix
then takes $`O(T(c_*+1))`$ bits. Keep coordinates for the
prefix rows in a basis of $`C_{j-1}`$. At band j store the
linear map that reads those basis vectors on the new
$`t_j`$ columns. This recovers all pairings involving those
columns and earlier rows. Deleting the columns projects to
a subspace of $`C_j`$. The kernel has dimension at most $`t_j`$
and is exactly the subspace supported on the deleted columns.
Store a kernel basis in the old coordinates in $`O(c_*t_j)`$ bits.
Extend it by coordinate vectors chosen by a fixed rule and use
the projected complement as the initial part of the new basis.
The new band's rows span the remaining quotient, of dimension
at most $`t_j`$. Store their full coordinates in the extended
basis in $`O(c_*t_j)`$ bits. The decoder projects each old row
by the encoded kernel and appends the new rows. Pairings inside
the band vanish because its axes commute. The endpoint row
spaces are zero and the code telescopes with the band counts.

The exact sign count now also forces $`c_*=\Omega_C(2^{a/2})`$
for typical coherent tables. Set intersection and pairing rank
are different conditions. For instance, distinct independent
Z axes and X axes can have zero shared span with full pairing
rank, while two identical Z bands have the reverse behavior.
The two requirements can select different cuts.

One large orthogonal component can meet all the rank and
density scales in a four-band identity. For even $`q\ge4`$, take
A on the single-qubit Z axes and B on X axes whose masks are
the columns of $`I+J_q`$, with $`J_q`$ the all-ones matrix.
This matrix squares to identity over $`\mathbb F_2`$. Its
incidence graph is connected and dense. Each independent
commuting list occurs in one actual band after a Clifford
basis change. Follow A and B by their actual inverses in
reverse order. At the middle cut the two sides have the same
span of dimension $`2q`$ and their pairing has rank $`2q`$.
The internal nullity is $`2q`$ and the symplectic pair count is q.

The fixed-error corner-frame readout from the
[three-band proof](ROBUST_DECISION_BIAS.md#a-direct-complete-frame-error-floor)
converts a complete frame approximation below its threshold to
such a uniform constant gap by measuring the output on the
fixed last input and clean sector. These bounds allow arbitrary
address motion and work return in that conversion. The remaining
depth question is how to control relative interference across
large shared spans and dense noncommuting couplings without
counting exactly reversed operations as useful bias.

<a id="correlated-packet-prefix-obstruction"></a>

## 5. Correlated packets cannot be compressed separately at a cut

A native band has an exact packet update, but a net for each side of
a cut in a fixed physical Pauli frame can already require
quadratic-in-T description size.
The obstruction below holds for two-band prefixes that extend to exact
full return. It does not exclude a joint description conditioned on the
completed word, or prove a growing frame-depth lower bound.

### The exact one-band update retains shared histories

Write a Pauli packet as a sum with labels $`\ell(x,z)`$ affine in the
probe parameters x and its retained history z. For a new physical band
with independent commuting axes $`a_1,\ldots,a_h`$, put
$`\alpha_i=\omega(a_i,\ell(x,z))`$. Each old term branches over
$`v\in\mathbb F_2^h`$ with $`v_i\le\alpha_i`$, receiving magnitude
$`2^{-|\alpha|/2}`$ and label

```math
 \ell(x,z)+\sum_i v_i a_i .
```

The literal phase is the quadratic modulo-four Pauli cocycle from
Section 1, including the actual T orientations. Equal final labels
must be summed coherently before any significance test. The activation
map contains every cross pairing of the new axes with the old history
directions. Section 2, with $`b_*\le T`$, already gives an exact
description of the completed probe contraction of size
$`O(T^2+mT+m^2)`$, independently of physical dirty width. This joint
description in common Pauli coordinates does not identify that width
with the number m of configured input bits. The following packing
shows why a uniformly accurate prefix-operator net in the fixed
physical frame cannot generally remove the quadratic term.

### A two-band packing within the simultaneous budgets

Use two q-qubit banks, $`q\ge1`$. For each
$`M\in\mathrm{GL}(q,2)`$ take the native axes

```math
 A_i=Z_i,\qquad B_j=X^{Me_j}\otimes Z_j,\qquad
 P=X^{\boldsymbol1}\otimes I .
```

The first-bank axes A and the axes B each form an independent commuting
list. Let $`E_A`$ and $`E_B(M)`$ be their literal native T bands, and
put $`U_M=E_B(M)E_A`$ and $`O_M=U_MPU_M^\dagger`$.
Conjugating the second-bank T targets by first-to-second CNOTs specified
by M, then first-bank Hadamards, realizes B. Thus $`U_M`$ has 2q T gates,
two native bands and $`O(q^2)`$ elementary Cliffords on 2q wires.

In the literal section $`\sigma(x,z)=X^xZ^z`$, its full Pauli expansion is

```math
 O_M=\sum_{u,v\in\mathbb F_2^q}
  2^{-(q+|M^{\mathsf T}u|)/2}\,
  i^{|u|-|v|}\,\mathbf1_{v\le M^{\mathsf T}u}\,
  \sigma(\boldsymbol1+Mv,u)\otimes Z^v .
```

The inequality in the indicator is coordinatewise. The first band
contributes $`i^{|u|}2^{-q/2}`$. The second band has activation
$`M^{\mathsf T}u`$ and contributes $`(-i)^{|v|}`$; its X-only
first-bank factors introduce no additional section phase. Every label
in this expansion has a unique pair (u,v).

Even the first band alone gives $`2^q`$ coefficients of magnitude
$`2^{-q/2}`$, although its overlap with the identical backward packet
is one. Thus coefficientwise significance can discard all of an
order-one cut contraction.

The squared coefficient distribution has u uniform and, conditional on
u, v uniform on the coordinates where $`M^{\mathsf T}u`$ is one.
Since M is invertible, the marginal bits of v are independent Bernoulli
$`1/4`$. The supports for M and $`M'`$ can coincide only where
$`(M-M')v=0`$. A rank-r binary system accepts an independent Bernoulli
$`1/4`$ vector with probability at most $`(3/4)^r`$: condition on
nonpivot coordinates and use the largest single-bit probability at
each pivot. Cauchy--Schwarz on the shared support gives

```math
 |\tau(O_M O_{M'})|\le(3/4)^{\mathrm{rank}(M-M')}.
```

Here $`\tau=2^{-2q}\mathrm{Tr}`$ and every $`O_M`$ has normalized
Hilbert--Schmidt norm one. Distinct matrices therefore give distance
at least $`1/\sqrt2`$. For $`\epsilon\lt1/(2\sqrt2)`$, any epsilon-net of
these prefix packets needs at least
$`|\mathrm{GL}(q,2)|=2^{q^2}\prod_{j=1}^q(1-2^{-j})\ge2^{q^2-2}`$
centers. The last bound follows by keeping the first factor and using
$`\prod_{j=2}^q(1-2^{-j})\ge1-\sum_{j=2}^q2^{-j}\ge1/2`$.
Likewise, a prefix synopsis
that predicts its contraction with every two-band packet to error below
$`1/8`$ must distinguish all M: the test against $`O_M`$ gives one for
M and at most $`3/4`$ for any other matrix.

A fixed CNOT fanout F satisfies $`FX_1F^\dagger=P`$, so the prefixes
$`U_MF`$ transport one logical X to these same packets. Their actual
reverses $`F^\dagger U_M^\dagger`$ complete identity on every logical,
dirty and reference input; one clean spectator may be included. With
$`q=\Theta(\sqrt N)`$, this four-band completed word has
$`T,b_{\rm dirty}=O(\sqrt N)`$ and $`G=O(N)`$. The prefixes are not
required to return work. Thus the packing applies even to prefixes
extendable to a circuit in the full permitted resource class. It
concerns a separately reusable prefix or suffix description, not a
description allowed to use its matched partner and terminal return.

### A relative matrix removes the common large description

For this same family define
$`K=(M')^{\mathsf T}M^{-\mathsf T}-I`$. At a matched label the literal
phases cancel. Changing variables to $`\alpha=M^{\mathsf T}u`$ gives
the exact positive overlap

```math
 \tau(O_M O_{M'})=2^{-q}\sum_{\alpha\in\mathbb F_2^q}
  2^{-(|\alpha|+|(I+K)\alpha|)/2}
  \left|\ker K^{\mathsf T}\cap
  \mathbb F_2^{\mathrm{supp}\alpha\cap
    \mathrm{supp}((I+K)\alpha)}\right| .
```

The coordinate space in this expression consists of vectors supported
on the indicated intersection. The formula depends on K alone. If the
overlap is at least $`\delta>0`$, the preceding bound forces
$`\mathrm{rank}K\le\log(1/\delta)/\log(4/3)`$. A rank
factorization then describes K in $`O(q(1+\log(1/\delta)))`$ bits,
instead of recording M and $`M'`$ separately.

This is a transparent special case of the relative-comparison strategy
in [the paired-half analysis](RELATIVE_FOUR_BAND_BIAS.md), not an
extension of its general inverse theorem. It describes this scalar
contraction. Closure of a comparably short joint description after an
additional arbitrary band, including coherent label collisions, remains
unproved. The [bounded native fixture](../../tests/test_native_layer_count_distribution.py)
compares the literal expansion and relative formula with all full-space
native words for $`\mathrm{GL}(2,2)`$ and their actual reverses. The
packing and all-size resource statements above are analytic.

<a id="actual-band-relative-contraction"></a>

## 6. Contract an inserted band with its actual suffix

The preceding relative matrix describes one completed scalar contraction.
It is not a state that can answer arbitrary later insertions. For a word
$`W=REL`$, retain the actual suffix and write
$`L_z=LP_zL^\dagger`$ and $`R_S=R^\dagger SR`$. If their literal Pauli
histories are $`c_L(z,u),\ell(z,u)`$ and $`c_R(v),r(v)`$, an inserted
band E with independent commuting axes $`a_i`$ gives the exact coefficient

```math
 \begin{aligned}
 \widehat b_W(z)&=\sum_{u,v,t}
 \overline{c_R(v)}c_L(z,u)\,
 2^{-|\alpha(z,u)|/2}i^{\Phi(z,u,t)}\\
 &\qquad\cdot\mathbf1_{t\le\alpha(z,u)}
 \mathbf1_{r(v)=\ell(z,u)+At},\\
 \alpha_i(z,u)&=\omega(a_i,\ell(z,u)),\qquad
 At=\sum_i t_i a_i .
 \end{aligned}
```

Here Phi is the literal band cocycle of Section 1. The formula follows
by applying that band entry to each left history and matching its final
label with the right history. It retains all collisions coherently.
Arbitrary Clifford walls act on both the labels and their literal phases;
no prefix-return premise or bound on physical dirty width is used.
For a normalized L2 profile error epsilon, a sufficient uniform coefficient
error is $`\epsilon 2^{-m/2}`$, by Parseval. Testing significance before
including E and its actual suffix does not have this guarantee.

### A matched pair does not determine later insertions

Use the packets $`O_M`$ of Section 5 and put
$`A_w=Z^w\otimes I`$ and $`E_w=e^{-i\pi A_w/8}`$. A literal native
T on this axis has the same conjugation. With $`\gamma=1/\sqrt2`$,

```math
 g_M(w):=\tau(O_M E_wO_ME_w^\dagger)
 =\frac{1+\gamma}{2}
  +\frac{1-\gamma}{2}(-1)^{w\cdot\boldsymbol1}
       2^{-|M^{\mathsf T}w|} .
```

Indeed, $`O_M^2=I`$ makes the commutator term in the conjugation have
zero trace. The remaining terms are
$`\cos^2(\pi/8)+\sin^2(\pi/8)\tau(O_MA_wO_MA_w)`$.
The Pauli marginal from Section 5 evaluates the last trace as
$`(-1)^{w\cdot\boldsymbol1}2^{-|M^{\mathsf T}w|}`$.
Thus pairs with old $`K=0`$ and overlap one can respond differently
to the same next band.

More precisely, any one stored description that answers every such
insertion to error below $`(1-\gamma)/16`$ needs
$`\Omega(q^2)`$ bits. Matrices related by a column permutation have
the same response. Otherwise
$`N=(M')^{\mathsf T}M^{-\mathsf T}`$ sends some unit vector to a
vector of weight at least two. Taking $`w=M^{-\mathsf T}e_i`$
separates the responses by at least $`(1-\gamma)/8`$.
There are $`|\mathrm{GL}(q,2)|/q!\ge2^{q^2-2-q\log_2q}`$ classes.
The original matched words extend to identity, but the hypothetical
insertions in this query family need not return work. This excludes
that reusable description requirement, not a description recomputed
from the actual complete word under its terminal promise.

### One actual band can remove a full-rank relative defect

Choose invertible M and $`M'`$ with $`M-M'`$ invertible. All axes in
the combined lists $`B(M),B(M')`$ commute. A dependence with turn
vectors u,v has second-bank label $`u+v=0`$ and first-bank label
$`Mu+M'v=0`$, so u=v=0. Thus the signed product

```math
 E=E_B(M')E_B(M)^\dagger
```

is one actual native band on 2q independent axes, with 2q T gates
and $`O(q^2)`$ Clifford cost. A CNOT change of basis in the common
commuting span, with first-bank Hadamards, realizes that band.
Its literal action replaces the left packet:

```math
 E E_B(M)E_A=E_B(M')E_A,\qquad
 E_A^\dagger E_B(M')^\dagger E E_B(M)E_A=I .
```

The completed five-band word therefore returns every input exactly,
including arbitrary dirty and reference inputs. It has 6q T gates,
2q physical wires and $`O(q^2)`$ elementary Cliffords. A fixed fanout
exposes the single logical probe as in Section 5; unused logical wires
and one clean spectator may be added. The old relative K has rank q,
and the old overlap is at most $`(3/4)^q`$, but the completed overlap
is one. This is an actual full-return obstruction to retaining the
old low-rank-K conclusion after insertion unchanged.

Such pairs exist for every $`q\ge2`$. Take $`M'=MC`$, where C is a
direct sum of companion blocks for $`t^2+t+1`$ and $`t^3+t+1`$.
Every $`q\ge2`$ is a sum of twos and threes, and neither block has
eigenvalue zero or one. M itself can be any invertible matrix.

This replacement is a positive control uniformly for all input probes:
it is an operator identity, not just the displayed overlap. Successive
replacements telescope to the final two-band packet. Against a fixed
right matrix $`M_R`$, the new relative matrix is simply
$`M_R^{\mathsf T}M_{\rm new}^{-\mathsf T}-I`$.
The existing [paired-half profile theorem](RELATIVE_FOUR_BAND_BIAS.md)
then applies with its original endpoint hypotheses and no accumulated
approximation error. This closed subclass always reduces back to a
four-band comparison; it does not establish closure for arbitrary bands.

Even the simpler inverse insertion revives a small contraction. For
$`Q=E_APE_A^\dagger`$, the unique matching turns give

```math
 \tau\bigl(QE_B(M)QE_B(M)^\dagger\bigr)
   =\left(\frac{1+1/\sqrt2}{2}\right)^q,
 \qquad
 E_B(M)^\dagger O_M E_B(M)=Q .
```

The first equality averages $`2^{-|M^{\mathsf T}u|/2}`$ over uniform u.
The second turns that contraction into one and completes the literal
four-band identity. Small partial contractions cannot be discarded
without accounting for the actual remaining inverse.

### A scalar calculation in the common commuting span

There is a further exact reduction when the inserted band's axes lie in
$`\mathcal H=\{X^a\otimes Z^b\}`$. Put
$`F=E_B(M')^\dagger E E_B(M)`$ and $`\omega_8=e^{i\pi/4}`$.
In the simultaneous X basis on the first bank and Z basis on the second,
F is diagonal with eigenphase $`\omega_8^{p(x,z)}`$, where the actual
signed parity polynomial is

```math
 \begin{aligned}
 p(x,z)&=c+|M^{\mathsf T}x+z|-|(M')^{\mathsf T}x+z|\\
 &\quad+\sum_{\ell=1}^h\varepsilon_\ell
 [a_\ell\cdot x+b_\ell\cdot z]_2\pmod8 .
 \end{aligned}
```

Here $`\varepsilon_\ell\in\{1,-1\}`$ records the actual orientation;
any constant from a signed axis is included in c. Both exterior B
words are part of p. For the fixed probe $`P=X^{\boldsymbol1}\otimes I`$,

```math
 \tau(O_{M'} E O_M E^\dagger)
   =\mathbb E_z\left|\mathbb E_x\omega_8^{p(x,z)}\right|^2 .
```

To prove this, write the contraction as $`\tau(QFQF^\dagger)`$.
After the first-bank Hadamards, Q is
$`((Z-Y)/\sqrt2)^{\otimes q}\otimes I`$. It preserves z, and
every first-bank entry has squared magnitude $`2^{-q}`$.
Expanding the trace therefore gives
$`2^{-3q}\sum_{z,x,x'}\omega_8^{p(x',z)-p(x,z)}`$, which is the
displayed formula. An arbitrary affine input probe need not have these
flat entries, so this calculation does not give a uniform whole-profile
formula without additional weights.

The replacement band above makes p identically zero even when the old
K has full rank. More generally, scalar value one only forces p to be
independent of x for each z. A nonconstant remaining dirty phase in z
is invisible to this scalar and need not satisfy terminal work return.
Recording the whole polynomial does not yet give a short description.
Thus the exact kernel, replacement identities and this controlled
calculation leave the required closure question open: compress the
actual completed contraction uniformly over the full affine probe
family, using its terminal return promise, with useful dependence on
depth and T rather than on the large physical dirty width.

The [bounded native fixture](../../tests/test_native_layer_count_distribution.py)
checks the single-axis response, a nonzero shared-span phase polynomial,
inverse revival and an odd-size replacement with $`q=3`$. Its common
Clifford frame emits the replacement as one signed band, and exact
native arithmetic verifies every column of the completed identity.

<a id="terminal-quotient-shared-span"></a>

## 7. Terminal return compresses a transverse commuting middle

The whole commuting family of Section 6 has a stronger conclusion than
its fixed-probe phase average. The relative geometry matters. Fix w
physical wires, with a logical wires, b arbitrary dirty wires and
$`c\in\{0,1\}`$ clean wires, so $`w=a+b+c`$. Let

```math
 \begin{aligned}
 A&=\prod_{j=1}^q T_j^{\epsilon_j},\qquad
 H_Q=\prod_{j=1}^q H_j,\qquad B=H_QAC,\\
 V&=B^\dagger D_pB
   =C^\dagger A^\dagger F A C,\qquad
 F=H_QD_pH_Q,\\
 D_p|y\rangle&=\omega_8^{p(y)}|y\rangle,\qquad
 \omega_8=e^{i\pi/4}.
 \end{aligned}
```

Here C is any common Clifford embedding, the q outer T axes are
distinct, and $`\epsilon_j\in\{1,-1\}`$. The actual middle F is a
product of any number of native bands whose axes lie in the fixed
transverse span $`\{X^u\otimes Z^v\}`$, with u on the first q wires
and v on the remaining wires. Its signed parity polynomial p includes
all those bands, orientations and literal scalar phases. Every such p
has degree at most three modulo eight: linear coefficients are arbitrary,
quadratic coefficients are even, and cubic coefficients are multiples
of four. Restriction along an affine binary map preserves this form.

This geometry includes all the shared-commuting insertions of Section 6
and arbitrary common Clifford conjugates. Intrinsically, let the actual
independent outer axes span $`L_A`$ and let a diagonal Lagrangian
$`L_F`$ contain the middle axes. Full crossing rank q, equivalently
$`L_A\cap L_F=0`$, supplies these coordinates without replacing the
individual outer axes. Choose $`f_i\in L_F`$ dual to the actual
$`A_i`$, so $`\omega(A_j,f_i)=\delta_{ij}`$. Complete them by a
basis of $`L_F\cap L_A^\perp`$ and extend to a symplectic basis.
A Clifford sends each actual $`A_i`$ to $`Z_i`$, its dual to $`X_i`$,
and the remaining diagonal basis to the remaining Z coordinates.
Axis signs are absorbed into the recorded orientations.

Dependent crossing does not justify this reduction while keeping the
same individual native T axes. Independent unmatched exterior
Cliffords and noncommuting middle insertions are also outside the
following result.

Let J initialize the c clean wires. Suppose that the actual completed
word satisfies, for some logical unitary U,

```math
 \|VJ-J(U\otimes I_b)\|_{\rm op}\le\eta
 \lt\kappa:=\frac{1-1/\sqrt2}{2}.
```

A common scalar may be absorbed into U. No prefix is assumed to return
work. For any affine Pauli probe family $`P_z`$ on the logical and dirty
input, with $`z\in\mathbb F_2^r`$ and literal phase digits of degree at
most two, and any fixed output Pauli S, the entire initialized profile

```math
 \beta(z)=2^{-(w-c)}\mathrm{Tr}
 \left(JP_zJ^\dagger V^\dagger S V\right)
```

has an exact description using

```math
 O\bigl(w(a+r+1)+(a+1)^3+r^2\bigr)
```

bits. The r parameters label the whole probe family; they are not the
physical width. A mathematical input slice, such as target input zero
or a dirty Pauli eigenspace, is handled by the corresponding constant
number of Pauli-probe sums. The decoder may take exponential time.

### A large monomial dirty subgroup supplies translations

Represent the dirty Pauli space modulo scalar phases as a binary space
of dimension 2b. Keep its subspace $`\mathcal D_0`$ whose conjugate
under C has zero X mask on the first q wires. Its dimension is at least
$`2b-q`$. These Paulis commute with A, so for every $`D\in\mathcal D_0`$,

```math
 Q_D:=BDB^\dagger=H_QCDC^\dagger H_Q
```

is a monomial Pauli in the y basis. Its translation vector consists of
the first-q Z mask and the remaining X mask of $`CDC^\dagger`$.
The kernel of this translation map on $`\mathcal D_0`$ has dimension
at most $`w-q`$: only the remaining Z coordinates can survive there.
The image H consequently satisfies

```math
 \dim H\ge2b-w=w-2(a+c),\qquad
 \mathrm{codim}\,H\le2(a+c).
```

This permits dense Clifford embeddings, large connected components and
large dirty width. Only the eventual small quotient will be recorded;
the full dirty-Pauli basis and C's quadratic-size tableau are not.

### Initialized return forces exact phase periods

Put $`\Pi=BJJ^\dagger B^\dagger`$. Every dirty D preserves the
initialized code and commutes with the ideal logical action. Applying
the complete error bound twice therefore gives

```math
 \|[D_p,Q_D]BJ\|_{\rm op}\le2\eta .
```

This does not apply a clean-code bound after a leaked prefix. It is a
commutator estimate for the completed word on its initialized input.
Also $`[Q_D,\Pi]=0`$. Write
$`Q_D|y\rangle=\zeta_D(y)|y+s_D\rangle`$ and
$`d_y=\omega_8^{p(y)}`$. The norm of row y of the preceding commutator
on the code is exactly

```math
 \left\|\langle y|[D_p,Q_D]BJ\right\|
   =|d_y-d_{y+s_D}|\sqrt{\Pi_{yy}}
   \le2\eta .
```

For c=0, every $`\Pi_{yy}=1`$. For c=1, conjugate the clean Z Pauli
through C, A and $`H_Q`$. Each first-q X or Y factor contributes a
diagonal coefficient of magnitude $`1/\sqrt2`$; a mandatory flip
makes the whole diagonal zero. Thus the transformed clean Pauli either
is a diagonal Pauli, or its diagonal entries have magnitude at most
$`1/\sqrt2`$. In the second case every $`\Pi_{yy}\ge\kappa`$.
In the first case Pi is exactly the projector onto one affine
hyperplane $`\mathcal S`$ in the y coordinates. Dirty translations
preserve this hyperplane, and $`\Pi_{yy}=1`$ on it. Use
$`\mathcal S=\mathbb F_2^w`$ in the full-support cases.

Unequal eighth roots have distance at least
$`2\sin(\pi/8)=2\sqrt\kappa`$. The strict error threshold therefore
forces $`d_y=d_{y+s_D}`$ for every y in the relevant support and every
$`D\in\mathcal D_0`$. Equivalently, p is exactly constant modulo eight
on the H cosets in $`\mathcal S`$. The conclusion is exact even though
the completed initialized return was approximate. There is no sum of
errors over generators: every translation in H comes from a dirty Pauli
to which the same two-error bound applies.

### A fixed quotient section gives a uniform decoder and update

Let $`k=\dim(\mathcal S/H)`$. Then $`k\le2(a+c)`$; in the diagonal
one-clean case the stronger bound is $`k\le2a+1`$. Choose a linear
quotient map R and a section $`y=y_0+Lt`$ such that
$`RL=I_k`$ and the section meets every H coset in $`\mathcal S`$ once.
On an affine clean slice, extend R to the ambient space and choose
$`y_0\in\mathcal S`$ and L within its direction space. Define

```math
 \bar p(t)=p(y_0+Lt),\qquad
 p'(y)=\bar p\bigl(R(y-y_0)\bigr).
```

The quotient polynomial has $`O((k+1)^3)`$ bits: its constant and linear
coefficients are modulo eight, its quadratic coefficients modulo four
after factoring out two, and its cubic coefficients modulo two after
factoring out four. Phase constancy gives $`D_{p'}BJ=D_pBJ`$ exactly.
In the full-support case it gives equality on every physical input.
In the diagonal clean-slice case it makes no assertion about clean-one
action, which is absent from the initialized profile.

Here is a constructive description, including the embedding costs.
Lift $`P_z`$ by identity on the clean wires, writing the result as
$`\widetilde P_z`$. Record q and its orientations, the affine labels of
$`C\widetilde P_zC^\dagger`$, the fixed Pauli $`CSC^\dagger`$, and
the clean Pauli $`CZ_cC^\dagger`$ when present. For the input phase,
record its original two degree-two binary digits and the Clifford
cocycle separately, and add their values modulo four when decoding.
The Clifford cocycle has affine low bit and quadratic high bit on the
affine labels, by ordered Pauli multiplication. Their sum need not
retain quadratic digits because of
the binary carry, but these separate records still cost $`O(r^2)`$.
The labels and phases together cost $`O(w(r+1)+r^2)`$ bits.
Record R using $`O(wk)`$ bits and the
small polynomial $`\bar p`$. The clean-slice equation, if any, is
known from the recorded clean Pauli. A fixed Gaussian-elimination rule
can choose $`y_0,L`$ from R and that equation, so a second large
embedding is unnecessary. The encoder uses this same section when
forming $`\bar p`$.

The decoder conjugates the recorded Paulis by the known $`H_QA`$,
reconstructs Pi, and evaluates the exact trace with $`D_{p'}`$.
Writing $`\mathcal P_z=B\widetilde P_zB^\dagger`$
and $`\mathcal S_0=BSB^\dagger`$, the trace is

```math
 \beta(z)=2^c\,2^{-w}\mathrm{Tr}
 \left(\Pi\mathcal P_zD_{p'}^\dagger\mathcal S_0D_{p'}\right).
```

This evaluates every z with the same recorded data and keeps the actual
probe-dependent matrix entries. No flat-entry assumption from the
single-probe average is used. It proves the asserted description bound
without recording a full Clifford tableau. If the clean projector has
full support, the same record also describes the unconditional affine
Pauli profile. For a diagonal clean slice, only the initialized profile
is claimed; arbitrary action on the rejected clean sector is not encoded.

The quotient section depends on the fixed outer embedding and register
allocation, not on the middle phase polynomial. An additional commuting
native band with signed parity phase e updates the record by

```math
 \bar p(t)\longmapsto\bar p(t)+e(y_0+Lt)\pmod8 .
```

Each axis restricts to one affine parity in k variables, so this is an
explicit update of the constant, linear, quadratic and cubic coefficients.
It needs no collection of new pairings with all earlier axes. The section
record is defined and updates exactly even when intermediate words fail
return and have different off-section actions. Only the actual final
return promise licenses reconstructing its completed profile from the
record. It is not a summary answering arbitrary hypothetical future
insertions without that promise.

For the counting consequence, take Walsh probes on r tested input bits
and write $`N=2^r`$ for the number of entries in their inverse Walsh
profile. At $`w=O(\sqrt N)`$ and $`a=O(\log N)`$, the description
length is $`o(N)`$. Under the displayed complete-return promise, this
gives only $`2^{o(N)}`$ initialized bias profiles, including a fixed
number of the input slices above. Thus this entire transverse family
cannot realize the robust signs of typical prescribed tables with
$`\Theta(N)`$ entries. This holds even with arbitrarily many commuting
middle bands. It does not count raw decisions that leave arbitrary
garbage. Adding more commuting bands in the same geometry does not
escape the returned-profile count.

The dependent-crossing case has a concrete missing premise. On two
wires take a diagonal basis generated by $`Z_1,Z_2`$ and the one native
band $`A=T(X_1)T(X_1Z_2)`$. Its two axes are independent and commute,
but have crossing rank one. Then

```math
 AZ_1A^\dagger
   =-Y_1\frac{I+Z_2}{2}+Z_1\frac{I-Z_2}{2}.
```

The transformed clean-zero projector is non-diagonal but has a zero
diagonal entry; its support is not an affine hyperplane. Thus the
uniform kappa-versus-affine-slice argument cannot simply be reused.
[Section 8](#terminal-quotient-crossing-defect) handles this geometry
using a pointwise Clifford gap and support-invariant cosets. Independent
unmatched exterior Cliffords and an arbitrary noncommuting next band
remain outside that extension.

The [exact native fixture](../../tests/test_native_layer_count_distribution.py)
uses three wires to compare every coefficient of an eight-member affine
probe family with the quotient decoder. It covers both a full-support
clean projector with diagonal weights $`(1\pm1/\sqrt2)/2`$ and an
affine clean slice whose rejected-sector action differs. It retains a
nonreturning intermediate dirty phase, its actual cancellation, and a
Clifford phase carry with cubic high bit. A two-wire native band checks
the deficient-crossing projector above. The all-size rank bound,
error threshold and description count are analytic.

<a id="terminal-quotient-crossing-defect"></a>

## 8. Terminal profiles at growing crossing defect

The affine-support dichotomy in Section 7 is unnecessary for one clean
input. A pointwise gap survives for every clean image of an actual
native T band. It permits a quotient description with explicit cost
for deficient crossing, including non-affine clean support.

Retain the logical, dirty and clean allocation, the completed
initialized-isometry error below kappa, and the affine probe family
of Section 7. Consider a completed word

```math
 V=C_0^\dagger A_0^\dagger F_0 A_0 C_0,
```

where $`C_0`$ is a common exterior Clifford, $`A_0`$ is one actual
native band of independent commuting signed Pauli T rotations, and
all actual middle axes belong to one isotropic binary Pauli span M.
The middle may contain arbitrarily many native bands in that span.
It may also retain an actual diagonal Clifford phase in the same
commuting Pauli algebra. Write $`T_F`$ for the number of actual
emitted middle T or inverse-T gates; Clifford factors are not charged
to that count.
For one completed word, M may be the span of all its actual middle
axes, including those generating a retained Clifford phase. For an
insertion sequence, fix the allowed M in advance.

First cancel every individual outer T factor whose axis lies in
$`M^\perp`$. It commutes with every middle gate and all other outer
factors, so its actual inverse and forward occurrence cancel across
$`F_0`$. This leaves the complete word exactly unchanged. For an
insertion sequence, cancel only factors commuting with all of the
fixed allowed M. Such a cancellation then remains valid after every
allowed insertion. This removes harmless outer-axis padding before
measuring the defect.

Let $`L_A`$ be the span of the retained actual outer axes and define

```math
 q=\dim L_A,\qquad
 \delta=\dim(L_A\cap M),\qquad s=q-\delta .
```

Under the same complete-return promise
$`\eta\lt\kappa=(1-1/\sqrt2)/2`$, the entire initialized profile has
an exact description using

```math
 \begin{aligned}
 u&=a+\delta+1,\\
 L_{\rm prof}&=O\bigl(w(a+r+1)+s\delta+r^2+
                  \min\{u^3,T_Fu+u^2\}\bigr)
 \end{aligned}
```

bits. The cubic choice is independent of the number of middle bands;
the sparse choice retains their actual emitted T count. The
description has a fixed-section update for every actual added band
in M, without a prefix-return assumption. Its decoder may take
exponential time. For a pure product of T bands, the sparse phase
term can be sharpened from $`T_Fu+u^2`$ to $`T_Fu+1`$.

### Choose the completion and retain each actual outer gate

The defect above is intrinsic to the retained outer axes and the
specified middle span; it need not depend on an arbitrary Lagrangian
completion. In the symplectic quotient $`M^\perp/M`$, the image

```math
 \overline E=\bigl((L_A\cap M^\perp)+M\bigr)/M
```

is isotropic. Extend it to a Lagrangian and choose a complementary
Lagrangian. The lift of this complement is a Lagrangian $`L_F`$
containing M, with

```math
 L_A\cap L_F=L_A\cap M.
```

Indeed any vector in $`L_A\cap L_F`$ lies in $`M^\perp`$ and
projects into both complementary spaces, so its image is zero and
the vector lies in M. Thus the crossing rank against $`L_F`$ is s.

Select s actual outer axes whose crossing functionals on $`L_F`$
are independent. Label these pivots $`P_1,\ldots,P_s`$, and label
the remaining actual axes $`P_{s+1},\ldots,P_q`$. There is a binary
matrix $`\Gamma\in\mathbb F_2^{\delta\times s}`$ for which the
literal commuting products

```math
 E_j=P_{s+j}\prod_{i=1}^sP_i^{\Gamma_{ji}},
 \qquad 1\le j\le\delta,
```

form an independent basis of $`L_A\cap L_F`$. Their Pauli signs
are included in these actual products. Choose $`f_i\in L_F`$ dual
to the pivot axes, complete them by the $`E_j`$ and the rest of
$`L_F\cap L_A^\perp`$, and extend to a symplectic basis. A Clifford
sends the pivots to $`Z_i`$, the $`f_i`$ to $`X_i`$, the $`E_j`$
to $`Z_{s+j}`$, and the remaining Lagrangian basis to the remaining
Z coordinates. Each nonpivot actual axis then becomes
$`Z_{s+j}\prod_iZ_i^{\Gamma_{ji}}`$.

Consequently, after absorbing this coordinate change into the common
Clifford C, the actual outer word is

```math
 A_\Gamma=\prod_{i=1}^sT(Z_i)^{\epsilon_i}
 \prod_{j=1}^{\delta}
 T\!\left(Z_{s+j}\prod_{i=1}^sZ_i^{\Gamma_{ji}}\right)^{\epsilon_{s+j}}.
```

No actual T factor has been replaced by rotations about a different
basis of its span. Axis signs are recorded in the orientations;
any resulting common outer scalar cancels between the actual inverse
and forward word. With $`H_s=\prod_{i=1}^sH_i`$, the middle and
complete word become

```math
 F=H_sD_pH_s,\qquad B=H_sA_\Gamma C,\qquad V=B^\dagger D_pB.
```

The signed parity polynomial p retains the literal middle scalar and
has the same weighted cubic form modulo eight as in Section 7.
The normal-form data $`s,\delta,\Gamma`$ and the orientations cost
$`O(s\delta+w)`$ bits.

### Every supported clean row has a uniform weight

For c=1, write
$`\Pi=BJJ^\dagger B^\dagger=(I+Q_c)/2`$, where
$`Q_c=BZ_cB^\dagger`$. A physical T band sends a Pauli to a literal
Hermitian Clifford, as in the
[native normal form](FOUR_LAYER_SCALAR_GAP.md#two-band-signed-gap-sources).
The conjugated band $`A_\Gamma`$ retains this property, and the
surrounding Cliffords preserve it. Thus $`Q_c`$ is a Hermitian Clifford.

For any fixed Clifford, all nonzero computational matrix entries have
one modulus $`2^{-h/2}`$ for an integer h. To see this, its zero
column is a stabilizer state, uniform in modulus on an affine support;
every other column is a Pauli translate of that state. Hermiticity
makes each diagonal entry of $`Q_c`$ real. If h=0, the projector
diagonal lies in $`\{0,1/2,1\}`$. If h is positive, every diagonal
entry of $`Q_c`$ has magnitude at most $`1/\sqrt2`$. Therefore

```math
 \Pi_{yy}\in\{0\}\cup[\kappa,1],
 \qquad \kappa=\frac{1-1/\sqrt2}{2}.
```

For c=0 the same assertion holds with $`\Pi=I`$. This is a
pointwise statement; the nonzero support may be non-affine, as in
the two-qubit example of Section 7.

### Dirty translations preserve that support

Keep the dirty-Pauli subspace $`\mathcal D_0`$ whose C-conjugates
commute with all q retained actual outer axes. It has dimension at
least $`2b-q`$. In the displayed coordinates their X masks vanish
on the first q wires, since those actual axes still span the first
q Z labels. Hence

```math
 Q_D=BDB^\dagger=H_sCDC^\dagger H_s
```

is a monomial Pauli. Its translation kernel has dimension at most
$`w-s`$: after imposing zero translation, only the Z labels after
the first s positions remain. Its translation image H satisfies

```math
 \dim H\ge(2b-q)-(w-s)=w-2(a+c)-\delta,
 \qquad k:=\mathrm{codim}\,H\le2(a+c)+\delta.
```

Every such $`Q_D`$ commutes with Pi because a dirty Pauli preserves
the initialized input code. Thus $`\Pi_{y+h,y+h}=\Pi_{yy}`$ for
every h in H. The set
$`\mathcal S=\{y:\Pi_{yy}\ne0\}`$ is a union of whole H cosets.
Its shape need not be affine.

Applying the completed return estimate twice, exactly as in Section 7,
gives

```math
 \|[D_p,Q_D]BJ\|_{\rm op}\le2\eta,
 \qquad
 |d_y-d_{y+h}|\sqrt{\Pi_{yy}}\le2\eta,
 \qquad d_y=\omega_8^{p(y)}.
```

On every supported row, distinct eighth roots would make the left
side at least $`2\sqrt\kappa\sqrt\kappa=2\kappa`$.
The strict error bound therefore forces exact equality
$`p(y+h)=p(y)\pmod8`$ on every supported H coset. Every h is the
translation of an actual dirty Pauli, so errors are not accumulated
along a chosen generating path. No initialized estimate is applied
after an unreturned prefix.

### Use one ambient quotient section

The translations in H have zero entries on the delta defect
coordinates $`s+1,\ldots,q`$: the first-q X masks were zero, and
$`H_s`$ leaves those defect positions unchanged. Thus H lies in
the coordinate space $`\mathcal E=\{h:h_{s+1}=\cdots=h_q=0\}`$.
Write

```math
 k_0=\mathrm{codim}_{\mathcal E}H=k-\delta\le2(a+c).
```

With the defect and remaining coordinates in their fixed order,
choose a rank-$`k_0`$ map $`R_0`$ on the remaining $`w-\delta`$
coordinates with kernel H, and its fixed Gaussian-elimination right
inverse $`L_0`$. The ambient quotient and section are

```math
 R(y)=(y_{\rm def},R_0y_{\rm rem}),\qquad
 L(t_{\rm def},t_0)=(t_{\rm def},L_0t_0).
```

All delta defect coordinates remain in the quotient; only their
identity embedding is implicit. R has rank k and kernel H. Define

```math
 \bar p(t)=p(Lt),\qquad p'(y)=\bar p(Ry),\qquad RL=I_k.
```

If y is supported, $`LRy`$ lies in its H coset and is also supported.
Exact phase constancy then gives $`p'(y)=p(y)\pmod8`$. Unsupported
rows of BJ are zero. Consequently

```math
 D_{p'}BJ=D_pBJ
```

exactly, even when p has different values off the initialized support.
A global linear section is sufficient; no list of the supported cosets
or separate support embedding is stored.

Record $`\Gamma`$, the outer orientations, the affine Pauli labels
of $`C\widetilde P_zC^\dagger`$, the fixed output image $`CSC^\dagger`$,
and the clean image $`CZ_cC^\dagger`$ when present. As in Section 7,
keep the original input phase digits separately from the Clifford
cocycle and add them modulo four during decoding; their carry need
not have quadratic digits. These probe data cost
$`O(w(r+1)+r^2)`$ bits. Record only $`R_0`$, using
$`O((w-\delta)k_0)=O(w(a+1))`$ bits, and the weighted cubic
$`\bar p`$ using $`O((k+1)^3)`$ bits. L follows from $`R_0`$ by
the fixed rule. This dense phase representation gives

```math
 \begin{aligned}
 O\bigl(s\delta+w(r+k_0+1)+r^2+(k+1)^3\bigr)
 =O\bigl(w(a+r+1)+s\delta+r^2+u^3\bigr).
 \end{aligned}
```

There is also a sparse phase representation at the actual count.
Each emitted middle T or inverse-T gate contributes one signed affine
parity to p, including the constant bit from its signed Pauli axis.
Restriction to $`y=Lt`$ leaves one signed affine parity in k variables,
which costs $`O(k+1)`$ bits. Thus the actual list costs
$`O(T_F(k+1))`$ bits. A separately retained diagonal Clifford phase
has even linear coefficients and quadratic coefficients divisible by
four modulo eight. Affine restriction preserves this form, so its
record costs $`O((k+1)^2)`$ bits. That term can be omitted for a pure
product of T bands, apart from a constant-size literal scalar record.
No arbitrary phase coefficient or uncharged T factor is supplied.

One mode bit selects the shorter phase representation. Its cost is

```math
 O\!\left(\min\{(k+1)^3,
                   T_F(k+1)+(k+1)^2\}\right).
```

Together with the embedding and probe data, this proves the stated
bound for $`L_{\rm prof}`$. The sparse list refers to the actual
emitted rotations; cancellation of their restricted functions does
not reduce the physical $`T_F`$ used in the resource comparison.

The decoder obtains Pi and the transported probes directly by
conjugating the recorded Pauli images through the known
$`H_sA_\Gamma`$, then uses the initialized trace formula in Section 7
with $`D_{p'}`$. It records neither a full Clifford tableau nor a
quadratic-size dirty-Pauli basis. The equality needed by that trace
holds on every initialized column. Arbitrary rejected-clean-sector
action is not part of this profile claim.

For a fixed allowed M, the cancelled factors, normal form, H, R and L
depend only on the outer word and allocation. An actual commuting band
with signed parity phase e updates

```math
 \bar p(t)\longmapsto\bar p(t)+e(Lt)\pmod8.
```

This updates the same constant, linear, quadratic and cubic coefficient
list in dense mode, or appends the actual restricted signed parities
in sparse mode. A fixed count cap can choose the mode in advance.
Alternatively, begin with the sparse list and convert to cubic
coefficients once that representation becomes shorter. The emitted
T count is nondecreasing under append, so no reverse conversion is
needed. A retained diagonal Clifford phase updates its quadratic
coefficient record. Intermediate words may fail return and differ
off the section. Only the final complete-return promise licenses
reconstructing their completed initialized profile. An insertion
outside M is outside this update rule.

### A quantitative obstruction when the defect grows

For the same Walsh-table reduction as in Section 7, take
$`N=2^r`$, $`w=O(\sqrt N)`$ and $`a=O(\log N)`$, with fixed
constants in those caps. With unrestricted middle count, the dense
record is $`o(N)`$ whenever $`\delta=o(N^{1/3})`$. With the paid
count $`T_F=O(\sqrt N)`$ and $`s\le w`$, the sparse record instead gives

```math
 L_{\rm prof}
   =O\bigl(\sqrt N(\log N+\delta+1)
            +(\log N+\delta+1)^2\bigr).
```

It is $`o(N)`$ whenever $`\delta=o(\sqrt N)`$. In either regime,
only $`2^{o(N)}`$ initialized profiles are possible, including a
fixed number of the mathematical input slices used in Section 7.
They cannot realize the robust signs of typical prescribed N-entry
tables under the complete-return promise.

The constants in these description bounds are uniform. For the paid
count, take $`w\le C_w\sqrt N`$, $`T_F\le C_T\sqrt N`$ and cap
the defect by $`\varepsilon\sqrt N`$. The leading code length is
bounded by a constant times
$`((C_w+C_T)\varepsilon+\varepsilon^2)N`$, plus $`o(N)`$.
A sufficiently small fixed epsilon makes this a fixed fraction of N.
Only an exponentially small fraction of all sign tables can then
occur. The dense count gives the same conclusion with a sufficiently
small constant multiple of $`N^{1/3}`$. Thus a typical qualifying
table requires, after cancellation of individually commuting outer
factors,

```math
 \begin{aligned}
 \delta&=\Omega(N^{1/3})
       &&\text{with unrestricted middle count},\\
 \delta&=\Omega(\sqrt N)
       &&\text{when }T_F=O(\sqrt N).
 \end{aligned}
```

These are necessary intersection sizes in every admissible
outer/middle representation. The defect is not a unitary invariant
under arbitrary resynthesis, and increasing it by harmless middle
padding does not establish a construction. The paid result is not a
growing native-depth lower bound: a wide outer band can already have
extensive defect. [Section 10](#terminal-quotient-all-defects) removes
that remaining defect dependence under the smaller fixed-error threshold
of [Section 9](#terminal-quotient-exact-return). Unmatched exterior
Cliffords and noncommuting middle insertions still require further arguments.
The theorem also does not count
raw decisions that leave arbitrary garbage or supply an efficient
native compiler.

The [four-wire exact fixture](../../tests/test_native_layer_count_distribution.py)
retains a one-clean projector with non-affine support, a middle phase
periodic only on that support, and a quotient agreeing on every
initialized column while differing on the rejected sector. It compares
the entire eight-member affine probe profile with the decoder and
retains the literal phase carry. The pointwise Clifford gap,
completion lemma, growing-defect count and actual-band update are
analytic.

<a id="terminal-quotient-exact-return"></a>

## 9. Complete return becomes exact at a fixed error

Retain the allocation and actual outer-band normal form of Section 8.
Write $`B=H_sA_\Gamma C`$, so
$`V=B^\dagger D_pB`$. The middle exponent p is weighted cubic modulo
eight, including its actual orientations and literal scalar. Put

```math
 \kappa=\frac{1-1/\sqrt2}{2},\qquad
 \eta_*=\frac{\kappa}{4\sqrt2}
       =\frac{\sqrt2-1}{16}.
```

Suppose the actual completed word satisfies

```math
 \|VJ-J(U\otimes I_b)\|_{\rm op}\le\eta\lt\eta_*.
```

Then there is a logical unitary $`U_*`$ such that

```math
 VJ=J(U_*\otimes I_b),\qquad
 \|U_*-U\|_{\rm op}\le\eta
```

exactly. This conclusion is independent of the crossing defect, width
and number of commuting middle bands. It concerns the initialized
sector; the rejected clean sector can have different dirty action.
In particular, its strict threshold holds when the actual initialized
error is at most $`2^{-L}`$ with $`L\ge6`$,
since $`\eta_*\gt1/64`$. This observation concerns the actual
returned-word error, before any additional loss in a frame-to-query reduction.
It asserts exact return to $`U_*`$, not exact equality to the promised U.

Use the full physical trace normalization

```math
 \|K\|_{2,\tau}^2=2^{-w}\mathrm{Tr}(K^\dagger K).
```

The normalized Choi vector $`|K\rangle\!\rangle`$ has this
Euclidean norm. For a Clifford it is a normalized stabilizer state:
its computational support is affine and its nonzero amplitudes have
equal modulus. These are the stabilizer facts of
[F44, Section V, Theorem 5(ii)](https://arxiv.org/pdf/quant-ph/0304125),
also used in the [four-layer Choi gap](FOUR_LAYER_SCALAR_GAP.md#a-gap-for-the-choi-vectors).
In affine coordinates their phases have the form

```math
 \omega_8^\gamma i^{\ell(t)}(-1)^{q(t)},
```

where the exponent is weighted quadratic, with even linear and
four-divisible quadratic coefficients modulo eight. For a Hermitian
Clifford the common phase is an eighth root. Indeed a nonzero matrix
entry and its transposed conjugate force the square of the common
phase to be a fourth root. The operators below are literal Hermitian
Clifford images, so no freely chosen continuous phase is supplied.

### Two elementary phase facts

A nonzero Boolean polynomial of degree at most d has support density
at least $`2^{-d}`$ on its binary domain. To prove this, choose a
variable on which it depends and write $`f=x_jg+h`$. The nonzero
polynomial g has degree at most $`d-1`$. Wherever g is one, the
two values of f obtained by varying $`x_j`$ differ. Induction,
starting with the constant-one polynomial, gives the bound.

For a weighted-cubic exponent

```math
 \begin{aligned}
 h(x)&=\gamma+\sum_i a_i x_i+
       2\sum_{i\lt j}b_{ij}x_ix_j\\
     &\quad+4\sum_{i\lt j\lt k}c_{ijk}x_ix_jx_k\pmod8,
 \end{aligned}
```

its three Boolean digits have degrees at most 1, 2 and 4. One direct
carry proof works in $`\mathbb F_2[t]/(t^8)`$. Choose nonnegative
coefficient representatives; coefficients below degree eight depend only
on the exponent modulo eight. The identity
$`(1+t)^n=\prod_j(1+t^{2^j})^{n_j}`$ for the binary digits of n
shows that the coefficient of $`t^{2^j}`$ in
$`(1+t)^{h(x)}`$ is digit j. A monomial $`x_I`$
with coefficient a contributes the factor

```math
 (1+t)^{a x_I}=1+x_I\bigl((1+t)^a-1\bigr).
```

Its first possible positive t-degree is at least 1, 2 or 4 for
$`|I|=1,2,3`$, respectively. Thus every term contributing to
the coefficient of $`t^k`$ has Boolean degree at most k.
Multilinear reduction cannot increase that degree. This proves the
digit bounds, including the possible degree-four high-bit carry.
Affine restriction preserves the weighted-cubic form, as in Section 7.

There is also a stronger average bound for a nonzero weighted-cubic
phase on an affine domain:

```math
 \mathbb E_x|1-\omega_8^{h(x)}|^2\ge2\kappa
 \quad\text{unless }h=0\pmod8\text{ identically}.
```

If h modulo two is nonzero, it is affine and takes an odd value on
at least half the domain. Each odd residue has phase energy at least
$`2-\sqrt2=4\kappa`$. If that parity vanishes, divide by
two. A nonzero next parity has degree at most two, density at least
one quarter, and phase energy at least two. If it also vanishes,
the remaining parity after division by four has degree at most three,
density at least one eighth, and phase energy four. The last two
cases give mean energy at least one half.

### A full-space Clifford commutator gap

For any Clifford Q, multiplication by $`D_p^\dagger`$ on the
right turns $`[D_p,Q]`$ into $`D_pQD_p^\dagger-Q`$.
On Q's affine Choi support S this multiplies its flat amplitudes by
$`\omega_8^{p(y)-p(y')}-1`$. The difference exponent is
weighted cubic after an affine parametrization of S. Consequently

```math
 \|[D_p,Q]\|_{2,\tau}^2
 =\mathbb E_{(y,y')\in S}
       |1-\omega_8^{p(y)-p(y')}|^2
 \in\{0\}\cup[2\kappa,\infty).
```

In particular, a nonzero commutator has operator norm at least
$`\sqrt{2\kappa}`$.

For zero clean inputs, every dirty Hermitian Pauli has a Hermitian
Clifford image $`Q_D=BDB^\dagger`$, because there is only one
actual outer T band. The completed-return bound gives
$`\|[D_p,Q_D]\|_{\rm op}\le2\eta`$. The gap therefore
forces all these commutators to vanish. In this zero-clean case the
original, weaker requirement $`\eta\lt\kappa`$ already suffices.

### One clean input returns exactly first

For one clean input, let $`Z_c`$ be its input Z and put

```math
 Q_c=BZ_cB^\dagger,\qquad
 \Pi=BJJ^\dagger B^\dagger=\frac{I+Q_c}{2}.
```

The completed approximation bounds clean leakage by eta. Write V
in its two terminal clean sectors. Unitarity gives equal norms for
the two off-diagonal blocks: their squared singular spectra are the
deficiencies of the occupied square block in its two multiplication
orders. Hence, on the entire physical space,

```math
 \|[V,Z_c]\|_{\rm op}\le2\eta,\qquad
 \|[D_p,Q_c]\|_{\rm op}\le2\eta.
```

The Hermitian Clifford $`Q_c`$ is covered by the full-space
gap. Thus $`[D_p,Q_c]=0`$ exactly. This first step alone
also holds under $`\eta\lt\kappa`$.

### A two-Clifford Choi gap on the occupied sector

The remaining step uses a gap for the sum of two normalized Clifford
Choi states u and v, with their literal eighth-root common phases.
Let h be weighted cubic on their ambient binary coordinates and set

```math
 f=(\omega_8^h-1)\frac{u+v}{2}.
```

Then

```math
 f=0\quad\text{or}\quad \|f\|^2\ge\frac{\kappa^2}{16}.
```

Here are all support cases. Let S and T be the affine supports of u
and v.

If their dimensions differ, the ratio of nonzero amplitude magnitudes
is a nontrivial integer power of $`\sqrt2`$. At every point of
either support the reverse triangle inequality gives, for that
component,

```math
 |u+v|\ge(1-1/\sqrt2)|u|=2\kappa|u|,
```

and likewise with v. If f is nonzero, h is nonzero on at least one
support. The average phase-energy bound on that support gives
$`\|f\|^2\ge2\kappa^3\ge\kappa^2/16`$.
This also covers a mismatch lying only in the larger support outside
the smaller one.

Now suppose both supports have dimension d. Disjoint supports give
the stronger bound $`\kappa/2`$ directly. Otherwise let
$`I=S\cap T`$.

If h is nonzero at a point of $`S\setminus I`$, choose an
affine Boolean function vanishing on I and equal to one at that
point. Multiply it by a digit of h nonzero there. The product is a
nonzero polynomial of degree at most five, is supported outside I,
and has density at least $`1/32`$ in S. Only u contributes
there. The phase energy is at least $`4\kappa`$ and the
squared amplitude of $`(u+v)/2`$ is $`2^{-d}/4`$,
so $`\|f\|^2\ge\kappa/32\ge\kappa^2/16`$.
The same argument applies to $`T\setminus I`$.

It remains that h vanishes on both supports outside I, while f is nonzero
at some point of I. On I, the equal-amplitude phase ratio $`\rho=v/u`$ has
a weighted-quadratic exponent
$`\gamma+2\ell+4q`$ modulo eight. Its non-cancellation
locus $`\rho\ne-1`$ is a union of supports of Boolean
polynomials of degree at most two. If gamma is odd, that locus is
all of I. If gamma is even, divide the exponent by two: its low bit
is affine and its high bit is quadratic. The ratio differs from
minus one when the low bit is one or the high bit is zero.

Choose such a non-cancellation witness at a point where f is nonzero,
and extend it to S by an affine retraction onto I. Multiply it by
a digit of h nonzero at that point. The latter vanishes outside I,
so the product remains supported on I. It is a nonzero polynomial
of degree at most six and therefore has density at least
$`1/64`$ in S. At every point of its support,

```math
 |1-\omega_8^h|^2\ge4\kappa,\qquad
 |u+v|^2\ge4\kappa\,2^{-d}.
```

Thus $`\|f\|^2\ge4\kappa^2/64=\kappa^2/16`$.
This argument also covers $`S=T`$.

### All initialized dirty commutators vanish

For a dirty Hermitian Pauli, abbreviate its image by
$`Q=Q_D`$. It commutes with $`Q_c`$, and both Q and
$`QQ_c`$ are Hermitian Cliffords. Exact clean return gives

```math
 [D_p,Q]\Pi D_p^\dagger
   =D_pQ\Pi D_p^\dagger-Q\Pi,\qquad
 Q\Pi=\frac{Q+QQ_c}{2}.
```

Its normalized Choi vector is precisely the preceding f, with u and
v the normalized Choi vectors of Q and $`QQ_c`$ and
$`h(y,y')=p(y)-p(y')`$. A nonzero occupied commutator
therefore has $`\|[D_p,Q]\Pi\|_{2,\tau}\ge\kappa/4`$.

The original completed-return estimate gives the opposite bound

```math
 \begin{aligned}
 \|[D_p,Q]\Pi\|_{2,\tau}
 &\le\sqrt{\frac{\mathrm{rank}\,\Pi}{2^w}}\,
       \|[D_p,Q]\Pi\|_{\rm op}\\
 &\le\sqrt2\,\eta\lt\frac{\kappa}{4}.
 \end{aligned}
```

Hence $`[D_p,Q_D]\Pi=0`$ for every dirty Pauli. Each
uses the same completed-return estimate; no error is accumulated
over a generating path.

Conjugating back, the exactly preserved occupied clean block commutes
with the full dirty matrix algebra. It is therefore
$`U_*\otimes I_b`$. Its unitarity follows from exact clean
return. The original approximation then gives
$`\|U_*-U\|_{\rm op}\le\eta`$, completing the claim.

<a id="terminal-quotient-all-defects"></a>

## 10. A short whole-profile description at every defect

Keep the grammar, allocation $`w=a+b+c`$, $`c\in\{0,1\}`$, actual axes,
literal phases, and affine probe family of Section 8. The allowed middle span
$`M`$ is fixed in advance for an insertion sequence. For every completed word
with exact initialized return to $`U_*`$, its entire initialized affine
probe profile has a description of length

```math
O\bigl(w(a+r+1)+(a+1)^3+r^2\bigr).
```

By [Section 9](#terminal-quotient-exact-return), the conclusion also holds
under the complete error bound $`\eta\lt\eta_*=(\sqrt2-1)/16`$.
It describes the actual initialized operation $`U_*`$, with
$`\|U_*-U\|_{\rm op}\le\eta`$.

This bound is independent of the original crossing defect and the number or
actual T-count of commuting middle bands. The decoder may take exponential
time. The phase record has a fixed pullback update under each actual allowed
middle band. That record is defined through intermediate words that fail
return; only the final return licenses its whole-profile interpretation.

### First quotient and a completion with maximal intersection

Apply Section 8's fixed quotient to the original normal form
$`B_1=H_{s_1}A_1C_1`$. Let $`L_{A,1}`$ be the retained outer-axis span and
let $`E_1`$ be the original intersection, of dimension $`\delta_1`$. In the
first canonical coordinates, $`E_1`$ is the span of the defect Z coordinates.
The first quotient has the form

```math
R_1y=(y_{\rm def},R_{01}y_{\rm rem}),\qquad
\mathrm{rank}R_{01}=k_{01}\le2(a+c).
```

With its fixed section $`L_1`$, replace the middle phase by
$`p_1'(y)=p_1(L_1R_1y)`$. Section 8 proves equality on every initialized
column. Thus the replaced completed word still has exactly the same initialized
action $`J(U_*\otimes I_b)`$.

The quotient replacements below are semantic surrogate operators used for
initialized-column equalities and the description argument. No new paid native
implementation or resource count is assigned to them. The weighted-cubic
phase algebra used in Section 8 applies to these surrogates directly.

Define the fixed isotropic allowed span

```math
M_1'=H_{s_1}\{Z^{R_1^{\mathsf T}t}:t\in\mathbb F_2^{\delta_1+k_{01}}\}H_{s_1}.
```

The replaced middle belongs to this span. A weighted cubic can be
written as a finite sum of signed parity phases: use
$`2xy=x+y-(x\oplus y)`$ and the corresponding three-variable
identity for $`4xyz`$. Thus it lies in the same algebraic middle
class, with no resource bound asserted for such a replacement. The identity
defect rows are exactly the commuting outer directions $`E_1`$. Only the $`k_{01}`$
remaining rows can pair nontrivially with $`L_{A,1}`$, and

```math
h:=\mathrm{rank}\bigl(\omega|_{L_{A,1}\times M_1'}\bigr)
\le k_{01}\le2(a+c).
```

This is a pairing-rank assertion. It does **not** assert that the intrinsic
parameter $`\dim L_{A,1}-\dim(L_{A,1}\cap M_1')`$ is small when $`M_1'`$
is nonmaximal.

To obtain the needed normal form, put
$`K_A=L_{A,1}\cap(M_1')^\perp`$. The sum $`M_1'+K_A`$ is isotropic.
Choose a Lagrangian completion $`L_{F,2}`$ containing that sum. Then

```math
L_{A,1}\cap L_{F,2}=K_A.
```

Indeed the inclusion from right to left is by construction; the reverse follows
because every vector of $`L_{F,2}`$ commutes with $`M_1'`$. Thus crossing
against this completion has rank exactly $`h`$. This deliberately maximizes
the completion intersection, rather than minimizing it as in Section 8's
intrinsic-defect presentation.

Cancel each individual actual outer factor that commutes with $`M_1'`$.
Such an axis lies in $`K_A\subseteq L_{F,2}`$, hence it also commutes with
the entire padded allowed span $`L_{F,2}`$. Cancellation therefore remains
valid for every phase in that fixed span. Removing these radical axes does not
change the image of the pairing map or its rank $`h`$.

Use the actual-axis normal-form argument on the remaining independent outer
axes, now against $`L_{F,2}`$. Write their number as $`q_2=h+\Delta`$.
After absorbing the coordinate change into $`C_2`$, their actual word is

```math
A_2=\prod_{i=1}^hT(Z_i)^{\epsilon_i}
\prod_{j=1}^{\Delta}
T\!\left(Z_{h+j}\prod_{i=1}^hZ_i^{\Gamma_{ji}}\right)^{\epsilon_{h+j}}.
```

The original rotations and their actual inverses are preserved. The completion
defect $`\Delta`$ may be large, but $`h\le2(a+c)`$, so even the uncompressed
matrix $`\Gamma`$ has only $`O(w(a+c))`$ bits.

Every choice in this paragraph depends only on the original outer word,
allocation, and fixed allowed middle span. The first quotient, $`M_1'`$, the
completion, cancellations, and actual-axis normal form are all independent of
the current phase polynomial.

### A second fixed quotient

Use the padded fixed allowed middle $`L_{F,2}`$, which is Lagrangian, in
Section 8 again. Its normal form is

```math
V_2=C_2^\dagger A_2^\dagger H_hD_{p_2}H_hA_2C_2.
```

The second quotient has

```math
R_2y=(z,R_{02}y_{\rm rem}),\qquad
z\in\mathbb F_2^\Delta,\qquad k_{02}:=\mathrm{rank}R_{02}\le2(a+c).
```

Replace $`p_2`$ by $`p_2'(y)=\bar p_2(z,R_{02}y_{\rm rem})`$ using the
fixed second section. This again leaves every initialized column unchanged.
Write the resulting completed word as $`V_3`$. It has
$`V_3J=J(U_*\otimes I_b)`$ exactly.

The defect Paulis $`Z_{\rm def}^v`$, $`v\in\mathbb F_2^\Delta`$, commute
with $`A_2`$, $`H_h`$, and the middle. Their original-input images

```math
E(v)=C_2^\dagger Z_{\rm def}^vC_2
```

therefore commute with the whole completed word.

### A conserved dirty eigenspace leaves a small defect slice

Let $`K\le\mathbb F_2^\Delta`$ be the kernel of the map taking $`E(v)`$
to its logical and clean Pauli labels. Equivalently, keep the defect Paulis
commuting with all $`2(a+c)`$ logical and clean Pauli generators. Then

```math
d:=\dim K\ge\Delta-2(a+c),\qquad
\ell:=\Delta-d\le2(a+c).
```

For every $`v\in K`$, $`E(v)`$ is a signed Pauli acting only on the dirty
register. This map is injective on binary labels: a nonzero canonical Z label
cannot become a scalar under Clifford conjugation. The literal operators form
an abelian group without $`-I`$, since they are conjugates of the standard
Z group. Their common +1 dirty eigenspace is therefore nonempty and has
dimension $`2^{b-d}`$.

This is a mathematical restriction used to describe an exactly returned
logical operation. It is not a supplied clean resource, an implementation
step, a reset, or a postselection claim.

In the canonical coordinates its sector is simply

```math
z\in K^\perp.
```

Choose a fixed full-column-rank generator matrix
$`L_z\in\mathbb F_2^{\Delta\times\ell}`$ for $`K^\perp`$, and write
$`z=L_zt`$. This costs $`O(w(a+c))`$ bits. No full
$`\Delta\times\Delta`$ change-of-basis matrix is recorded. Let $`\iota`$
be the computational isometry substituting this linear section while leaving
the nondefect coordinates fixed.

Every logical Pauli image, the clean Pauli image, the retained outer word and
the surrogate middle preserve the sector. For a preserving Pauli its defect X mask belongs to
$`\mathrm{im}L_z`$. A fixed Gaussian-elimination left inverse recovers
the corresponding t translation; its defect Z mask restricts by
$`z_{\rm mask}\mapsto L_z^{\mathsf T}z_{\rm mask}`$. Thus its restricted
matrix is a Pauli with an explicitly determined literal phase.

Under this restriction the outer word becomes a diagonal weighted cubic
$`A_s=D_\alpha`$ depending on only the h pivot bits and the $`\ell`$ free
defect bits. Each actual outer T parity has been restricted before its
coefficients are combined modulo eight. Therefore

```math
\alpha\text{ has }h+\ell\le4(a+c)\text{ variables}.
```

The twice-quotiented middle restricts to

```math
\beta_s(t,v)=\bar p_2(L_zt,v),\qquad v=R_{02}y_{\rm rem},
```

with $`\ell+k_{02}\le4(a+c)`$ variables. Both phase polynomials retain
their literal constants and have dense weighted-cubic descriptions of length
$`O((a+1)^3)`$. Dense storage here is a description of the restricted
operator; it does not replace the original native word or claim a cheap
physical synthesis of the coefficients.

The restricted central word is explicitly

```math
W_s=D_\alpha^\dagger H_hD_{\beta_s(t,R_{02}y_{\rm rem})}H_hD_\alpha.
```

### Factor the original dirty trace before selecting the slice

Use unsigned XZ monomials to avoid concealing phases during tensor
factorization. Write

```math
\begin{aligned}
P_z&=i^{\phi(z)}P_a(z)\otimes P_b(z),\\
S&=i^{\phi_S}S_a\otimes S_b\otimes S_c.
\end{aligned}
```

If the clean X mask of $`S_c`$ is nonzero, every initialized coefficient is
zero. Otherwise the clean expectation is one. Exact return gives

```math
\begin{aligned}
\beta(z)&=i^{\phi(z)+\phi_S}
\tau_b(P_b(z)S_b)\,\alpha_L(z),\\
\alpha_L(z)&=\tau_a\bigl(P_a(z)U_*^\dagger S_aU_*\bigr).
\end{aligned}
```

The dirty trace is zero unless both binary Pauli labels match. When they
match, it is the directly computable XZ multiplication sign
$`(-1)^{z_b(z)\cdot x_{S,b}}`$. This matching condition concerns the
original dirty labels and costs $`O(w(r+1))`$ bits to record. Arbitrary
dirty probes are therefore handled before selecting the mathematical sector.

The surviving logical coefficient can be evaluated on any nonempty dirty
eigenspace because the actual returned operation is $`U_*\otimes I_b`$.
Record the affine Pauli images
$`C_2(P_a(z)\otimes I)C_2^\dagger`$, the fixed image
$`C_2(S_a\otimes I)C_2^\dagger`$, and $`C_2Z_cC_2^\dagger`$ when c=1.
Restrict them through $`\iota`$ to $`\mathcal P_s(z)`$,
$`\mathcal S_s`$, and the clean image defining $`\Pi_s`$.
For c=0 set $`\Pi_s=I`$. The decoder evaluates

```math
\alpha_L(z)=
\frac{\mathrm{Tr}\bigl(
\Pi_s\mathcal P_s(z)W_s^\dagger\mathcal S_sW_s\bigr)}
{\mathrm{Tr}\Pi_s}.
```

The denominator normalizes the logical register and all remaining dirty
coordinates. No remaining dirty-Pauli basis or full Clifford tableau is
needed. The selected group is purely dirty, has rank d, and has a nonzero joint
+1 space. Its restriction is independent of the c clean constraints. Hence

```math
\mathrm{Tr}\Pi_s=2^{w-d-c}=2^{a+b-d}\gt0.
```

Record the original literal input phase digits separately from the Clifford
cocycle of the logical Pauli images, then perform their modulo-four additions
in the decoder. No claim is made that the combined high phase bit remains
quadratic; the existing carry counterexample still applies. The separate
phase records cost $`O(r^2)`$.

### Description length and the fixed actual-band update

The record comprises the original matching data and phases, the needed
logical/output/clean Pauli images, the small-rank embeddings $`L_z`$ and
$`R_{02}`$, dimensions and orientations as needed, and the two dense cubic
phase records. Its length is

```math
O\bigl(w(a+r+1)+(a+1)^3+r^2\bigr).
```

All coordinate, quotient, completion, and eigensector choices are fixed by the
original outer word, input allocation, and original allowed middle span.
They do not depend on the current middle polynomial. Composition of the two
quotient sections, the fixed commuting-coordinate map, and the defect section
is a fixed affine pullback. An actual added band with signed parity phase e
updates only the middle cubic record by the pullback of e, with constants and
orientations retained. A band in the original fixed allowed span always maps
into the fixed padded second span. Intermediate words need not return; the
decoder's equality is asserted only for a completed word with return.

For a fully explicit input convention, give actual band phases in the fixed
original commuting coordinates, as in Section 8, and record the composed
affine map rather than a second large basis tableau. If the original
commuting coordinate dimension is $`m\le w`$, it has the form

```math
\begin{gathered}
\lambda_0+\Lambda(t,v),\qquad
\Lambda\in\mathbb F_2^{m\times(\ell+k_{02})},\\
\ell+k_{02}\le4(a+c).
\end{gathered}
```

The map sends the small variables into the original commuting coordinates;
the phase pullback goes in the opposite direction. This composite map need not
be injective; it supplies the arguments of the actual band phase. The explicit update is

```math
\beta_s(t,v)\longmapsto\beta_s(t,v)
 +e\bigl(\lambda_0+\Lambda(t,v)\bigr)\pmod8.
```

More explicitly, let $`\theta`$ be the fixed affine map taking second
diagonal coordinates to the first quotient's commuting eigenbits. With
$`L_2`$ the second quotient section, the retained phase is

```math
 \beta_s(t,v)=p_1\!\left(L_1\theta\!\left(L_2(L_zt,v)\right)\right).
```

The composition inside $`p_1`$ is the displayed affine map. If phases
are supplied in the original full diagonal basis, take $`m=w`$.
The affine shift retains the signs introduced by the fixed Clifford changes
of commuting generators. This matrix and constant cost $`O(w(a+1))`$ bits,
already included above. Intermediate large coordinate maps are composed before
encoding; they are not separately stored.

At $`N=2^r`$, $`w=O(\sqrt N)`$, and $`a=O(\log N)`$, the length is
$`o(N)`$. Thus this full matched-outer/commuting-middle family has only
$`2^{o(N)}`$ initialized profiles, at all crossing defects and even without
a cap on the middle T count. It cannot realize the robust signs of typical
prescribed N-entry tables. This closes the extensive-defect escape within
the stated grammar. It does not extend the update to noncommuting insertions,
remove the matching exterior restriction, or prove a growing unrestricted
native-depth bound.

### Large actual axis records can remain invisible to every initialized probe

Complete return does not force the raw axis matrix to be short. For
$`m\ge1`$, take m pivot wires x, m defect wires z and one clean wire c,
with optional logical spectators. Let every row of
$`\Gamma\in\mathbb F_2^{m\times m}`$ be nonzero and use the actual axes

```math
 Z_{x_i},\qquad Z_{z_j}\prod_i Z_{x_i}^{\Gamma_{ji}}.
```

They are one native band: conjugating the single-wire T band by the
CNOT network from x to z gives exactly these independent axes. Set
$`C=I`$ and

```math
 \begin{gathered}
 p(x,z,c)=4c\sum_{i=1}^m x_i z_i\pmod8,\\
 F=H_xD_pH_x,\qquad V=A_\Gamma^\dagger F A_\Gamma.
 \end{gathered}
```

All outer factors and $`H_x`$ preserve c. On clean zero, $`D_p=I`$,
so $`VJ=J`$ for every Gamma. The middle axes span
$`M=\langle X_{x_i},Z_{z_i},Z_c\rangle`$. Every actual outer axis
crosses M, and $`s=\delta=m`$. Thus
$`(2^m-1)^m=2^{\Theta(m^2)}`$ different raw matrices give the same
initialized operation and every profile.

On the active 2m+1 wires, the middle has no nonzero translation period. A translation
$`(\alpha,\beta,\gamma)`$ with $`\gamma=1`$ fails already on c=0.
For $`\gamma=0`$ its phase difference is

```math
 4c\bigl(\alpha\cdot z+\beta\cdot x+\alpha\cdot\beta\bigr)\pmod8,
```

which vanishes identically only when $`\alpha=\beta=0`$. The Pauli
centralizer of $`D_p`$ on those wires is exactly the diagonal Lagrangian.
Optional spectator wires add their full Pauli space to the centralizer.
In either allocation, a representation in a commuting span of dimension
less than 2m+1 would make that span's symplectic orthogonal too large
to fit in this centralizer. The extensive defect is therefore not harmless
middle-span padding.

The seven-parity emission of each CCZ gives $`T_F=7m`$,
total $`T=11m`$, width $`2m+1`$ before logical spectators, and
$`G=4|\Gamma|+O(m)`$. These are actual gate costs; no small physical
synthesis is inferred from the constant initialized profile. The control
explains why the theorem compresses the joint returned profile rather than
trying to bound raw outer-axis information.

The [exact fixtures](../../tests/test_native_layer_count_distribution.py)
check phase-digit carries, coherent cancellation on an occupied sector,
and the original dirty-trace filter before a conserved slice, retaining
actual native inverses and a fixed-section band update. The uniform
two-Clifford gap, two quotient reductions, all-size control and profile
count are analytic. This closes the extensive-defect regime within the
matched-outer commuting grammar. The next section tests a noncommuting
extension, including coverage of arbitrary Clifford boundaries; the general
native-depth frontier is unchanged.

<a id="two-level-terminal-recurrence"></a>

## 11. Two noncommuting levels do not preserve the current short-record proof

The unrestricted observable problem has a matched nested representation, with
paid inverse and error costs. Its exact path record updates through any number
of actual bands, but the available description bound is not sublinear at the
square-root count and width budgets. The stronger structure used in Sections
9–10 fails already at two noncommuting levels: a transported Pauli can leave
every finite Clifford-hierarchy level, and a completed exactly returned word
can lose every nonidentity conserved pure-dirty Pauli.

These are failures of the proposed invariant, not of terminal-conditioned
compression in general. In particular, the centralizer controls implement identity
on the initialized code and have trivial initialized profiles. Pause direct
iteration of the Clifford-gap and conserved-Pauli-slice proof. An iterative
surrogate must preserve its relation to the actual transformed code under the
proposed update. A direct completed-word profile cover need not provide an
intermediate substitution rule.

### Every returned logical probe has a nested observable echo

Let W be any native word on $`w=a+b+c`$ wires, with $`c\in\{0,1\}`$, and
let J append its clean zeros. Suppose only the finished word satisfies

```math
 \|WJ-J(U\otimes I_b)\|_{\rm op}\le\eta.
```

Choose the single-wire logical output $`S=Z_t`$ and set
$`O=W^\dagger S W`$. The actual inverse has the same initialized error:
with $`A=U\otimes I_b`$,
$`W^\dagger J-JA^\dagger=W^\dagger(JA-WJ)A^\dagger`$.
Since S preserves the initialized code, replacing the two actual calls gives

```math
 \|OJ-J((U^\dagger Z_tU)\otimes I_b)\|_{\rm op}\le2\eta.
```

Only unitaries propagate the error vectors; no initialized estimate is applied
to leaked input. This includes arbitrary dirty inputs and external references.
If W has resources $`(T,G,d,w)`$, the literal echo has
$`T_O=2T`$, $`D_{T,O}\le2d`$, the same width, and
$`G_O\le4G+2`$: reverse every native gate, emit each inverse elementary
phase gate as $`S^3`$, and emit the inserted Z as two S gates. This is an actual
circuit bound, not a free inverse or extra clean allocation.

Write the original word as $`W=C_dT_dC_{d-1}\cdots T_1C_0`$, with
matrix products acting rightmost first. Pull the Clifford walls to the left:

```math
 \begin{gathered}
 D_j=C_{j-1}\cdots C_0,\qquad E_j=D_j^\dagger T_jD_j,\qquad
 C_{\rm tot}=C_d\cdots C_0,\\
 W=C_{\rm tot}E_d\cdots E_1,\qquad
 O=E_1^\dagger\cdots E_d^\dagger P E_d\cdots E_1,\qquad
 P=C_{\rm tot}^\dagger Z_t C_{\rm tot}.
 \end{gathered}
```

Each $`E_j`$ retains the actual independent signed axes of one native band.
The central signed Hermitian Pauli P costs O(w) bits. No independent exterior
Clifford tableau is needed for this observable representation. All original
walls remain paid in the physical word. Thus arbitrary original boundaries
are covered; the remaining issue is composite outer depth. Return of O is a
terminal consequence of W's return, not a promise for any inner nested word.

### The exact joint update closes, but its current size bound is too large

Relabel the outside-conjugation order as $`F_1=E_d,\ldots,F_d=E_1`$ and
define $`Q_0=P`$, $`Q_j=F_j^\dagger Q_{j-1}F_j`$. Use the literal XZ
section of Section 1 and write $`Q_j=\sum_q c_j(q)\sigma_q`$. For the
actual axis matrix $`A_j`$, activation vector $`\alpha_j(q)`$, and the
literal band phase $`\Phi_j(q,u)`$ with the inverse orientation, the update is

```math
 c_j(q')=\sum_{\substack{q,u:\ q'=q+A_ju\\u\le\alpha_j(q)}}
 c_{j-1}(q)\,2^{-|\alpha_j(q)|/2}i^{\Phi_j(q,u)}.
```

This includes all histories reaching the same label before taking any trace
or norm. At the first two levels, a history $`(u,v)`$ has label
$`p+A_1u+A_2v`$, with

```math
 \alpha_2(p+A_1u)=\alpha_2(p)+M_{21}u,\qquad
 (M_{21})_{ki}=\omega((A_2)_k,(A_1)_i).
```

Its coefficient is the product of the two displayed band factors, with the
second phase evaluated at $`p+A_1u`$. All colliding pairs are summed. In
particular, replacing the first packet by an independent distribution or
discarding its phases is not this update.

Store the signed actual axes in one physical frame, their band delimiters,
P, the affine terminal probe labels, and their separate literal phase records.
For an r-bit affine probe family as above, this gives the exact bound and
capacity update

```math
 \begin{aligned}
 B_j&=O\bigl(w(T_{\le j}+r+1)+r^2\bigr),\\
 B_{j+1}&\le B_j+O(wt_{j+1}),\qquad
 T_{\le j}=\sum_{i\le j}t_i.
 \end{aligned}
```

The second line describes an appendable encoding with fixed seed P and
terminal probe coordinates; it is not a recurrence for minimum description
length. If a new boundary Clifford changes that frame or seed, first recode
the axes and endpoints.
The resulting size bound does not assert that the new Clifford action can be
transmitted to the previous record in $`O(wt_{j+1})`$ bits or applied
physically for free. Compute Pauli products and their signs from the recorded
labels. With one clean bit,
the initialized trace is the sum of the two full-space Pauli contractions
coming from $`I+Z_c`$; no clean-projector term may be dropped. This is a joint
record with the actual terminal probes, rather than separately compressed
prefix and suffix packets. Its decoder may take exponential time.

Alternatively, applying Section 2 from scratch to the completed contraction
gives $`O(T^2+(r+1)T+r^2)`$ bits, using at most two clean-projector terms.
That terminal encoding is not asserted to have the append rule above.
Neither available bound is o(N) when $`T,w=\Theta(\sqrt N)`$ and
$`r=O(\log N)`$. This is a limit of the proved upper bounds, not an
$`\Omega(N)`$ lower bound on terminal-conditioned descriptions.

The exact update adds no error. If a replacement update approximates the
current operator in normalized Hilbert–Schmidt norm with new error at most
$`\delta_j`$ after exact conjugation, the cumulative error satisfies
$`e_j\le e_{j-1}+\delta_j`$. Compression by J increases that norm by at
most $`2^{c/2}`$, and projection onto an orthonormal probe family is
contractive. This supplies error bookkeeping, not a small encoding or the
fixed nonzero gap required to reuse Section 9. The additive bound concerns
whole-operator error; it does not follow for a record that approximates only
the previous terminal profile.

### A one-wire second-level image leaves every finite hierarchy level

Use the literal native convention
$`T_P=e^{i\pi/8}e^{-i\pi P/8}`$, so $`T_Z=T`$ and $`T_X=HTH`$.
The two nested images are

```math
 q_1=T_X^\dagger ZT_X=\frac{Y+Z}{\sqrt2},\qquad
 q_2=T_Z^\dagger q_1T_Z=\frac{Z}{\sqrt2}+\frac{X+Y}{2}.
```

The first is a Hermitian Clifford: it sends $`(X,Y,Z)`$ to
$`(-X,Z,Y)`$. For the second, define eight Hermitian involutions

```math
 q_{\alpha,\beta,\gamma}
 =\frac{\alpha Z}{\sqrt2}+\frac{\beta X+\gamma Y}{2},\qquad
 \alpha,\beta,\gamma\in\{\pm1\}.
```

No member is a Pauli, and direct multiplication gives the closed identity

```math
 q_{\alpha,\beta,\gamma}Xq_{\alpha,\beta,\gamma}
 =q_{\alpha\beta,-1,\beta\gamma}.
```

Define $`\mathcal C_1`$ as the Pauli group up to scalar and
$`\mathcal C_{k+1}`$ by conjugation of each Pauli into $`\mathcal C_k`$.
If any family member belonged to a finite $`\mathcal C_k`$, repeated use
of the identity would produce a family member in $`\mathcal C_1`$, a
contradiction. Thus $`q_2`$ is outside every finite level. Clifford changes
of coordinates preserve each hierarchy level, so changing the Pauli frame
does not repair this premise.

Consequently the Hermitian-Clifford comparison used by Section 9 cannot be
iterated by assigning a larger finite hierarchy level at each new band. This
does not say that every possible phase or path representation fails. In
particular, lack of a flat representation in one chosen basis would not be
a basis-independent obstruction; it is not used here.

### Exact terminal return does not preserve an extensive Pauli symmetry

For arbitrary $`b\ge1`$, take b dirty wires and one clean wire c. Put

```math
 \begin{gathered}
 F=\prod_{i=1}^b\mathrm{CZ}_{c,i}
   =|0\rangle\langle0|_c\otimes I
    +|1\rangle\langle1|_c\otimes Z^{\otimes b},\\
 E_X=\bigotimes_{i=1}^bT_{X_i},\qquad
 E_Z=\bigotimes_{i=1}^bT_{Z_i},\\
 V_1=E_X^\dagger F E_X,\qquad V_2=E_Z^\dagger V_1E_Z.
 \end{gathered}
```

The same arbitrary-band conjugation update gives
$`V_j=\mathrm{diag}(I,q_j^{\otimes b})`$ in the clean basis.
Both $`V_jJ=J`$ exactly on arbitrary dirty and reference inputs. The
central F is Clifford and diagonal. The words have respectively 2b and 4b
actual T gates, two and four displayed T bands, and 7b elementary Clifford
gates when each CZ is emitted as H–CNOT–H. The Z band commutes with F but
does not commute with its first conjugate; these are two noncommuting levels.

For $`V_1`$, the pure-dirty Pauli centralizer consists of
$`\{X^v:|v|\text{ is even}\}`$, of binary rank $`b-1`$. Indeed each
local $`q_1`$ has nonzero Y and Z coefficients, so a commuting Pauli has
only I or X factors, with an even number of X factors. For $`V_2`$, the
expansion of $`q_2^{\otimes b}`$ has a nonzero coefficient on every word
in $`\{X,Y,Z\}^b`$. Holding all sites but one fixed shows that a commuting
Pauli must have identical commutation signs against X, Y and Z on each
site. Only I has that property. Thus the pure-dirty centralizer is trivial.

The full physical Pauli centralizer of $`V_2`$ is exactly
$`\langle Z_c\rangle`$, modulo scalar. A clean-diagonal Pauli reduces to
the dirty test just given. A clean-flipping Pauli would require an invertible
dirty Pauli R to satisfy $`R=Rq_2^{\otimes b}`$, hence
$`q_2^{\otimes b}=I`$, which is false. Logical spectators only add their
own full Pauli spaces. The small centralizer dimension is invariant under
Clifford coordinate changes. Exact terminal return therefore does not force
the large full-space Pauli subgroup needed for a direct conserved-slice update.

This example also occurs in the universally covering observable class. Add
one logical target $`\ell`$. Let R toggle it by
$`c\,\bigoplus_i y_i`$: compute the dirty parity into the first dirty
wire, apply one exact Toffoli controlled by that wire and c, and uncompute.
With $`K=E_XE_Z`$ and $`W=K^\dagger R K`$,

```math
 WJ=J,\qquad W^\dagger Z_\ell W=Z_\ell\otimes V_2.
```

The native W uses $`4b+7`$ T gates, $`6b+6`$ elementary Clifford gates,
width $`b+2`$, and T-depth at most nine using the seven-T Toffoli word.
Its literal observable echo uses $`8b+14`$ T gates,
$`12b+14`$ Clifford gates and depth at most eighteen. The full physical
Pauli centralizer of that observable is
$`\langle Z_\ell,Z_c\rangle`$: its clean-zero block forces the logical
Pauli to commute with $`Z_\ell`$, its clean-one block gives the same dirty
test, and a clean flip would require $`q_2^{\otimes b}=\pm I`$.
All resources are linear in b; the bare $`V_2`$ is not itself a nontrivial
Pauli echo, since its normalized trace is 1/2. The logical-target lift avoids
that trace mismatch without assuming any additional clean input.

The conserved subgroup in Section 10 belongs to a semantic surrogate, which
may change the rejected clean sector. These examples do not exclude such a
new surrogate: identity already represents both initialized operations. They
exclude inferring the same physical Pauli-slice premise from terminal return
alone at the second actual level.

### Same-code surrogate equalities need a new compatibility argument

Even exact equality on all initialized columns is not by itself preserved by
an arbitrary change of exterior word. With one clean c and one logical
$`\ell`$, take $`W_0=I`$ and $`W_1=\mathrm{CNOT}_{c\to\ell}`$.
Both $`W_iJ=J`$, and their observables
$`O_0=Z_\ell`$, $`O_1=Z_cZ_\ell`$ obey $`O_iJ=JZ_\ell`$.
Conjugate both compilers by the same permitted Clifford $`X_c`$.
The new words again return all work exactly, with logical actions I and
$`X_\ell`$. Their actual observable echoes are $`X_cO_iX_c`$, since
$`X_c`$ commutes with $`Z_\ell`$. On J they are respectively
$`+Z_\ell`$ and $`-Z_\ell`$, giving coefficients +1 and -1 for input
probe $`Z_\ell`$. Optional dirty wires remain arbitrary spectators.

Thus substituting an arbitrary same-code representative and then wrapping it
with a new outer word is unsound. Section 10's fixed allowed-span update has
its own compatibility proof; this counterexample does not invalidate it or
assert that its particular stored records coincide. A new terminal-conditioned
surrogate may depend on the actual future transformed code. It must establish
that dependence and its description cost, rather than silently reusing an
equality proved only on the previous code.

### The fixed-accuracy target and the continuation decision

For the [deepest-corner frame](BOOLEAN_QUERY_FRAME_REDUCTION.md#1-a-legal-complete-frame-subfamily),
$`U_f^\dagger Z_tU_f=(-1)^{f(x)}Z_t`$ directly. With s address bits and
one logical target, its table size is $`M=2^s=N/2`$ when $`N=2^{s+1}`$
is the frame dimension. Use the orthonormal
Walsh probes $`P_z=Z_{\rm addr}^zZ_t`$ on the initialized space, and put
$`\beta_W(z)=\tau_{a+b}(P_zJ^\dagger OJ)`$. The echo error and Bessel's
inequality give

```math
 \sum_z|\beta_W(z)-\widehat{(-1)^f}(z)|^2\le4\eta^2.
```

By Parseval, a whole-profile description with additional normalized
$`L^2`$ error delta gives a decoded real function approximating the sign
table with error at most $`\varepsilon=2\eta+\delta`$, taking the real
part if needed. Threshold it at zero, with a fixed choice at equality. Every wrong sign contributes at least
one to squared error. If $`\varepsilon\lt1/\sqrt2`$, wrong signs occupy
at most $`\varepsilon^2M`$ table entries. A Hamming-ball
count then bounds the tables covered by each decoded profile by
$`2^{M H_2(\varepsilon^2)+o(M)}`$, with binary entropy $`H_2`$. Hence
an $`o(N)=o(M)`$-bit record would exclude typical tables at this tolerance. At
$`L\ge6`$, one may take $`\eta\le1/64`$ and $`\delta=1/4`$, giving
$`\varepsilon\le9/32`$. This reduction does not invoke the smaller
Section 9 threshold for the doubled-error echo.

**Decision.** Coverage, an exact coherent update, and error bookkeeping are
available. A qualifying description-length recurrence is not. The inherited
Clifford-gap premise and the physical conserved-Pauli premise do not survive
the second level, and same-code replacement alone cannot repair them. Stop
direct iteration of those premises. Reopening this iterative branch requires
a specified record and an identified source of sublinear information savings.
Any terminal surrogate used by its update must respect the actual transformed
code and suffix, with length and error bounds on a stated depth range and no
return promise for inner words. A direct terminal whole-profile covering
argument may instead depend on the actual completed word and suffix without
an appendable record. Either proposal must remain consistent with the known
general upper construction wherever its resource constants and depth range
include that construction. A compatible joint observable/code record is a
reopening condition, not an established compression mechanism. No growing
general depth bound, nor impossibility of a different compression, follows here.

The [bounded exact fixtures](../../tests/test_native_layer_count_distribution.py)
check the signed one-wire identity, the one- and two-dirty-wire returned blocks
and Pauli centralizers, a literal logical-target lift with its native ledger,
and the same-code Clifford counterexample. The hierarchy induction, all-size
centralizer proof, universal echo reduction and description/error bounds are
analytic.

<a id="causal-cones-of-returned-probes"></a>

## 12. Large causal cones for individual returned probes

Let $`M=2^a=N/2`$ be the size of the typical deepest-corner table,
and fix $`\eta\le1/64`$. Allow any fixed polynomial bound on the
number k of clean inputs. With probability $`1-e^{-\Omega(M)}`$
over the uniform table, the statements below hold simultaneously for
every completed approximating word V and its actual inverse. Width,
Clifford interlayers and address motion are arbitrary in the proof.

Put the logical target in its Y eigenbasis by a fixed endpoint
Clifford, pull the physical Clifford walls to the output, and write
$`V=C E_q\cdots E_1`$. Each $`E_i`$ is the actual signed Pauli
rotation through $`\pi/8`$ with axis $`A_i`$, up to a scalar that
cancels in conjugation. Gates in a native band commute; fix any order
within that band. For a clean-preserving Hermitian Pauli P, form the
directed graph with an edge $`i\to j`$ when $`i\lt j`$ and
$`\omega(A_i,A_j)=1`$. Start from all i with $`\omega(P,A_i)=1`$.
Let $`I_P`$ be their forward closure, and let q_P be its number of
occurrences, $`q_{P,j}`$ its number in band j, and
$`D_P=q_P-\dim\mathrm{span}\{A_i:i\in I_P\}`$ its axis nullity.
For the actual inverse, the axes are reversed and conjugated by C,
the signed angles are reversed, and the final Clifford is $`C^\dagger`$.
Thus the graph reverses, with new seeds given in the original axis
coordinates by $`\omega(C^\dagger P C,A_i)=1`$.

**Causal count.** If P translates any logical address bit or the
target eigenbit, then $`q_P=\Omega(\sqrt M)`$. Under a simultaneous
total T-count cap $`T\le K\sqrt M`$, for fixed K, also

```math
D_P=\Omega_K(\sqrt M),\qquad
q_P-\max_j q_{P,j}=\Omega_K(\sqrt M),\qquad
q_P^2-\sum_jq_{P,j}^2=\Omega_K(M).
```

**Output address span.** In the full physical Pauli space let
$`\mathcal Z_A`$ be the logical address Z span and
$`\mathcal Z_0=\mathrm{span}(Z_{\mathrm{target}},Z_{\mathrm{clean}})`$
be the sliced target and clean Z span. Write
$`\mathcal S_P=\mathrm{span}\{A_i:i\in I_P\}`$.
Unless P translates both the address by a nonzero vector u and the
target eigenbit, every translating P satisfies

```math
C^\dagger\mathcal Z_A C\ \subseteq\
\mathcal S_P+C^\dagger\mathcal Z_0 C .
```

When P translates both, the same statement holds for
$`\{Z_A^z:u\cdot z=0\}`$ in place of $`\mathcal Z_A`$.
This necessity is independent of the T-count cap.

### Actual pruning and the complete-output comparison

At any chronological step, every Pauli term entering gate j has
label P plus a sum of axes whose rotations have already contributed a
turn. By induction those axes lie in $`I_P`$. For $`j\notin I_P`$,
the seed condition and absence of edges from reachable earlier axes
therefore make every incoming term commute with $`A_j`$. Delete j
from this observable computation. The literal remaining rotation word
$`U_P`$ satisfies

```math
V P V^\dagger=C U_P P U_P^\dagger C^\dagger .
```

No returned-action premise on an intermediate circuit is used. Define
the complex profile on the initialized clean sector by

```math
h(x)=\tau_D\langle x,0,0^k|P^\dagger V P V^\dagger|x,0,0^k\rangle .
```

Here the first zero is the target eigenbit and $`\tau_D`$ is the
normalized dirty trace. Let (u,v) be the translation of the address
and target eigenbit. The ideal scalar profile is
$`\xi_{u,v}(x)=i^{f(x)+(-1)^{v+1}f(x+u)}`$ for V and its
complex conjugate for the inverse. The initialized error of the
actual inverse is at most eta by the [inverse identity](BOOLEAN_QUERY_FRAME_REDUCTION.md#approximation-leakage-and-the-actual-inverse).
The exact P preserves the initialized code. Substituting the two
ideal calls in order therefore gives $`|h(x)-\xi_{u,v}(x)|\le2\eta`$
on every x, including after arbitrary dirty averaging.

For $`r_x=(-1)^{f(x)}`$, set
$`v_{u,+}=(r_x+r_{x+u})/2`$ and
$`v_{u,-}=(r_{x+u}-r_x)/2`$.
If v=1, the real part of xi is $`v_{u,+}`$.
If v=0 and u is nonzero, the imaginary part is $`v_{u,-}`$.
Reverse orientation may negate the chosen quadrature. For nonzero u,
each support has density at least one third except on an event of
probability at most $`2M e^{-M/36}`$. Indeed each unordered address
pair contributes independently, with equal probabilities of equal
and unequal signs. At u=0 the plus challenge has full support.

### Count completed profiles and constant-error surrogates

First regard the address, target eigenbit and k clean values as
m=a+k+1 variable computational inputs. For a Walsh character $`L_z`$
on those coordinates, the ambient Fourier coefficient is

```math
\tau\!\left(P U_P^\dagger(C^\dagger L_zP^\dagger C)U_P\right).
```

The [exact axis-nullity code](AXIS_TRAJECTORY_BIAS.md#total-axis-nullity-net)
applies to $`U_P^\dagger`$ with fixed endpoint P and affine input Pauli probe
$`C^\dagger L_zP^\dagger C`$. Multiplication and Clifford conjugation
give its literal phase modulo four with quadratic carry data. The
adjoint preserves occurrence count and axis nullity. The code stores
the affine endpoint solution space and the activation and
turn maps on it. Its length is
$`O(m^2+(m+D_P+1)(q_P+1))`$, independent of width or the cost of C.
The decoder restricts the clean and target coordinates to zero
after exact ambient Walsh reconstruction.

The same count applies to a different word and affine probe endpoint
whose decoded complex profile g is within normalized $`L^2`$ error
$`1/4`$ of h. Thus the count lower bound also applies to these
constant-error surrogate words. In fact g is within $`9/32`$ of
the ideal xi. Take its appropriate real or imaginary quadrature,
adjust the inverse sign if needed, and clip to $`[-1,1]`$. For the
selected challenge with support fraction $`s\ge1/3`$, its signed
correlation with this clipped profile is at least
$`s-(9/32)\sqrt{s}\gt1/6`$.

For any fixed clipped function g_0, the correlation with either
challenge is a weighted sum of the independent r_x. Each weight
has absolute value at most 1/M, by shifting the second term in the
definition of the challenge. Consequently the probability of
absolute correlation at least 1/8 is at most $`2e^{-M/128}`$.
Union over the translations, quadratures, orientations and polynomially
many k values. If the exact code length is at most $`M/(256\ln2)`$,
these factors still give exponential decay in M. Taking q_P below a
sufficiently small constant times $`\sqrt M`$ gives this contradiction
since $`D_P\le q_P`$ and m is polynomial in a. With q_P bounded by
$`K\sqrt M`$, the same contradiction follows by taking D_P below a
sufficiently small K-dependent multiple of $`\sqrt M`$. Each retained
band is an independent axis list. Hence $`D_P\le q_P-\max_j q_{P,j}`$,
and $`\sum_jq_{P,j}^2\le q_P\max_j q_{P,j}`$ gives the stated band
distribution requirement.

As a graph consequence, for every forward-closed occurrence set S
whose count is below the causal threshold, the logical address and
target Z span is contained in the span of the axes outside S and the
clean Z labels. Otherwise a Pauli in the symplectic annihilator of
that span can be chosen to translate a logical coordinate. All its
seeds and descendants lie in S. With the total T-count cap, the same
conclusion holds when S has axis nullity below the nullity threshold,
since nullity is monotone under adding occurrences.

### Use the terminal Fourier support directly

The sliced coefficient $`\widehat h(z)`$ can be nonzero only if the
ambient endpoint match holds for some clean and target Walsh labels.
By the pruning identity this requires

```math
C^\dagger Z_A^z C\ \in\ (P+C^\dagger P C)
  +\mathcal S_P+C^\dagger\mathcal Z_0 C,
```

where the expression uses binary Pauli labels. Thus the Fourier
support lies in one affine coset of the subspace H of addresses z
whose $`C^\dagger Z_A^z C`$ belongs to the homogeneous span on the
right. The same statement holds for the inverse with its actual final
Clifford and retained axes.

For a unit-modulus profile xi, its squared Fourier mass in the
hyperplane $`z\cdot d=e`$, with $`d\ne0`$, is

```math
\tfrac12\left(1+(-1)^e\,\mathbb E_x\overline{\xi(x)}\xi(x+d)\right).
```

The correlation is real because translation by d is an involution.
If u=0 and v=1, xi is r, and this correlation is within 1/8 of zero
simultaneously for all nonzero d with exponentially high probability.
If u is nonzero and d is different from u, the two factors at x and
x+d depend on disjoint address pairs. Each has mean of modulus 1/2,
so the correlation has mean 1/4. The averages over the four-element
cosets of $`\mathrm{span}(u,d)`$ are independent and bounded
by one, giving deviation at most 1/8 with the same probability order
after union over all u,d. When $`d=u\ne0`$ and v=0 the correlation is
the address-pair average of $`r_xr_{x+u}`$, within 1/8 of zero.
When $`d=u\ne0`$ and v=1, xi is invariant under the translation by u.
In this last case all its Fourier mass lies in $`u^\perp`$.

Every excluded halfspace in these comparisons has mass at least
5/16, except the odd hyperplane with normal u in the invariant case.
The complete profile error is at most $`2\eta`$, so its square is
less than 5/16. A proper coset of H is contained in an affine
hyperplane for every nonzero member of $`H^\perp`$. The only
possible proper coset is therefore $`u^\perp`$ in the invariant
case. This proves the output-span necessity and requires no count
on dense axis data.

### Small activation allows a certified deletion

For the actual unpruned chronological observable $`O_{i-1}`$ before
gate i, let $`p_i`$ be its normalized Hilbert--Schmidt mass on
Paulis anticommuting with $`A_i`$. The norm of
$`E_iO_{i-1}E_i^\dagger-O_{i-1}`$ is exactly
$`2\sin(\pi/8)\sqrt{p_i}`$. On the anticommuting projection this
follows by expanding the rotation: left multiplication by $`-iA_i`$
has zero real inner product with the unrotated vector. Drop gates in
reverse chronological order, keeping the original prefix at each
replacement, and add the resulting norm bounds. Restricting an
observable to the profile slice above costs at most $`2^{(k+1)/2}`$
in normalized $`L^2`$, by Jensen on the dirty trace and the slice's
fraction $`2^{-(k+1)}`$ of computational basis states. Therefore
omitting gates with

```math
2^{(k+1)/2}\,2\sin(\pi/8)\sum_{i\ \mathrm{omitted}}\sqrt{p_i}\le1/4
```

gives a surrogate to which the count applies. This provides an
approximate pruning test alongside the exact graph closure.

### Scope and a dense identity control

For even $`w\ge4`$ let the first axis list be all $`Z_i`$ and the
second list be $`X_{\mathbf 1+e_i}`$. Both lists are independent:
the binary matrix of the second is $`I+\mathbf1\mathbf1^T`$ and
its square is I. Let A,B be their physical signed T bands, and use
the literal chronology $`A,B,B^\dagger,A^\dagger`$. The product
is identity. All logical diagonal coordinates belong to the A span.
Any translating probe seeds at least one first A occurrence. Its
cone includes at least w−1 occurrences in each B band and all last
A occurrences. In both orientations the retained axis nullity is
at least w−1 from the repeated B labels, and the terminal A span
contains the address Z coordinates. At $`w=\Theta(\sqrt M)`$ this
word obeys the square-root T and width budgets and quadratic
Clifford budget in w. The geometry-only criteria therefore leave
constant-depth, large-cone controls with trivial terminal profiles.
The constant-error surrogate criterion excludes such a replacement
for a genuinely random returned table. A growing depth bound still
needs an independent reason that every small-depth returned word
admits a short terminal profile description or surrogate.

<a id="two-boundary-cones-of-returned-probes"></a>

### A forward and reverse cone must share many actual gates

Use the preceding assumptions and fix a clean-preserving Pauli P
which flips the target eigenbit with zero address translation. Let Q
be any clean-preserving Pauli whose address translation d is nonzero.
In the pulled Clifford frame, let F be the forward cone from P as
above. Take B to be the reverse cone seeded by $`Q'=C^\dagger Q C`$
and by all pulled-back address, target and clean Z generators.
That is, seed any occurrence anticommuting with at least one of
these fixed Paulis and take its ancestors in the chronological graph.
For typical returned tables every such pair has
$`|F\cap B|=\Omega(\sqrt M)`$ in both native orientations. This
applies without a bound on the total T-count or dirty width.

Let $`A=VPV^\dagger`$. Its ideal action on the code is $`r_xP`$,
within initialized error $`2\eta`$. The four-factor probe

```math
h_2(x)=\tau_D\langle x,0,0^k|A Q A Q|x,0,0^k\rangle
```

therefore approximates $`(-1)^{\omega(P,Q)}r_xr_{x+d}`$ pointwise
within $`4\eta`$. In this comparison use the two ideal A calls in
right-to-left order. They and Q preserve the initialized sector, so
the actual error vectors are propagated only by unitary operators.
The target sign follows from commuting the two r factors through
the Paulis. P preserves the address and Q translates by d. The
actual inverse has the same ideal P action and admits the same
argument.

For an ambient Walsh label $`L_z`$, put $`R'_z=C^\dagger L_z C`$.
The coefficient of the four-factor probe is exactly

```math
\tau\!\left[R'_z (U_F P U_F^\dagger)Q'
                 (U_F P U_F^\dagger)Q'\right].
```

Here $`U_F`$ is the physical rotation subword retained by exact
forward pruning. By cyclically conjugating the entire trace the
same coefficient is

```math
\tau\!\left[(U_F^\dagger R'_z U_F)P
 (U_F^\dagger Q' U_F)P(U_F^\dagger Q' U_F)\right].
```

Apply exact reverse pruning to this restricted physical order, for
Q' and all $`R'_z`$ simultaneously. The individual seed sets for
products $`R'_z`$ are subsets of the union of the seeds for their
generators. The reverse union within F is exactly $`F\cap B`$:
every forward path from a member of F to a terminal seed stays in
F by forward closure. Thus the coefficient is unchanged after
replacing each $`U_F`$ by $`U_{F\cap B}`$ in the last expression.
Conjugating this new trace back puts it in the first form with
$`U_{F\cap B}`$. There is no substitution of an occupied-code
representative through an unchecked suffix.

The resulting coefficient has the usual affine-probe form with
conjugator $`U_{F\cap B} P U_{F\cap B}^\dagger`$, fixed Pauli Q'
and affine Pauli $`Q'R'_z`$. The conjugator is Hermitian and has
at most $`2|F\cap B|`$ signed Pauli rotations after pulling out P.
Write $`q=|F\cap B|`$ and let $`q_j`$ be its occurrence counts
in the physical bands. A second description of all z uses
```math
O\left(m^2+(m+1)q+q^2-\sum_j q_j^2\right)
```
bits. Choose basis labels greedily from the retained axes, P, Q' and
the pulled-back Z generators, adding the endpoint labels last. Record
the signs or ordered phases of the listed Paulis and the binary
coordinates of the dependent labels. The largest retained band is
independent, so at most $`q-\max_jq_j`$ axis labels need coordinates.
The endpoint coordinates and their pairings cost $`O((m+1)(m+q+1))`$
bits. Among axis basis labels only cross-band pairings can be nonzero.
The record reconstructs products of the basis Paulis using their
commutation signs and squares. Expand each rotation in I and its
axis. In the normalized trace, only products with zero combined
label contribute, with exactly the recorded phase. This counts the
actual signed word and the sliced profile without embedding the
axes in a physical width. The dependency cost is absorbed because
$`q(q-\max_jq_j)\le q^2-\sum_jq_j^2`$.

In particular there is an $`O((m+q+1)^2)`$-bit record. If
$`q=O(\sqrt M)`$, the same argument below forces
$`q^2-\sum_jq_j^2=\Omega(M)`$ within the intersection. For
fixed nonzero d the pair products $`r_xr_{x+d}`$ are independent
Rademacher variables on the unordered address pairs. For a fixed
clipped real profile each weight in their correlation has absolute
value at most $`2/M`$, so the tail at constant threshold is
$`e^{-\Omega(M)}`$. A profile with the stated error, even with an
additional $`1/4`$ normalized $`L^2`$ surrogate error, has constant
correlation since the ideal pair sign has unit norm. The same
union bound therefore proves the intersection-size claim.

This requirement is stronger than the separate one-sided causal
and output-span tests. The following identity control has large
one-sided cones and the full one-sided output spans. Use two
disjoint pads of the form $`A,B,B^\dagger,A^\dagger`$, on target
plus dirty wires and on address plus a different dirty bank. Each
bank has an even number $`w=\Theta(\sqrt M)`$ of dirty wires. In
each pad let A contain the dirty Z basis plus one axis
$`Z_{\mathrm{logical}} Z_{\mathrm{dirty}}`$ for each logical
coordinate, with distinct designated dirty wires. Let B be the
dirty-only dense X band from the earlier control. These are
independent lists. Every A axis has a nonzero dirty Z label.
Any logical translation pairs nontrivially with an A axis in some
pad, spreading to at least w−1 axes in both of its B bands in
either orientation. Both pads preserve every computational
logical and clean Z.

Add a constant number of logical Z bases as independent native
bands, each followed by its actual inverse. These isolated tag
axes can be chosen so that for each nonzero logical translation
the activated tags span the full logical Z space. To see existence,
let $`s=a+1`$ and choose six independent uniform bases on s bits.
For two independent nonzero vectors p,q the two binary images
under a uniform basis are a uniform ordered independent pair.
The probability they have disjoint supports is at most
$`3^s/((2^s-1)(2^s-2))\le4(3/4)^s`$. A union bound over all p,q
for six bases tends to zero. For p=q a basis already has a
nonzero entry in their common image. This supplies the claimed
tag span for every translation. The tags commute with all pad
axes and remain isolated. The physical width and count remain
$`O(\sqrt M)`$, the elementary Clifford count is $`O(M)`$, and
the supplied depth is constant.

For $`P=X_{\mathrm{target}}`$ and Q the first address X, the
forward and backward pad cones belong to distinct pads. The
terminal Z generators seed neither pad nor any tag. Thus their
intersection consists only of a subset of the $`O(a)`$ tags.
This control implements identity and has no random table action.
It separates the two-boundary condition from the one-sided
conditions without establishing a growing general depth floor.
