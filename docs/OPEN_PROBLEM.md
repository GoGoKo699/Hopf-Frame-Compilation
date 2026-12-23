<a id="two-resource-questions-for-complete-hopf-frames"></a>
<a id="endpoint-theorem-and-remaining-depth-question"></a>
<a id="two-clean-count-theorems-and-remaining-depth-question"></a>
<a id="one-clean-count-frontier-and-remaining-depth-question"></a>
<a id="one-clean-count-frontier-and-sublinear-large-width-depth"></a>
<a id="resource-frontiers-and-the-remaining-depth-question"></a>

# T-depth for state preparation and complete Hopf frames

[Theorems and supporting results](../manuscript/PUBLICATION_SCOPE.md) · [Proof map](README.md#proof-chapters) · [Research catalogue](../research/README.md) · [Continuing workspace](../WORKSPACE.md)

**Can every prescribed Hopf frame be compiled in constant T-depth? Can an arbitrary state be prepared in constant T-depth?**
Both questions remain open at error $`1/64`$ with zero or one clean ancilla, $`O(\sqrt N)`$ borrowed qubits, $`O(\sqrt N)`$ T gates and $`O(N/n)`$ total elementary gates, where $`N=2^n`$.

## Current status

| Target | Established native T-depth and scope |
|---|---|
| Theorem 2 · Complete frames | The [recursive signed-clock construction](../research/depth/SHIFTED_KEY_ROUTING.md) gives $`2^{O(\sqrt{\log\log(n+4)})}`$ depth for both families. [Removing the helper](JOINT_RETURN_FRAMES.md) preserves these orders under joint return error. The [seven-layer worst-case lower bound](#constant-depth-frontier) holds for sufficiently large $`n`$ with one clean ancilla, even at arbitrary finite dirty width and gate counts. The bound is independent of system size. |
| Theorem 1 · Arbitrary pure states | $`2^{O(\sqrt{\log\log(n+4)})}=o(\log n)`$. Restrict a [phase-dressed frame](HOPF_INTERFACE.md#6-phase-dressed-complex-magnitude-frame) to the zero system input. The error includes joint work return. A state preparer may choose any completion, so the frame lower bound does not transfer. |
| Theorem 3 · Exact Boolean lookup | [Relative clock readout](../research/depth/RELATIVE_CLOCK_WINDOWS.md) and [alignment](../research/depth/SIGNED_CLOCK_ALIGNMENT.md) enable a [general word query](#exact-word-queries-and-frame-depth) with zero clean ancillas and exact return. For one output bit, $`O(\sqrt N)`$ borrowed qubits and T gates suffice at the same depth bound. The frame construction uses multiple output lengths and widths. |
| [Exact borrowed return](ZERO_CLEAN_FRAMES.md) | For integer $`L\ge6`$, exact borrowed return and error $`2^{-L}`$, the sharp phase-dressed condition is $`n+\min\{B,3\}\ge L+2`$. Both counts are optimal in that range. Depth matches $`\Theta(NL/(n+B)^2)`$ when the width term dominates. |
| Gate counts | [Clifford resynthesis](../research/depth/CLIFFORD_COUNT_AT_SQUARE_ROOT_WIDTH.md) gives the sharp worst-case gate counts for Theorems 1 and 2 without increasing T-depth. The optimal depth order remains open for both. |

### Complete-frame contract and precision tradeoffs

For integer $`n\ge1`$ write $`L=\max\{6,\lceil\log_2(1/\eta)\rceil\}`$. The coherent Clifford+T
model permits arbitrary Clifford interlayers, $`a`$ clean qubits and $`b`$ arbitrary dirty qubits.
If $`J_a`$ appends clean zero inputs, the complete-frame contract is

```math
\|VJ_a-J_a(W\otimes I_b)\|_{\rm op}\le\eta.
```

The error includes all logical columns, dirty inputs entangled with any reference, literal signs and phases, singular continuations, leakage and return.
T-depth counts sequential T rounds. We count elementary Clifford gates $`G`$ separately.
Angles and leaf phases admit terminating certified evaluation without an efficiency guarantee.

| Supporting results | Scope beyond fixed accuracy |
|---|---|
| Count frontier | Results B–C hold at their stated clean and dirty allocations. The exact-base and banked ranges below remain distinct. |
| General depth upper | R96 at all precisions. R99–R102 and [R104](../research/depth/EXACT_KEY_COVER_PRECISION.md) improve the precision term at the same budgets. R104 gives sublinear additive depth through $`L=o(N)`$ in its high-precision range. |
| Precision-dominated depth | [R103](../research/depth/PRECISION_COUNT_DEPTH_TRADEOFF.md) matches R96 at $`L\ge N`$ with one clean input and $`T=O(L)`$. [R105](../research/depth/CLEAN_SPACE_PRECISION_DEPTH.md#structured-coarse-prefix) reaches polylogarithmic depth using nearly linear clean space, with the same count and dirty width. It comes within a logarithmic factor of R103 up to $`t=L/P(n)`$ for a fixed polynomial. |
| Result D | [R79](../research/depth/UNIFORM_SUBTREE_DEPTH.md) gives simultaneous all-precision count and depth bounds. |

<a id="precision-uniform-two-clean-count"></a>
<a id="precision-uniform-one-clean-count"></a>
<a id="optimal-banked-count"></a>

## Result C: the one-clean count frontier

For every integer $`n\ge1,L\ge6`$, the
[one-clean theorem](../research/endpoint/GROWING_SOURCE_COMPILER.md#11-precision-uniform-one-clean-count)
has full error at most $`2^{-L}`$ and universal constants. Its base
dirty reservation is $`B=L+n+7`$ for complete real frames, or
$`B=L+n+8`$ for phase-dressed complex magnitude frames.

| Dirty allocation | T-count guarantee |
|---|---|
| Every $`b\ge B`$ | $`T=O(N+L)`$ |
| Exactly $`b=B`$, with $`L\ge\max\{6,n\}`$ | Worst-case $`T^\star=\Theta(N+L)`$ |
| Every $`b\ge2B`$ | Worst-case $`T^\star=\Theta(\sqrt{NL}+L+NL/b)`$ |

All upper constructions have $`G=O(NL)`$ and charge sources, queries,
actual inverses and work return. At base width with $`L\lt n`$, or
in the transition $`B\lt b\lt2B`$, retain the upper bound without
a general matching claim. These count results add no depth guarantee.
[Publication scope](../manuscript/PUBLICATION_SCOPE.md#result-c-the-one-clean-count-theorem)
also records Result B with sufficient clean work and the diagonal and multiplexor corollaries.

## Constant-clean high-precision count

At the separate literal allocation

```math
a=2,\qquad \eta=2^{-N},\qquad L=N,\qquad b=N+n+7,\qquad n\ge3,
```

both complete frame families have worst-case
$`2N-1\le T^\star\le O(N)`$, hence $`T^\star=\Theta(N)`$.
The [growing-source construction and literal phase composition](../research/endpoint/GROWING_SOURCE_COMPILER.md#9-complex-magnitude-endpoint)
give the upper bound; the
[literal-phase root witness](FAULT_TOLERANT_COMPILER.md#103-an-explicit-width-independent-precision-witness)
gives the lower bound even at unrestricted width. This two-clean allocation
saves one dirty qubit for the complex family relative to Result C.

## Large-width T-depth

**All-precision upper R96.** For every integer $`n\ge1,L\ge6`$,
the [all-precision theorem](../research/depth/ALL_PRECISION_LINEAR_DEPTH.md)
uses one external clean qubit and retains the literal thresholds

| Complete target | Sufficient dirty allocation |
|---|---|
| Real Hopf frame | $`b\ge17(L+n+7)`$ |
| Prescribed phase-dressed complex magnitude frame | $`b\ge17(L+n+8)`$ |

It gives the following bounds on one native circuit with full error at most $`2^{-L}`$.

```math
T=O(\sqrt{NL}+L+NL/b),\qquad G=O(NL),\qquad
D_T=O(NL/b^2+L+\ell),\qquad \ell=\log_2(n+2).
```

The T-count is optimal at eligible allocations.
**Precision lower bound R103.** With k clean inputs and unrestricted dirty width, a uniform deepest rotation forces $`D_T T\ge (L-\log_2 25)^2/((k+1)\ln 4)`$ in the complete initialized-isometry norm. At $`L\ge N`$ and the R96 width thresholds, $`D_T=\Theta(L)`$ is worst-case optimal at the simultaneous one-clean $`T=O(L)`$, $`G=O(NL)`$ budgets. [Proof](../research/depth/PRECISION_COUNT_DEPTH_TRADEOFF.md)

[R99](../research/depth/PROGRAMMED_ROTATION_DEPTH.md) gives the same budgets
with depth $`O(NL/b^2+\ell+\log_2^2(L+2))`$ through $`L\le cn`$.
[R100](../research/depth/GEOMETRIC_CHUNK_DEPTH.md) retains them for
$`n^{1/4}\le L\le2^{c'n}`$ with $`a=\log_2(L+2)`$ and depth

```math
D_T=O\!\left(NL/b^2+\min\{(1+L/n)a^2,\ (1+L/n)a+L^{1/8}\ell\}\right).
```

At $`b=\Theta(\sqrt{NL})`$, R100 gives $`o(L)`$ for $`\log_2 L=o(n)`$. [R102](../research/depth/COMPACT_PROGRAM_PRECISION.md) gives $`O(NL/b^2+(1+L/n)\ell)`$ for $`6\le L\le2^{c''n}`$.
The bounds match worst-case depth where $`NL/b^2`$ dominates.

At the same one-clean widths, [R104](../research/depth/EXACT_KEY_COVER_PRECISION.md)
covers $`2^{cn}\le L\le N`$. For $`t=\Theta(1+\log(2+\sqrt{N/L}))`$,
its additive depth is $`O(L\log(t+2)/t)`$, hence $`o(L)`$ if $`L=o(N)`$.
When $`L\ge N`$, [R105](../research/depth/CLEAN_SPACE_PRECISION_DEPTH.md)
uses $`O(L/\log^u(L+2))`$ clean inputs to reach $`O(\log^{u+1}(L+2))`$ depth
for any sufficiently large fixed u. Both retain the R96 T-count, Clifford count and dirty thresholds.

**Supporting Result D uses [R79](../research/depth/UNIFORM_SUBTREE_DEPTH.md).**
Use the same simultaneous guarantees and write the width threshold as $`17B_D`$. Define

```math
F(n,L)=\min\{nL,(L+\ell)\log_2(n+L+2)\}.
```

R79 gives $`D_T=O(NL/b^2+F(n,L))`$. On every nonempty interval
$`17B_D\le b\le\sqrt{NL/F(n,L)}`$, count and depth match
simultaneously: $`T^\star=\Theta(NL/b)`$ and
$`D_T^\star=\Theta(NL/b^2)`$. Its high-precision branch has
$`D_T=O(NL/b^2+L)`$ when $`L\gt N/n^2`$.

The [depth catalogue](../research/README.md#large-workspace-t-depth) indexes the earlier theorem and component proofs.

### Complete real frames with shared rotations

For $`q=n^{o(1)}`$, allow arbitrary rotations on the upper q levels. Inside
each resulting prefix subtree, require a shared actual rotation at each lower
depth. At fixed precision and square-root dirty width, the complete frame
has $`D_T=O_L(\log(q+\log(n+4)+2))`$, hence $`o(\log n)`$, with
one clean qubit, $`T=O_L(\sqrt N)`$, $`G=O_L(N)`$ and full return. Polylogarithmic q
gives doubly logarithmic depth. The general family permits independent
deepest-level entries. [Proof and related families](../research/depth/PREFIX_ROTATION_PROFILES.md)

## Complete query transfer and constructive target

A [prescribed scalar sign](../research/depth/PRESCRIBED_SCALAR_TABLES.md)
also suffices under simultaneous exact query bounds across admissible widths.
At fixed L the resulting depth is

```math
D_T=O_L\!\left(N/b^2+\log\log(n+4)+(1+\log^*(n+2))d(n+O_L(1))\right).
```

Here d is the additive source depth; routing and the bounded-height terminal
are paid. A general doubly logarithmic source remains open.

For a sufficiently accurate fixed-error scalar source, exact preservation of
the original computational address sectors on every physical input permits
[pair-reflection amplification](../research/depth/PRESCRIBED_SCALAR_TABLES.md#pair-reflection-scalar-amplification).
Writing $`h=1+\log^*(n+2)`$, the resulting conditional depth is

```math
D_T=O_L\!\left(N/b^2+\log\log(n+4)
 +h\log(h+2)d(n+O_L(1))\right).
```

The same allocation and count budgets hold, with actual inverses and no
initialized vote bank or controlled source.

Two weaker algebraic targets are a [zero-clean full-space signed gap](../research/depth/PRESCRIBED_SCALAR_TABLES.md#full-space-signed-gap-source)
and a [one-clean coherent decision](../research/depth/PRESCRIBED_SCALAR_TABLES.md#one-clean-decision-source).
For the latter, J initializes only c and $`M=J^\dagger V^\dagger Z_cVJ`$
has sign $`D_f\otimes I`$ and a uniform positive gap on the entire
initialized code. V may move the address and leave garbage; the rejected
clean sector needs no prescribed sign. Amplify on the same signal before
paid XOR promotion. For either source, a first improvement at
$`b=\lceil K_L\sqrt N\rceil`$ needs only T-count and dirty width
$`O(2^{a/2})`$, Clifford count $`O(2^a)`$ and depth d(a). The
[square-root-width corollary](../research/depth/PRESCRIBED_SCALAR_TABLES.md#square-root-width-signed-gap-transfer)
gives $`T=O_L(\sqrt N)`$, $`G=O_L(N)`$ and

```math
D_T=O_L(\log\log(n+4)+h\log(h+2)d(n+C_L)).
```

Thus $`d(a)=O(\log a/\log\log a)`$ already suffices for
$`o(\log n)`$ frame depth. This is conditional, does not interpolate
to every width, and does not establish optimal depth even for a
constant-depth source. The [two-band gap screen](../research/depth/FOUR_LAYER_SCALAR_GAP.md#two-band-signed-gap-sources)
rules out a constant-gap source with at most two raw T bands for all
tables; it is not a general growing-depth lower bound.

The [raw-decision count bound](../research/depth/BOOLEAN_QUERY_FRAME_REDUCTION.md#raw-decision-count)
forces worst-case $`\Omega(2^{a/2})`$ T-count with arbitrary width, garbage and arbitrarily small strict bias at a fixed Pauli readout.
It is tight: [controlled Gauss decisions](../research/depth/GAUSS_SUM_QUERY_ENCODING.md#constant-depth-raw-decisions)
attain square-root T-count/width and constant depth for every table's strict basis bias.
Their compressed sign fails on fixed product superpositions. A growing-depth invariant must
use more, such as a uniform bias, coherent sign or return; single-address predicates also admit
[constant-depth fixed-error reflections](../research/depth/EXPANDER_ZERO_REFLECTION.md).

The [four-call shear reduction](../research/depth/PRESCRIBED_SCALAR_TABLES.md#self-inverse-shear-tables) makes scalar entry signs
for known self-inverse binary shears sufficient, with actual inverses,
fixed phases, borrowed address bits and error paid. A cheap physical shear
does not provide its coherent binary-index entry readout.

### Exact word queries and frame depth

[R98](../research/depth/QUERY_DEPTH_FRAME_TRANSFER.md)
accepts a zero-clean arbitrary-table XOR query whose completed address
and helpers return. Intermediate address motion is allowed. For every
a-bit address, $`Q=2^a`$ rows, q output bits and every eligible dirty
allocation $`B\ge C_Q(a+2)`$, its hypothesis requires simultaneous

```math
T=O(\sqrt{Qq}+Qq/B),\quad G=O(Qq),\quad
D_T=O(d(a)+Qq/B^2),\quad \text{extra width}\le B.
```

For fixed integer $`L\ge6`$, that hypothesis gives both frame families,
at the original one-clean thresholds, optimal-order T-count,
$`G=O_L(N)`$ and

```math
D_T=O_L\!\left(N/b^2+d(2n+10)+\log_2\log_2(n+4)\right).
```

The [approximate extension](../research/depth/APPROXIMATE_QUERY_FRAME_TRANSFER.md)
needs only constant source accuracy for each fixed L, with uniform
simultaneous budgets at that requested accuracy. It supplies no source.
The [direct construction](../research/depth/SIGNED_CLOCK_ALIGNMENT.md#5-normalization-and-fixed-accuracy-frames) gives
$`d(a)=O(\sqrt{\log(a+2)}\,(\log\log(a+4))^4)`$. The [recursive refinement](../research/depth/SHIFTED_KEY_ROUTING.md) gives
$`d(a)=2^{O(\sqrt{\log\log(a+4)})}`$ with no growing-L claim.

The exact construction first supplies the complete indicator for $`m=2^p`$

```math
I_p|x,Y,w\rangle=|x,Y\mathbin\oplus e_x,w\rangle,\qquad |Y|=m,
```

with zero clean inputs, $`T,G,b_{\rm dirty}=O(m)`$ and
$`D_T=O(d(p))`$. It returns arbitrary dirty and reference inputs.

[Shared-layer fusion](../research/depth/POLYNOMIAL_OVERHEAD_INDICATOR_FUSION.md#shared-layer-indicator-fusion)
allows fixed singly exponential source costs on a constant fraction
of the address. One source and its inverse serve every parent in a
layer, and the full error is at most eight times the sum of the
stage-source tolerances. A common cost exponent suffices over fixed
tolerances. One fixed source error below $`1/\sqrt2`$ suffices under exact completed address preservation or [summable address motion](../research/depth/POLYNOMIAL_OVERHEAD_INDICATOR_FUSION.md#fixed-tolerance-summable-address-source).

## Paid source interfaces and their limits

These earlier reductions each retain their own accuracy and return hypotheses.

| Interface | Authoritative contract and recovery |
|---|---|
| Prescribed scalar entry | [Self-inverse shear tables](../research/depth/PRESCRIBED_SCALAR_TABLES.md#self-inverse-shear-tables) suffice through four calls with no additional initialized work. This reduction uses entry readout in addition to the bank shear. |
| Complete Pauli derivative | [Observable transport](../research/depth/OBSERVABLE_TRANSPORT_SOURCE.md) and the [phase/indicator equivalence](../research/depth/BANK_MIXING_AND_LOOKUP_PHASE.md#rank-one-indicator-equivalence) include arbitrary input and helper action, actual adjoints and complete return. The canonical phase is an equivalent target, not a cheaper primitive. |
| Encoded dirty copy | [Joint carrier/copy interface](../research/depth/ENCODED_DIRTY_COPY_INTERFACE.md): a complete echo cancels an abstract decoder on returned dirty work. The [exact grading criterion](../research/depth/DIRTY_COPY_GRADING.md) permits noncommuting families, while [native copy screens](../research/depth/NATIVE_COPY_INTERACTION.md) restrict specified interactions. The encoded transition and physical output interaction still need jointly paid native words. |
| Accepted projector Gram | A normalized source must supply $`K^\dagger K\approx\Pi_{\rm eq}/2`$ on every data/dirty input. [One-clean recovery](../research/depth/NILPOTENT_PENCIL_OBSERVABLE_SOURCE.md#four-call-gram-readout) and [joint two-clean recovery](../research/depth/NILPOTENT_PENCIL_OBSERVABLE_SOURCE.md#two-clean-joint-gram-readout) permit arbitrary accepted private fibers and intermediate address motion; their ledgers include leakage, actual inverses and dirty promotion. |
| Alternative complete readouts | The [single HRT residual probe](../research/depth/DIRTY_CHOI_OBSERVABLE_SOURCE.md#one-bank-polarization), [partial central character basis](../research/depth/COHERENT_CENTRAL_TRANSPORT.md#partial-character-diagonalizer) and [balanced two-unitary acceptance](../research/depth/COUPLED_ORDER_GRAM_SOURCE.md#balanced-two-unitary-gram-readout) retain distinct sufficient promises and paid extraction words. |
| Moving complete indicator | [Normalization](../research/depth/NORMALIZED_INDICATOR_TRANSFER.md) and [parallel block fusion](../research/depth/POLYNOMIAL_OVERHEAD_INDICATOR_FUSION.md#parallel-block-fusion) allow a fixed clean count, address motion, error $`1/64`$ and intermediate costs $`2^{p^{1+o(1)}}`$. The aligned source meets the exact special case. |
| Clean-source promotion | [Serial promotion](../research/depth/DIRTY_PROMOTION_OF_CLEAN_QUERIES.md) and [spectral promotion](../research/depth/MSS_SPECTRAL_PROMOTION.md) retain their own clean-count, native-sharing, precision and leakage hypotheses. A completed source boundary alone does not establish native address sharing. |

The [route decisions](../research/ROUTE_DECISIONS.md) explain why each method stopped and when to revisit it.
Quantitative exclusions and component ledgers remain in their proof homes.
The [component catalogue](../research/README.md#constructive-components-and-source-candidates)
and [scoped-limit catalogue](../research/README.md#source-specific-limits-and-failed-compositions)
locate the detailed constructions and failed words. A source-class obstruction,
logical-query count or component improvement does not establish unrestricted
native-depth optimality. See the [audit order](../WORKSPACE.md#main-unfinished-route-and-exact-missing-operation).

For the zero-clean Pauli-source interface, the
[three-band source theorem](../research/depth/THREE_BAND_LOOKUP_SOURCE_OBSTRUCTION.md)
excludes native source depth at most three for addresses of at least seven
bits at complete observable error below
$`\sin(\pi/8)/(2\sqrt2)`$. Clifford interlayers, intermediate address
motion and arbitrary dirty width are unrestricted. This is a constant
bound on a source whose Pauli derivative is lookup; it is not a growing
frame-depth lower bound or a theorem about initialized-clean sources.

## Constant-depth frontier

<a id="one-clean-six-layer-lower-bound-for-complex-frames"></a>
<a id="one-clean-floors-of-six-real-and-seven-complex-layers"></a>

### One-clean floors of seven layers for both families

The [paired real-block proof](../research/depth/REAL_PAIRED_LIFT_REJECTION.md)
uses the [signed two-bank law](../research/depth/TWO_BANK_SIGNED_LAW.md) to exclude
six layers at error $`1/64`$ for some real and phase-dressed frames for all sufficiently large $`n`$.
[Dense signed Choi packing](../research/depth/FULL_SIGN_CHOI_PACKING.md) sets the growing-depth record target.

### Zero-clean error floors and fixed-clean thresholds

For the complete frame $`W_n=I_{2^{n-1}}\otimes R_y(\theta)`$,
$`\theta=\tfrac12\arccos(1/3)`$, the unrestricted zero-clean
[R73 theorem](../research/depth/CLEAN_AWARE_DEPTH_OBSTRUCTION.md) has
the sharp three-layer floor
$`c_0=\sqrt{2-(2+\sqrt2)/\sqrt3}\approx0.169714`$.
[R75](../research/depth/FOUR_LAYER_OPERATOR_RIGIDITY.md) gives the
four-layer floor $`\rho/2\approx0.135299`$, where
$`\rho=\sin(\pi/8)/\sqrt2`$, at arbitrary dirty width.
The [rare two-level cycle](../research/depth/ROBUST_DECISION_BIAS.md#zero-clean-six-band-floor) raises the zero-clean floor to six bands at $`\eta\lt\sin(\pi/24)/2`$ for sufficiently large n.
For typical [complete deepest-corner frames](../research/depth/ROBUST_DECISION_BIAS.md#complete-return-four-band-floor),
four bands have the sharp limiting worst-case error $`\sqrt{2-\sqrt2}`$
at any fixed clean count and arbitrary dirty width. A [two-table witness](../research/depth/ROBUST_DECISION_BIAS.md#complete-return-two-table-frame) allows any fixed polynomial clean budget. With one clean input,
five bands require [large axis intersections](../research/depth/ROBUST_DECISION_BIAS.md#complete-return-five-band-intersection) at both ends.

### One-clean midpoint restrictions

[R76](../research/depth/ONE_CLEAN_MIDPOINT_RIGIDITY.md) considers
$`V=V_2V_1`$, each half of depth at most two, and the actual
encoded clean observable $`S=V_1Z_CV_1^\dagger`$.
A Pauli S gives floor $`\rho/2`$; a Hermitian-Clifford S gives
an explicit positive width-independent floor. Terminal return alone
implies neither premise. An exactly returned occupied block of finite
projective order separately has floor $`1/196608`$; generic
Clifford+T circuits need not have finite projective order.

### One-clean inner spread

[R77](../research/depth/ONE_CLEAN_INNER_SPREAD.md) gives a positive
floor for every fixed number t of first-band axes anticommuting with the
incoming clean Pauli, independently of dirty width and crossing rank.
Minimizing over both two-band encoders and every native representation,
error $`2^{-L}`$ requires $`t_{\min}=\Omega(\log\log L)`$.
For the rotation witness, the [one-clean interface argument](../research/depth/ONE_CLEAN_NATIVE_INTERFACES.md)
sharpens this to a linear-in-L count of clean-active axes at both ends.

### Outer-axis overlap

[R97](../research/depth/OUTER_OVERLAP_RIGIDITY.md) gives a positive
floor depending only on $`r=\min\{\mu_A,\mu_B\}`$. For outer native
axis spaces, $`I=L_A\cap L_B`$ and $`\mu_A`$ is
$`\dim I`$ minus the number of individual A axes in I; define
$`\mu_B`$ similarly. Dirty width, inner spreads, crossing rank and
$`\dim I`$ may grow. Arbitrarily accurate four-layer sequences
must have both misalignments diverge in every admissible representation.
Exact return and large representation parameters alone give no obstruction;
[alternative native splits](../research/depth/FOUR_LAYER_REPRESENTATION_LIMITS.md)
must remain allowed.

### Middle crossing rank and the remaining gap

For the R74 rotation witness with fixed clean count a and middle crossing
rank r, the [precision estimate](../research/depth/FOUR_LAYER_LINEAR_PRECISION.md)
is $`2^{-O_a(r+1)}`$. Achieving error $`2^{-L}`$ requires $`r_{\min}=\Omega_a(L)`$
as L grows. With one clean qubit, the [adjacent crossings and common middle
directions](../research/depth/ONE_CLEAN_NATIVE_INTERFACES.md) also grow linearly
in L. These rank requirements allow large ranks within four layers.

At zero clean count the [scalar gap](../research/depth/FOUR_LAYER_SCALAR_GAP.md)
settles the four-layer Hilbert–Schmidt question and rules out an exactly
silent single-address response at seven or more address bits. An unrestricted
one-clean five-layer lower bound for the rotation witness remains open.

Two further restrictions apply at fixed precision. Some targets require
$`\Omega(\sqrt N)`$ T gates [outside the two widest layers](../research/depth/NATIVE_LAYER_COUNT_DISTRIBUTION.md)
under an $`O(\sqrt N)`$ T budget. An [explicit quartic family](../research/depth/QUARTIC_FRAME_MIXING.md)
requires linearly growing basis-mixing resources and admits constant native
depth. Both restrictions are compatible with constant depth at large width.

## Boolean-query lower bounds and the focused scout

| Actual native model | Established degree statement |
|---|---|
| At most one clean qubit, two bands | [Boolean XOR degree at most two](../research/depth/TWO_LAYER_DIAGONAL_RIGIDITY.md); higher degree has full-isometry floor $`\sin(\pi/8)/(2\sqrt2)`$ |
| Zero clean qubits, three bands | [Boolean XOR degree at most four](../research/depth/THREE_LAYER_NATIVE_STRUCTURE.md), with the same floor for higher degree |
| At most one clean qubit, three bands | [Exhaustive original-pair/no-pair closure](../research/depth/BOOLEAN_ORIGINAL_PAIR_COLLAPSE.md#9-complete-native-three-corollary-with-the-no-pair-constant-retained), sharpened by [central-parity reduction](../research/depth/CENTRAL_PARITY_QUADRATIC_REDUCTION.md): sign degree at most $`D_{\rm np}=D_3+576=480\,2^{43}+903`$, nonconstant XOR degree at most $`D_{\rm np}-1`$, with rounding radius strictly below $`2^{-530690}`$ |

These statements allow unrestricted intermediate Clifford/address mixing
and arbitrary dirty width. The tiny three-layer radius does not exclude
every fixed tolerance. The paired branch separately has sign/XOR bounds
six/five, or five/four at common active rank at least four.
[Two-call frame corner reductions](../research/depth/BOOLEAN_QUERY_FRAME_REDUCTION.md)
transfer suitable unrestricted query lower bounds; source-specific
grammars do not become unrestricted bounds by that transfer.

The [original physical-pair scout](../research/depth/FOUR_BAND_ORIGINAL_PAIR_SCOUT.md)
retains actual independent signed lists and the physical clean code.
The [center-transport analysis](../research/depth/FOUR_BAND_CENTER_TRANSPORT.md)
bounds the surviving original axes by $`\lfloor4k/3\rfloor`$ per band at
pairing nullity k. The [coupled six-wire trial](../research/depth/FOUR_BAND_CENTER_TRANSPORT.md#coupled-six-wire-endpoint-obstruction)
has complete error at least one quarter for every one-band output endpoint and every
T orientation of its fixed ten-T middle. A changed middle or additional non-Clifford
endpoint can alter this probe. [Route decisions](../research/ROUTE_DECISIONS.md#lower-scouts-and-settled-earlier-questions)
record the reopening conditions for these restricted models.

## Earlier endpoint constructions

<a id="proved-linear-count-families"></a>
<a id="bounded-diagonal-factorization"></a>
<a id="a-regular-fixed-tree-cayley-family"></a>
<a id="source-program-resynthesis"></a>

The [research catalogue](../research/README.md#constant-clean-high-precision-count)
retains promised families, fixed-tree/Cayley/scattering reductions,
source programs, diagonal/reflection architectures and their evidence.
Their method-specific missing steps are not gaps in Result C.
Proofs, negative results and historical outcomes remain at their original
paths; [route decisions](../research/ROUTE_DECISIONS.md) distinguish
current questions from superseded instructions.

## Full-circuit requirement

Charge source construction, tables, basis changes, queries, actual inverses,
amplification and workspace return on the same circuit, at the actual
requested precision. No QRAM, supplied precision state, measurement,
reset, postselection or uncharged coherent evaluator is permitted.
Certified preprocessing has no uniform efficiency claim. A lower bound
must apply to this full model; failure of one source, query interface,
schedule or factorization establishes only its stated limitation.
