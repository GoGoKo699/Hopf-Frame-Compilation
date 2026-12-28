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
| Theorem 2 · Complete frames | The [four-pass construction](../research/depth/LOG_STAR_FRAMES.md) gives $`2^{O(1+\log^* n)}`$ depth for both families with joint return error and zero clean ancillas. The [seven-layer worst-case lower bound](#constant-depth-frontier) holds for sufficiently large $`n`$ with one clean ancilla, even at arbitrary finite dirty width and gate counts. |
| Theorem 1 · Arbitrary pure states | $`2^{O(1+\log^* n)}`$. Restrict a [phase-dressed frame](HOPF_INTERFACE.md#6-phase-dressed-complex-magnitude-frame) to the zero system input. The error includes joint work return. A state preparer may choose any completion, so the frame lower bound does not transfer. |
| Theorem 3 · Exact Boolean lookup | [Relative clock readout](../research/depth/RELATIVE_CLOCK_WINDOWS.md) and [alignment](../research/depth/SIGNED_CLOCK_ALIGNMENT.md) enable a [general word query](#exact-word-queries-and-frame-depth) with zero clean ancillas and exact return. For one output bit, $`O(\sqrt N)`$ borrowed qubits and T gates suffice at $`2^{O(\sqrt{\log\log(n+4)})}`$ depth. The frame construction uses multiple output lengths and widths. |
| [Exact borrowed return](ZERO_CLEAN_FRAMES.md) | Without initialized helpers and with borrowed budget $`B`$, the sharp phase-dressed condition at error $`2^{-L}`$ for integer $`L\ge6`$ is $`n+\min\{B,3\}\ge L+2`$. Both counts are optimal in that range. Depth matches $`\Theta(NL/(n+B)^2)`$ when the width term dominates. |
| Gate counts | [Clifford resynthesis](../research/depth/CLIFFORD_COUNT_AT_SQUARE_ROOT_WIDTH.md) gives sharp worst-case gate counts for Theorems 1 and 2 without increasing T-depth. |

For fixed $`L`$, [exact borrowed return](../research/depth/EXACT_WORK_TRANSFER.md)
costs at most $`O_L(N/w^2+2^{C\sqrt{\log\log(n+4)}})`$ T layers with
$`w=\min\{n+B,\sqrt N\}`$. This includes all real frames at every budget
and the phase-dressed family in the stated range. Can the joint bound
also be achieved with literal work factorization? Here $`\log^*n`$ counts
iterations of the binary logarithm to reach at most one.

### Complete-frame contract and precision tradeoffs

For $`n\ge1`$ and $`0\lt\eta\le1/64`$, put
$`L=\max\{6,\lceil\log_2(1/\eta)\rceil\}`$. The [complete-frame error](../manuscript/PUBLICATION_SCOPE.md#the-common-error-contract)
covers every column, literal phases, leakage and return of arbitrary
borrowed inputs entangled with a reference. Write $`a,b`$ for clean and
borrowed qubits and $`G`$ for the elementary Clifford count.

<a id="precision-uniform-two-clean-count"></a>
<a id="precision-uniform-one-clean-count"></a>
<a id="optimal-banked-count"></a>

## Result C: the one-clean count frontier

Use $`B=L+n+7`$ for real frames and $`B=L+n+8`$ for phase-dressed
frames. With $`a=1`$, [Result C](../manuscript/PUBLICATION_SCOPE.md#result-c-the-one-clean-count-theorem)
gives $`T=O(N+L)`$ for $`b\ge B`$, matching at $`b=B`$ when $`L\ge n`$.
The [banked bound](../research/endpoint/GROWING_SOURCE_COMPILER.md#12-optimal-banked-count-frontier)
$`T^\star=\Theta(\sqrt{NL}+L+NL/b)`$ holds for $`b\ge2B`$.
The transition $`B\lt b\lt2B`$ and base width at $`L\lt n`$ have no
general matching claim here. These are count bounds only.

## Constant-clean high-precision count

At $`L=N`$ and $`n\ge3`$, the [two-clean endpoint](../manuscript/PUBLICATION_SCOPE.md#distinct-endpoint-and-remaining-depth-question)
attains $`T^\star=\Theta(N)`$ for both families at $`b=N+n+7`$,
saving one dirty qubit relative to the one-clean phase-dressed allocation.

## Large-width T-depth

For every integer $`n\ge1,L\ge6`$, [R96](../research/depth/ALL_PRECISION_LINEAR_DEPTH.md)
uses one clean qubit and $`b\ge17B`$ with the [family-specific reservation](#result-c-the-one-clean-count-frontier)
above. One circuit attains full error at most $`2^{-L}`$ with

```math
T=O(\sqrt{NL}+L+NL/b),\qquad G=O(NL),\qquad
D_T=O(NL/b^2+L+\ell),\qquad \ell=\log_2(n+2).
```

The T-count is optimal throughout. [Result D](../manuscript/PUBLICATION_SCOPE.md#result-d-all-precision-count-and-depth)
uses the same widths and counts with its earlier R79 depth bound.

**What precision forces.** With $`k`$ clean inputs and unrestricted dirty width,
a uniform deepest rotation [forces](../research/depth/PRECISION_COUNT_DEPTH_TRADEOFF.md)
$`D_T T\ge (L-\log_2 25)^2/((k+1)\ln 4)`$ in the full initialized-isometry norm.
Thus for $`L\ge N`$, R96 achieves worst-case optimal $`D_T=\Theta(L)`$
at one clean input, $`T=O(L)`$ and $`G=O(NL)`$. With $`O(t)`$ additional clean inputs,
[R105](../research/depth/CLEAN_SPACE_PRECISION_DEPTH.md) comes within a logarithmic
factor of this R103 lower bound for $`1\le t\le L/P(n)`$ and a fixed polynomial $`P`$.
For sufficiently large fixed $`u`$, the construction uses $`O(L/\log^u(L+2))`$ clean inputs
to achieve $`O(\log^{u+1}(L+2))`$ depth with the same counts and dirty thresholds.

**Improvements with one clean qubit.**
[R99](../research/depth/PROGRAMMED_ROTATION_DEPTH.md) retains R96’s count and workspace bounds
with depth $`O(NL/b^2+\ell+\log_2^2(L+2))`$ through $`L\le cn`$.
[R100](../research/depth/GEOMETRIC_CHUNK_DEPTH.md) retains them for
$`n^{1/4}\le L\le2^{c'n}`$ with $`s=\log_2(L+2)`$ and depth

```math
D_T=O\!\left(NL/b^2+\min\{(1+L/n)s^2,\ (1+L/n)s+L^{1/8}\ell\}\right).
```

At $`b=\Theta(\sqrt{NL})`$, R100 gives $`o(L)`$ for $`\log_2 L=o(n)`$. [R102](../research/depth/COMPACT_PROGRAM_PRECISION.md) gives $`O(NL/b^2+(1+L/n)\ell)`$ for $`6\le L\le2^{c''n}`$.
The bounds match worst-case depth where $`NL/b^2`$ dominates.

At the same one-clean widths, [R104](../research/depth/EXACT_KEY_COVER_PRECISION.md)
covers $`2^{cn}\le L\le N`$. For $`t=\Theta(1+\log(2+\sqrt{N/L}))`$,
its additive depth is $`O(L\log(t+2)/t)`$, hence $`o(L)`$ if $`L=o(N)`$.
The [depth catalogue](../research/README.md#large-workspace-t-depth) includes
the intermediate [R101 construction](../research/depth/GROUPED_PROGRAMMED_PRECISION.md)
and the proofs behind these comparisons.

### Complete real frames with shared rotations

For $`q=n^{o(1)}`$, allow arbitrary rotations on the upper q levels. Inside
each resulting prefix subtree, require a shared actual rotation at each lower
depth. At fixed precision and square-root dirty width, the complete frame
has $`D_T=O_L(\log(q+\log(n+4)+2))`$, hence $`o(\log n)`$, with
one clean qubit, $`T=O_L(\sqrt N)`$, $`G=O_L(N)`$ and full return. Polylogarithmic q
gives doubly logarithmic depth. The general family permits independent
deepest-level entries. [Proof and related families](../research/depth/PREFIX_ROTATION_PROFILES.md)

## Complete query transfer and constructive target

The [guarded count](../research/depth/GUARDED_COUNT.md) and
[approximate lookup](../research/depth/LOG_STAR_FRAMES.md#word-lookup)
improve the fixed-accuracy joint bound. Parallel short reference columns
and local helper removal avoid the doubly logarithmic overhead below.
The exact-return transfer continues to use exact lookup.

### Exact word queries and frame depth

[R98](../research/depth/QUERY_DEPTH_FRAME_TRANSFER.md)
takes the [full word-query guarantee](../manuscript/PUBLICATION_SCOPE.md#theorem-3)
at every eligible width, with additive source depth $`d`$. Intermediate
address motion is allowed. For fixed $`L\ge6`$ both frame families attain
optimal-order T-count at the R96 allocations, with $`G=O_L(N)`$ and

```math
D_T=O_L\!\left(N/b^2+d(2n+10)+\log_2\log_2(n+4)\right).
```

The [approximate extension](../research/depth/APPROXIMATE_QUERY_FRAME_TRANSFER.md)
needs only constant source accuracy for each fixed L, with uniform
simultaneous budgets at that requested accuracy. It supplies no source.
The [direct construction](../research/depth/SIGNED_CLOCK_ALIGNMENT.md#5-normalization-and-fixed-accuracy-frames) gives
$`d(p)=O(\sqrt{\log(p+2)}\,(\log\log(p+4))^4)`$. The [recursive refinement](../research/depth/SHIFTED_KEY_ROUTING.md) gives
$`d(p)=2^{O(\sqrt{\log\log(p+4)})}`$ with no growing-L claim.

[Shared-layer fusion](../research/depth/POLYNOMIAL_OVERHEAD_INDICATOR_FUSION.md#shared-layer-indicator-fusion)
allows a fixed singly exponential source cost on a constant fraction of
the address. For a single fixed source error below $`1/\sqrt2`$, check
exact address preservation or [summable address motion](../research/depth/POLYNOMIAL_OVERHEAD_INDICATOR_FUSION.md#fixed-tolerance-summable-address-source).

## Paid source interfaces and their limits

For [scalar sign queries](../research/depth/PRESCRIBED_SCALAR_TABLES.md)
the depth overhead depends on the source. [Pair-reflection amplification](../research/depth/PRESCRIBED_SCALAR_TABLES.md#pair-reflection-scalar-amplification)
assumes exact address preservation on every input. The [one-clean decision
alternative](../research/depth/PRESCRIBED_SCALAR_TABLES.md#one-clean-decision-source)
allows address motion but requires a uniform spectral gap on the entire
initialized code. Its [square-root-width transfer](../research/depth/PRESCRIBED_SCALAR_TABLES.md#square-root-width-signed-gap-transfer)
does not interpolate to every width. For a fixed-error scalar sign, the
[new word approximation](../research/depth/LOG_STAR_FRAMES.md#word-lookup)
already works at every eligible width. Sandwich Z on a borrowed bit
between a one-bit lookup and its adjoint, then apply Z again. At exact
lookup the old bit cancels and only the prescribed sign remains.
Two substitutions cost at most twice the lookup error. The corresponding
doubly logarithmic bound for **exact** general signs remains open.

The [raw-decision bound](../research/depth/BOOLEAN_QUERY_FRAME_REDUCTION.md#raw-decision-count)
at a fixed Pauli readout requires $`\Omega(2^{p/2})`$ T gates in the worst
case on $`p`$ address bits, even with arbitrary width, garbage and arbitrarily
small strict basis bias.
[Gauss decisions](../research/depth/GAUSS_SUM_QUERY_ENCODING.md#constant-depth-raw-decisions)
match this at constant depth but fail on some product superpositions.
A growing-depth lower bound must use more than strict basis bias.

For the zero-clean Pauli-source interface, the
[three-band source theorem](../research/depth/THREE_BAND_LOOKUP_SOURCE_OBSTRUCTION.md)
excludes native source depth at most three for addresses of at least seven
bits at complete observable error below
$`\sin(\pi/8)/(2\sqrt2)`$. Clifford interlayers, intermediate address
motion and arbitrary dirty width are unrestricted. This is a constant
bound on a source whose Pauli derivative is lookup; it is not a growing
frame-depth lower bound or a theorem about initialized-clean sources.

See [query transfers and promotion](../research/README.md#complete-query-transfers-and-clean-source-promotion),
[encoded copy](../research/README.md#encoded-copy-and-field-bank-tools),
[other sources](../research/README.md#constructive-components-and-source-candidates)
and [their limits](../research/README.md#source-specific-limits-and-failed-compositions)
for the full hypotheses. The [route decisions](../research/ROUTE_DECISIONS.md)
record what would warrant reopening each approach.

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
