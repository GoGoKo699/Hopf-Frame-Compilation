# Continuing workspace

<a id="mandate"></a>

Work only in **GoGoKo699/Hopf-Frame-Compilation**. Modification and merge
are authorized. The sole active question is whether every complete real or
phase-dressed complex magnitude frame on $`n`$ qubits admits $`o(\log n)`$
native T-depth at the fixed accuracy, gate counts and workspace below.
Manuscript drafting and the changed-decoder supplement are separate tasks.

This checkpoint owns the current question and next action. Use the proof homes for derivations and the route register for reopening conditions.

<a id="current-checkpoint-native-source-scope-and-complete-readout"></a>

## Current checkpoint

[Paired dirty lifts and real-block rejection](research/depth/REAL_PAIRED_LIFT_REJECTION.md)
raise the real floor from six to seven using [PR #304's signed law](research/depth/TWO_BANK_SIGNED_LAW.md).
[Exact Clifford resynthesis](research/depth/CLIFFORD_COUNT_AT_SQUARE_ROOT_WIDTH.md)
settles the simultaneous Clifford order at square-root allocation.

Start with the [complete indicator](research/depth/NORMALIZED_INDICATOR_TRANSFER.md).
Can a one-clean decision read an arbitrary addressed bit coherently and still
beat logarithmic depth after amplification, output and work return? A direct
full-frame construction at the same budgets also answers the question.

<a id="current-depth-frontier"></a>

## Destination and strongest established statements

At error $`1/64`$ with one clean input, both families have a
[seven-layer worst-case floor](research/depth/REAL_PAIRED_LIFT_REJECTION.md)
for sufficiently large n at arbitrary finite width and counts. With $`N=2^n`$
and sufficient square-root dirty width, [R96](research/depth/ALL_PRECISION_LINEAR_DEPTH.md)
gives $`O(\log n)`$ depth and $`T=O(\sqrt N)`$. The [sharp simultaneous Clifford
order](research/depth/CLIFFORD_COUNT_AT_SQUARE_ROOT_WIDTH.md) is $`\Theta(N/n)`$.
For a [real family with shared rotations](docs/OPEN_PROBLEM.md#complete-real-frames-with-shared-rotations),
two angles per lower level indexed by the first address bit already give
$`O(\log\log n)`$ depth. The general target allows independent angles at
every node and arbitrary leaf phases in the complex family.
[R79](manuscript/PUBLICATION_SCOPE.md) is selected Result D.

<a id="main-unfinished-route-and-exact-missing-operation"></a>

## Research plan: prove a complete decision mechanism before extending a word

Completion means $`o(\log n)`$ T-depth at full-frame error $`1/64`$, with one
clean input, $`O(\sqrt N)`$ dirty qubits, $`O(\sqrt N)`$ T gates and
$`O(N/n)`$ elementary Cliffords on the same circuit. The exact Clifford
rewrite above supplies the Clifford budget at that width and T-count with
no extra T rounds. A worst-case logarithmic obstruction under these budgets
would also settle the question.

For the [joint dirty-key operation](research/depth/DIRTY_KEY_JOINT_OPERATOR.md),
change the intermediate basis dynamics or synthesize a complete recovery whose
output no longer exposes the exact select predicate.

### 1. Main construction: select a mechanism at its recovered cost

The [one-clean decision interface](research/depth/PRESCRIBED_SCALAR_TABLES.md#one-clean-decision-source)
allows raw garbage, nonflat accepted spectra and nonzero marked acceptance.
For a programmable bank, its sufficient premise is
$`[M_p,\Omega]=0`$ and $`\Omega M_p\succeq\gamma(p)I`$, where
$`M_p=J^\dagger V_p^\dagger Z_cV_pJ`$ and $`\Omega=(-1)^{Y_x}`$.
The sign and margin must hold on the entire initialized code, with arbitrary
principal work and references. Computational-basis bias is insufficient.

Same-signal sharpening, bank Hadamards and the paid one-clean vector promotion
give a complete indicator. At fixed tolerance, the sufficient recovered-depth
criterion is

```math
\gamma(p)^{-1}\bigl[d_V(p)+1+\log(1/\gamma(p))\bigr]=o(\log p).
```

Use the [fixed singly exponential source contract](research/depth/POLYNOMIAL_OVERHEAD_INDICATOR_FUSION.md#fixed-singly-exponential-source-overhead)
with a common exponent across tolerances. Charge native signal accuracy before recovery.

The [three-stage family](research/depth/BANK_COUPLED_SELECTOR_DYNAMICS.md#single-hole-signed-gap)
stays stopped. Reopen with a changed complete work operator or a
uniformly separating recovery within the source budget.

The bounded alternative is a **prescribed-table** decision retaining
$`T,w=O(2^{a/2})`$ and $`G=O(2^a)`$ after recovery. At constant gap
the [square-root transfer](research/depth/PRESCRIBED_SCALAR_TABLES.md#square-root-width-signed-gap-transfer)
accepts depth $`O(\log a/\log\log a)`$. The
[complete root commutator](research/depth/PRESCRIBED_SCALAR_TABLES.md#root-commutator-readout)
sets the full-space error by the forbidden root-X block, without a
promise on the work state. The tested classical, Clifford-fiber, and
single-Fourier graph words retain the old address cost. A single fixed interior with
[short endpoint descriptions](research/depth/PRESCRIBED_SCALAR_TABLES.md#table-dependent-gaussian-endpoints)
fails with table-dependent Gaussian boundaries. Test joint address and
work action. A two-band Clifford-seed copy needs a
[shared dressed span](research/depth/CLIFFORD_SEED_COPY_STRUCTURE.md#two-copy-band-dressed-intersection)
and correct literal endpoint signs.

For an alternative programmable source, use the
[partial particle–hole criterion](research/depth/BANK_MOTION_WALSH_INDICATOR.md#partial-particle-hole-determinant).
A real mode word can move modes internally. Its restriction to the modes
selected by the bank must have the correct orientation, and the sum of
its final cross-block principal angles must be uniformly small.
Give an actual bank-dependent candidate and check both orientations
on the same address with opposite selected bits. The unchanged
bank-independent one-mode lift would need a trace-norm certificate.
The [character-access results](research/depth/BANK_MIXING_AND_LOOKUP_PHASE.md#coherent-bank-character-queries)
give a separate test of work-mask multiplicities, and the two-visit
escape still owes the two addressed translations at improved depth.

The [reference-side triangle](research/depth/BOUNDED_DENSITY_DEPTH.md#signed-carleson-paraproduct)
has constant call multiplicity. Its [reverse](research/depth/BOUNDED_DENSITY_DEPTH.md#reverse-triangle-contains-complete-frame)
contains a complete frame for a fixed balanced reference. Test a joint
assembly or a reference that changes with the bottom choice.
In marker coordinates, the [heavy-path adapter](research/depth/WEIGHTED_CHAIN_FACTORIZATION.md#reversible-logical-marker-pair-adapter)
pays pair relabeling at $`O(\log n)`$ depth. Preparing the two
overlap sources, in particular the coherent depth choice for deep
markers, is the next operation. A separate exact gap-one validity
test would already read an arbitrary table.

### 2. Phase synthesis stays paused under its specific reopening condition

The [two fixed angles](research/depth/COHERENT_COUNTER_SOURCE.md#a-finite-angle-precision-target-suffices)
require error $`2^{-s}`$, zero clean inputs, depth $`o(\log(s+2))`$ and
$`2^{O(s)}`$ resources. Reopen with a public third-root word outside the
[screened phase gauge](research/depth/COHERENT_COUNTER_SOURCE.md#public-phase-gauge-screens)
and a paid recurrence. The actual public relative word must meet the
[component-rank requirement](research/depth/ROBUST_DECISION_BIAS.md#the-same-components-constrain-literal-phase-precision).

<a id="3-independent-lower-bound-through-a-growing-number-of-layers"></a>

### 3. Lower bounds on the same depth question

Start with [dense signed Choi packing](research/depth/FULL_SIGN_CHOI_PACKING.md).
There are $`M=N/4`$ independent real sign bits. An $`o(N)`$-bit description at
RMS error $`1/(1024\sqrt M)`$ for each fixed depth would prove unbounded depth
for both families. Uniform control through $`d\le c\log\log n`$ would give
$`\Omega(\log\log n)`$, which is compatible with a sublogarithmic compiler.
Use such an intermediate bound to test which mechanisms can reach the target.
The [smaller selector test](research/depth/SELECTOR_MAGNITUDE_PACKING.md)
remains available at its own magnitude precision and support scale.

Pilot the [two-wide-layer reduction](research/depth/HOPF_RETURN_CONDITIONED_RECORD.md)
with the inherited return tests and no exceptional rotations. Bound the signed
profiles of complete compatible pairs across all representatives. A single
layer already has $`\Omega(N)`$ bits of response data across arbitrary next
layers, even with a dirty Bell projector. Counting the compatible components
also fails: exponentially many exact inverse matches give the same identity
target. Keep complete return and coherent signed amplitudes in the record.
The [zero-clean transfer](research/depth/PINCHED_POLAR_SIGN_PROMOTION.md)
can use the corresponding literal-sign lower bound just above $`1/64`$.

### Work cycle and decision points

1. Before extending a route, specify one candidate's full operator or record, allocation, valid parameter range and source of scaling gain. Check its reopening condition in the route register.
2. Derive an all-size operator or covering estimate and its paid resource/error bounds. For a recursive proposal, inspect two symbolic levels before assuming it iterates. Use small exact fixtures to test specific identities or counterexamples.
3. Audit the complete native costs, actual inverse and arbitrary dirty/reference action. A successful component must pass the existing full-frame transfer at its actual requested tolerance.
4. Choose explicitly: continue a qualifying mechanism, revise a concrete failed premise, or retire the candidate. Keep the joint construction and lower-bound investigations independent of the phase outcome.
5. Integrate only established results and decision-relevant failures in their existing homes, run the required checks, and replace this checkpoint with the next unpaid operation.

<a id="the-two-useful-source-interfaces"></a>
<a id="other-retained-results-and-alternatives"></a>

### Choose a complete source interface

| Alternative entry point | First operation to establish |
| --- | --- |
| [Complete indicator](research/depth/NORMALIZED_INDICATOR_TRANSFER.md) | Toggle the addressed bit on an arbitrary dirty bank in sublogarithmic native depth at error $`1/64`$, with a fixed number of initialized bits and a fixed singly exponential resource envelope. Intermediate address and bank motion are allowed. The transfer pays actual inverses, address and work recovery, precision and native sharing. |
| [One-clean scalar decision](research/depth/PRESCRIBED_SCALAR_TABLES.md#square-root-width-signed-gap-transfer) | On the entire initialized code, $`M=J^\dagger V^\dagger Z_c VJ`$ needs sign $`D_f\otimes I`$ and a uniform positive gap for any prescribed table f on a bits. Raw garbage is allowed. With $`T,b_{\rm dirty}=O(2^{a/2})`$ and $`G=O(2^a)`$, depth $`O(\log a/\log\log a)`$ suffices at $`b=\lceil K_L\sqrt N\rceil`$. The transfer pays for amplification, promotion and reversal. |
| [Direct positive-frame construction](research/depth/BOUNDED_DENSITY_DEPTH.md#bounded-density-scalar-transfer) | A paid reference and target-to-reference density in a fixed positive interval give constant scalar-call multiplicity. Extending to general frames must accommodate the [embedded Boolean table](research/depth/BOOLEAN_QUERY_FRAME_REDUCTION.md#near-uniform-positive-frames), already present for strictly positive near-uniform targets. |
| [Lower bound from complete return](research/depth/TEMPORAL_AXIS_BIAS.md#two-boundary-cones-of-returned-probes) | Compress the completed dense-table contraction at a genuinely noncommuting cut. The [rare cycle](research/depth/ROBUST_DECISION_BIAS.md#rare-cycle-reflection-upper) already has constant depth at fixed error. |

## Stopped routes, reopening conditions and superseded instructions

Look up the proposed operation in [route decisions](research/ROUTE_DECISIONS.md#find-the-decision-for-the-proposed-operation) before revisiting it.
In particular, check the [separated-block margin](research/depth/PRESCRIBED_SCALAR_TABLES.md#two-address-block-margin) for split-address sources,
the [Gauss example](research/depth/GAUSS_SUM_QUERY_ENCODING.md#constant-depth-raw-decisions) for basis-only decisions and
the [sparse-bank dimension bound](research/depth/GATEWISE_READ_ONLY_EQUALITY.md#sparse-code-preprocessing) for preprocessing.
The register records the excluded class and what would reopen it. Historical session prompts describe earlier work.

<a id="research-decision-and-stopping-rules"></a>
<a id="continuing-toward-the-general-answer"></a>
<a id="read-by-claim"></a>

## Working contract and reading map

Prefer analytic identities and a few exact fixtures. Preserve literal phases,
every logical column, coherent address and arbitrary dirty/reference inputs,
actual native adjoints, and all clean leakage and work return. No QRAM, free
loading or precision states, unpriced clean history, resets or postselection.
A suffix is clean only on its active sector; inactive action needs its own
proof. Separate general theorems, conditional interfaces, components and
representation limits. Internal audits and finite checks do not replace
analytic proof or external technical review.

| Information that changed | Update its authoritative home |
| --- | --- |
| Construction or proof | Existing proof home; [research catalogue](research/README.md) locates it. Change the index only for a new home or changed role. |
| Mechanism assessment or reopening condition | [Route decisions](research/ROUTE_DECISIONS.md), linked to the proof. |
| Bottleneck or next action | Replace this checkpoint; keep detailed outcomes in existing proof/route homes. |
| General theorem or global gap | [Resource frontier](docs/OPEN_PROBLEM.md). Selected A–D statements belong in [publication scope](manuscript/PUBLICATION_SCOPE.md); [proof map](docs/README.md) owns dependencies. |
| Evidence or attribution | Relevant tests and [verification catalogue](docs/reference/VERIFICATION_CATALOGUE.md); [source catalogue](docs/reference/SOURCE_CATALOGUE.md) owns attribution and stable IDs. |
| Validation procedure or upstream baseline | [Research validation](scripts/README.md#research-validation) or [SYNC](SYNC.md), respectively. |

<a id="refurnishing-policy"></a>

Update only affected homes. Keep summaries as links plus decision-relevant
scope. Preserve unique attempts, stable identifiers, inbound anchors, tests
and receipt hashes; change mechanisms when complete synthesis restores the old cost.

## Restore and verify

Check worktree status and remote, fetch main, and compare it to the scientific baseline above.
Preserve unrelated work. Follow the proof links for the chosen operation.

[Research validation](scripts/README.md#research-validation) owns focused
iteration checks and the complete ten-command final gate. Complete focused
[visual checks](assets/README.md#rendering-checks) before the memory-heavy
numerical suite; full presentation CI covers the corpus. For proof moves,
compare mathematics and audit old and new links. Record exact-tree receipts
in the review record and merge after required checks pass.
