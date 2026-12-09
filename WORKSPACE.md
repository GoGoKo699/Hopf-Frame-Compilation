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

The [masked-unit reduction](research/depth/NORMALIZED_INDICATOR_TRANSFER.md#a-returned-masked-unit-suffices)
turns a returned masked lookup into the complete indicator. It cancels the mask
using the same arbitrary work at the supplied program and at program zero.
The missing step is a physical source at sublogarithmic native depth. The
[feedback and recovery checks](research/ROUTE_DECISIONS.md#stopped-source-words)
identify where the tested layouts fail.

<a id="current-depth-frontier"></a>

## Destination and strongest established statements

For $`N=2^n`$, the target is $`o(\log n)`$ native T-depth at full-frame
operator error $`1/64`$, with one clean input, $`O(\sqrt N)`$ dirty qubits,
$`O(\sqrt N)`$ T gates and $`O(N/n)`$ elementary Cliffords on the same
circuit. Preserve the joint action on every logical input and arbitrary
dirty work, including work entangled with a reference.

[R96](research/depth/ALL_PRECISION_LINEAR_DEPTH.md) gives the
$`O(\log n)`$ upper bound at square-root dirty width and T-count.
[Exact Clifford resynthesis](research/depth/CLIFFORD_COUNT_AT_SQUARE_ROOT_WIDTH.md)
supplies the simultaneous Clifford budget. The
[resource frontier](docs/OPEN_PROBLEM.md#current-status) records the finite
worst-case floor and the structured families.

<a id="main-unfinished-route-and-exact-missing-operation"></a>
<a id="research-plan-prove-a-complete-decision-mechanism-before-extending-a-word"></a>
<a id="1-main-construction-select-a-mechanism-at-its-recovered-cost"></a>

## Next task: implement a returned masked unit

For p address bits, find a native word that adds the HRT unit
$`1+F(m(w)+s(x))`$ to an arbitrary coefficient bank, with
$`s(x)=\sum_i x_i t_i`$ and $`F`$ the inverse HRT logarithm. Its zero-program
companion must use the same arbitrary input work $`w`$ and same mask
$`m(w)`$. The [source contract](research/depth/NORMALIZED_INDICATOR_TRANSFER.md#a-returned-masked-unit-suffices)
requires $`o(\log p)`$ depth, a fixed number of clean inputs, a fixed
$`2^{O(p)}`$ discovery budget and initialized-isometry error at most
$`1/256`$ per returned word. It gives the corresponding tolerance for
a consuming word.

For a new candidate, state how its physical layout pays the feedback
normalization or how its full input-output amplitudes establish the
visible lookup before recovery. Charge the actual adjoints, all
recovery and every borrowed register. A pass is an all-size source
with the stated depth and operator contract.

### Work cycle and decision points

1. Specify the physical word, its input and output registers, and the operation that could improve the depth scaling.
2. Check the first unresolved operator identity on arbitrary inputs. Use a finite fixture when it can identify a concrete failure.
3. If the same deficit recurs, use the [recorded reopening condition](research/ROUTE_DECISIONS.md#stopped-source-words) to decide whether a changed mechanism is warranted.

<a id="the-two-useful-source-interfaces"></a>
<a id="other-retained-results-and-alternatives"></a>

### Retained routes

The [complete indicator](research/depth/NORMALIZED_INDICATOR_TRANSFER.md),
[one-clean signed-gap source](research/depth/PRESCRIBED_SCALAR_TABLES.md#one-clean-decision-source)
and [direct frame transfer](research/depth/BOUNDED_DENSITY_DEPTH.md#bounded-density-scalar-transfer)
remain sufficient interfaces under their stated budgets. The
[route register](research/ROUTE_DECISIONS.md#find-the-decision-for-the-proposed-operation)
and [route history](research/ROUTE_HISTORY.md) retain the earlier candidates.

<a id="3-independent-lower-bound-through-a-growing-number-of-layers"></a>

A logarithmic worst-case lower bound at infinitely many sizes would
settle the same question. The [signed packing](research/depth/FULL_SIGN_CHOI_PACKING.md)
and [two-wide-layer reduction](research/depth/HOPF_RETURN_CONDITIONED_RECORD.md)
are available for an argument that controls arbitrary Clifford interlayers.
The bounded-Pauli-spread obstruction from the read-only session is scoped
to its spread hypothesis.

## Stopped routes, reopening conditions and superseded instructions

The previous multi-route work plan is superseded by the masked-unit
task above. Consult the [route register](research/ROUTE_DECISIONS.md#find-the-decision-for-the-proposed-operation)
for a specific operation and its reopening condition. The
[fixed-angle phase source](research/depth/COHERENT_COUNTER_SOURCE.md#a-finite-angle-precision-target-suffices)
still requires a third-root relative word outside the
[screened phase gauge](research/depth/COHERENT_COUNTER_SOURCE.md#public-phase-gauge-screens)
and a paid recurrence.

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
