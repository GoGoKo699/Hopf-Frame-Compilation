# Continuing workspace

<a id="mandate"></a>

Work only in **GoGoKo699/Hopf-Frame-Compilation**. Modification and merge
are authorized. The paper is **Sublogarithmic T-Depth for Complete Hopf Frames**.
Start from the [nine-section plan](manuscript/README.md), the
[proof walkthrough](REVIEW.md) and the [three theorem statements](manuscript/PUBLICATION_SCOPE.md).
The signed-clock proof settles the sublogarithmic question. The remaining
constant-depth questions for states and frames are distinct. The
changed-decoder supplement remains separate.

<a id="current-checkpoint-native-source-scope-and-complete-readout"></a>

## Current checkpoint

Theorem 2 on complete frames is central. Theorem 1 is its state
corollary. The theorem numbers and original anchors remain stable.
To check the proof, start with the word queries underlying Theorem 3. The
[transfer](research/depth/QUERY_DEPTH_FRAME_TRANSFER.md) needs several
output lengths and widths. After Clifford resynthesis, restrict the
complete operator to its state column. Only the query promises exact
workspace return among the three theorems.

For [zero initialized helpers at fixed precision](docs/JOINT_RETURN_FRAMES.md),
check cancellation on all suffixes and literal phases on every borrowed
word. The error includes the joint return of the borrowed register.

For the [separate exact-return result](docs/ZERO_CLEAN_FRAMES.md),
check the determinant restriction, recursive leaf phase and variable
table widths against the [finite tests](tests/test_zero_clean_frames.py).
At error $`2^{-L}`$, $`L\ge6`$, the sharp phase-dressed condition with
no clean qubit is $`n+\min\{B,3\}\ge L+2`$. The
[companion paper](https://github.com/GoGoKo699/Borrowed-Qubit-State-Preparation) treats state preparation and initialization.
The [source map](docs/SOURCE_MAP.md) distinguishes the shared clocks
from the later rotation and lookup arguments.

The sublogarithmic construction compares **ratios** of unknown Fourier labels. Within
each row, a tree of pairwise ratios lets all distributed clocks contribute
the same odd multiple of the mismatch count. The counter starts at an
unknown label. Comparing its old and new values in units of the root
clock detects a match exactly. The final bit is independent of the
entire clock sector. Distinct rows can therefore run on disjoint private
registers with only the address shared.

<a id="current-depth-frontier"></a>

## Destination and strongest established statements

For $`N=2^n`$, with no initialized helpers and full error at most $`1/64`$,
both prescribed families have a single native circuit with

```math
 \begin{aligned}
 D_T&=2^{O(\sqrt{\log\log(n+4)})}=(\log n)^{o(1)},\\
 T,\ b_{\rm dirty}&=O(\sqrt N),\qquad G=O(N/n).
 \end{aligned}
```

This includes all columns, literal phase, arbitrary dirty inputs and
references, leakage and work return. It uses terminating classical
preprocessing with no efficiency claim. The construction is asymptotic.
Its auxiliary table sizes can be very large.

The [direct proof](research/depth/SIGNED_CLOCK_ALIGNMENT.md) already gives
$`O(\sqrt{\log(n+2)}\,(\log\log(n+4))^4)`$. The stronger bound uses
[recursive key routing](research/depth/SHIFTED_KEY_ROUTING.md).

The [resource frontier](docs/OPEN_PROBLEM.md#current-status) distinguishes
this result from [R96](research/depth/ALL_PRECISION_LINEAR_DEPTH.md) at
growing precision. R79 is supporting Result D. In older records,
“selected Result D” and “Results A–D” refer to the
[supporting results](manuscript/PUBLICATION_SCOPE.md#supporting-results).
The seven-layer lower bound is specific to the complete-frame problem.

<a id="main-unfinished-route-and-exact-missing-operation"></a>
<a id="research-plan-prove-a-complete-decision-mechanism-before-extending-a-word"></a>
<a id="1-main-construction-select-a-mechanism-at-its-recovered-cost"></a>
<a id="next-task--find-a-jointly-accessible-family-of-translates"></a>

## Proof and audit order

1. [Relative extraction](research/depth/RELATIVE_CLOCK_EXTRACTION.md) uses a short probe list. Check that the success event tests the ratio and that the symmetrized success probability is dyadic. One coherent amplification step is then exact.
2. [Relative windows](research/depth/RELATIVE_CLOCK_WINDOWS.md) correct the **entire** residual numerator phase. Check that the extracted digits occupy retired wires and the small initialized bank is reused.
3. [Ternary key routing](research/depth/TERNARY_KEY_ROUTING.md) removes that bank once. Check zero-key selection, cancellation on its orthogonal complement and the two complementary root sectors.
4. [Alignment](research/depth/SIGNED_CLOCK_ALIGNMENT.md) uses three edge matchings, four visits to the joint ratio shift and exact displaced indicators. Check the arithmetic sign, all actual adjoints and disjoint T targets across rows.
5. [Normalization and frame transfer](research/depth/SIGNED_CLOCK_ALIGNMENT.md#5-normalization-and-fixed-accuracy-frames) use three balanced blocks, the R91 allocation, R98 and exact Clifford resynthesis. The source is exact, so the frame approximation budget is unchanged.
6. [Recursive improvement](research/depth/SHIFTED_KEY_ROUTING.md) replaces the ternary step with reversible binary shifts. Check the collision count, the strictly smaller input arities, the constant number of recursive table layers and the final volume induction.
7. [State preparation and counts](manuscript/PUBLICATION_SCOPE.md#proof-of-the-main-results) follow from the phase-dressed frame and the separate state lower bounds. Distinguish the joint vector error from the independent exact-reset construction using initialized ancillas.

### Internal audit of [3e1dde48](https://github.com/GoGoKo699/Hopf-Frame-Compilation/commit/3e1dde48c768f49893c5a673bf825fba2048fee3)

The audit found one overstatement in the earlier
[paired router](research/depth/PAIRED_PERMUTATION_ROUTING.md#4-fair-baseline-and-applications).
A malformed active interval can move padding. Copying the entire
physical permutation preserves the old action on these rows. The
resource and error bounds above are unchanged.

Two checks of the proof use [signed permutations](research/depth/SIGNED_CLOCK_ALIGNMENT.md#6-computational-basis-check)
to verify the comparison and a [slower arithmetic schedule](research/depth/SIGNED_CLOCK_ALIGNMENT.md#7-independent-arithmetic-bound-for-the-clocks)
to recover both depth bounds. The [recursion](research/depth/SHIFTED_KEY_ROUTING.md#3-native-cost-of-routing-and-return)
uses at most 80 sequential child indicator visits per promoted relative
XOR. Count the physical slots before recursing. The guard in Section 4
ensures strict descent.

The [finite replays](scripts/certificates/indicator_transfer/README.md)
verify individual steps at small sizes. The universal claims rest on
the analytical proofs. External technical review remains
advisable before relying on the result for publication.

<a id="the-two-useful-source-interfaces"></a>
<a id="other-retained-results-and-alternatives"></a>
<a id="3-independent-lower-bound-through-a-growing-number-of-layers"></a>

## Stopped routes, reopening conditions and superseded instructions

The earlier [shared-clock readout M](research/depth/COHERENT_COUNTER_SOURCE.md#signed-clock-translates)
is no longer needed. Its direct simultaneous implementation was not
used. Independent short lists of its original shifted predicates
still fail. Alignment instead modifies the power of every clock using
data from neighboring clocks and compares to the original counter.
The list obstruction does not cover those operations.

The [route register](research/ROUTE_DECISIONS.md) and [history](research/ROUTE_HISTORY.md)
retain the earlier approaches. Statements that a sublogarithmic source
is missing refer to their local construction or to the earlier state
of the project. The proof above supersedes those general status claims.
The [signed packing](research/depth/FULL_SIGN_CHOI_PACKING.md) remains
relevant to optimality. No further research target is assumed here.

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
| General theorem or global gap | [Resource frontier](docs/OPEN_PROBLEM.md). Theorems 1–3 and supporting A–D statements belong in [publication scope](manuscript/PUBLICATION_SCOPE.md); [proof map](docs/README.md) owns dependencies. |
| Evidence or attribution | Relevant tests and [verification catalogue](docs/reference/VERIFICATION_CATALOGUE.md); [source catalogue](docs/reference/SOURCE_CATALOGUE.md) owns attribution and stable IDs. |
| Validation procedure or upstream baseline | [Research validation](scripts/README.md#research-validation) or [SYNC](SYNC.md), respectively. |

<a id="refurnishing-policy"></a>

Update only affected homes. Keep summaries as links plus decision-relevant
scope. Preserve unique attempts, stable identifiers, inbound anchors, tests
and receipt hashes; change mechanisms when complete synthesis restores the old cost.

## Restore and verify

Check worktree status and remote, fetch main, and compare it to the proof chain above.
Preserve unrelated work. Follow the proof links for the chosen operation.

[Research validation](scripts/README.md#research-validation) owns focused
iteration checks and the complete ten-command final gate. Complete focused
[visual checks](assets/README.md#rendering-checks) before the memory-heavy
numerical suite; full presentation CI covers the corpus. For proof moves,
compare mathematics and audit old and new links. Record exact-tree receipts
in the review record and merge after required checks pass.
