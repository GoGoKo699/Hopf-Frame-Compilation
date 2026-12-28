# Continuing workspace

<a id="mandate"></a>

Work only in **GoGoKo699/Hopf-Frame-Compilation**. Modification and merge
are authorized. For the paper, see the [nine-section plan](manuscript/README.md)
and [proof walkthrough](REVIEW.md).

<a id="current-checkpoint-native-source-scope-and-complete-readout"></a>

## Current checkpoint

At fixed accuracy the [four-pass construction](research/depth/LOG_STAR_FRAMES.md)
gives $`2^{O(1+\log^* n)}`$ T-depth with joint return error. With
[exact borrowed return](research/depth/EXACT_WORK_TRANSFER.md) the
square-root-width upper bound is $`2^{O(\sqrt{\log\log(n+4)})}`$.
Combining the two guarantees is open. Constant depth remains open
separately for complete frames and for states.

<a id="current-depth-frontier"></a>

## Destination and strongest established statements

Use the [resource frontier](docs/OPEN_PROBLEM.md#current-status) for
current bounds and the [theorem statements](manuscript/PUBLICATION_SCOPE.md)
for precise hypotheses. Three distinctions matter when resuming work.

- Theorem 2 prescribes every column. Theorem 1 restricts it to the
  state input. Only the complete frame has the seven-layer lower bound.
- Theorem 3 returns work exactly. The fast frame and its state corollary
  include return in the joint error. The [companion state paper](https://github.com/GoGoKo699/Borrowed-Qubit-State-Preparation)
  permits a free completion and returns borrowed work exactly.
- The [fixed-accuracy transfer](research/depth/QUERY_DEPTH_FRAME_TRANSFER.md)
  uses word queries at several lengths and widths. At growing precision
  see [R96](research/depth/ALL_PRECISION_LINEAR_DEPTH.md). The label
  [Result D](manuscript/PUBLICATION_SCOPE.md#supporting-results) refers to R79.

<a id="main-unfinished-route-and-exact-missing-operation"></a>
<a id="research-plan-prove-a-complete-decision-mechanism-before-extending-a-word"></a>
<a id="1-main-construction-select-a-mechanism-at-its-recovered-cost"></a>
<a id="next-task--find-a-jointly-accessible-family-of-translates"></a>

## Proof and audit order

For the fastest joint bound check the [guarded count](research/depth/GUARDED_COUNT.md#outside-visits)
first. The 256 visits are to its outside XOR. Separately check the
[four-pass error](research/depth/LOG_STAR_FRAMES.md#four-pass), 384 shorter
indicator visits per reduction, local helper removal and the terminal ledger.
For exact return check [every physical selector](research/depth/EXACT_WORK_TRANSFER.md)
and the fully logical clock, including flag-one inputs.

Both proofs use parts of the earlier exact query route.

1. [Relative extraction](research/depth/RELATIVE_CLOCK_EXTRACTION.md) uses a short probe list. Check that the success event tests the ratio and that the symmetrized success probability is dyadic. One coherent amplification step is then exact.
2. [Relative windows](research/depth/RELATIVE_CLOCK_WINDOWS.md) correct the **entire** residual numerator phase. Check that the extracted digits occupy retired wires and the small initialized bank is reused.
3. [Ternary key routing](research/depth/TERNARY_KEY_ROUTING.md) removes that bank once. Check zero-key selection, cancellation on its orthogonal complement and the two complementary root sectors.
4. [Alignment](research/depth/SIGNED_CLOCK_ALIGNMENT.md) uses three edge matchings, four visits to the joint ratio shift and exact displaced indicators. Check the arithmetic sign, all actual adjoints and disjoint T targets across rows.
5. [Normalization and frame transfer](research/depth/SIGNED_CLOCK_ALIGNMENT.md#5-normalization-and-fixed-accuracy-frames) use three balanced blocks, the R91 allocation, R98 and exact Clifford resynthesis. The source is exact, so the frame approximation budget is unchanged.
6. [Recursive improvement](research/depth/SHIFTED_KEY_ROUTING.md) replaces the ternary step with reversible binary shifts. Check the collision count, the strictly smaller input arities, the constant number of recursive table layers and the final volume induction.
7. [Removing the helper](docs/JOINT_RETURN_FRAMES.md) requires cancellation on every suffix and literal phases on every borrowed word. Check the [state restriction and count lower bounds](manuscript/PUBLICATION_SCOPE.md#proof-of-the-main-results) separately from exact initialized reset.

For the independent [exact-return compiler](docs/ZERO_CLEAN_FRAMES.md),
check the determinant restriction, recursive leaf phase and variable table
widths against the [finite tests](tests/test_zero_clean_frames.py).
The [source map](docs/SOURCE_MAP.md) tracks the shared clocks and later
rotation and lookup arguments.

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

[Finite replays](scripts/certificates/indicator_transfer/README.md) check these steps at small sizes.

<a id="the-two-useful-source-interfaces"></a>
<a id="other-retained-results-and-alternatives"></a>
<a id="3-independent-lower-bound-through-a-growing-number-of-layers"></a>

## Stopped routes, reopening conditions and superseded instructions

Independent short lists of the [original shifted predicates](research/depth/COHERENT_COUNTER_SOURCE.md#signed-clock-translates)
still fail. Alignment changes each clock power using neighboring labels,
outside that obstruction. For earlier routes see the [decisions](research/ROUTE_DECISIONS.md)
and [history](research/ROUTE_HISTORY.md). Claims there that a general
sublogarithmic source is missing are superseded. [Signed packing](research/depth/FULL_SIGN_CHOI_PACKING.md)
remains relevant to optimality.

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

Use `python validate.py --quick --quiet` for routine sanity checks and
`--target` for the affected modules. [Research validation](scripts/README.md#research-validation)
owns the complete ten-command local gate.

The [validation workflow](.github/workflows/validation.yml) runs full
discovery on main and on manual dispatch. On a pull request, only
edits to existing regular Markdown files or the root `llms.txt` qualify
for quick discovery. The tested merge must have the expected base as
its first parent. Any uncertainty, addition, deletion, rename or mode
change triggers full discovery. Both Python versions, the separate
certificate, examples, receipts, ledgers and provenance checks remain
active. The [presentation workflow](.github/workflows/presentation.yml)
checks the full corpus.

Complete focused
[visual checks](assets/README.md#rendering-checks) before the memory-heavy
numerical suite; full presentation CI covers the corpus. For proof moves,
compare mathematics and audit old and new links. Record exact-tree receipts
in the review record and merge after required checks pass.
