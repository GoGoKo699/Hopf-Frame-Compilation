# Sublogarithmic T-Depth for Complete Hopf Frames

<a id="sublogarithmic-t-depth-for-quantum-state-preparation-and-hopf-frames"></a>

<a id="manuscript-guide"></a>

[Theorem statements](PUBLICATION_SCOPE.md) · [Nine-section walkthrough](../REVIEW.md) · [Proof sources](../docs/README.md#proof-chapters) · [Evidence](../docs/VERIFICATION.md)

<a id="the-argument-to-assemble"></a>

## Abstract

A Hopf frame specifies all columns of a unitary, including the directions
used for gradient readout. We compile every prescribed real or phase-dressed
complex magnitude frame to operator error $`1/64`$ in
$`2^{O(1+\log^* n)}`$ native T layers. With $`N=2^n`$ the
same measurement-free circuit uses $`O(\sqrt N)`$ T gates and $`O(N/n)`$
elementary gates, both worst-case optimal. It uses no initialized helpers
and $`O(\sqrt N)`$ borrowed qubits. The error includes all workspace.
Four passes convert a guarded count to a coherent approximate lookup.
Arbitrary state preparation follows by selecting the first column.

With no initialized helpers and exact borrowed return, the determinant
sets a sharp precision threshold for compiling every phase-dressed frame.
Throughout that range a separate layerwise construction attains both
optimal counts for real and phase-dressed frames. At fixed accuracy
and square-root width, [exact work return](../research/depth/EXACT_WORK_TRANSFER.md)
also permits $`2^{O(\sqrt{\log\log(n+4)})}`$ T-depth.

## Paper order

The [three theorem numbers](PUBLICATION_SCOPE.md#model-and-main-results)
are stable. Begin with the frame, then derive the state corollary.
The two return guarantees use different word queries.

### 1. [Introduction](../REVIEW.md#1-introduction)

The first column can be trivial while a marker column encodes an arbitrary state.

### 2. [Computational model and main results](../REVIEW.md#2-computational-model-and-main-results)

[Three guarantees](PUBLICATION_SCOPE.md#model-and-main-results) specify the required output, accuracy and workspace return.

### 3. [From state preparation to Hopf frames](../REVIEW.md#3-from-state-preparation-to-hopf-frames)

Restrict the frame to its first column to prepare a state. The [gradient decoder](../docs/FRAME_SAFE_COMPILATION.md) also uses the other columns.

### 4. [Overview of the construction](../REVIEW.md#4-overview-of-the-construction)

The [word-query interface](../research/depth/QUERY_DEPTH_FRAME_TRANSFER.md#1-a-precise-query-hypothesis-and-conditional-theorem) separates reading the tables from compiling the frame.

### 5. [Exact coherent lookup with borrowed workspace](../REVIEW.md#5-exact-coherent-lookup-with-borrowed-workspace)

[Signed clocks](../research/depth/SIGNED_CLOCK_ALIGNMENT.md) count mismatches in common units despite unknown initial labels.

### 6. [Recursive depth reduction](../REVIEW.md#6-recursive-depth-reduction)

[Smaller indicators](../research/depth/SHIFTED_KEY_ROUTING.md) reduce depth. The [word allocation](../research/depth/PARALLEL_BILINEAR_WORD_QUERY.md) gives Theorem 3. The [guarded count](../research/depth/GUARDED_COUNT.md) leads to the faster [four-pass approximation](../research/depth/LOG_STAR_FRAMES.md#four-pass).

### 7. [From coherent lookup to complete frames](../REVIEW.md#7-from-coherent-lookup-to-complete-frames)

The [frame transfer](../research/depth/QUERY_DEPTH_FRAME_TRANSFER.md) accounts for selectors, the terminal table and reuse of the clean flag. Local [helper removal](../research/depth/LOG_STAR_FRAMES.md) and parallel reference preparation control the joint depth.

### 8. [Simultaneously optimal gate counts](../REVIEW.md#8-simultaneously-optimal-gate-counts)

[Clifford resynthesis](../research/depth/CLIFFORD_COUNT_AT_SQUARE_ROOT_WIDTH.md#claim) completes Theorem 2 without adding T layers. Theorem 1 follows.

### 9. [Discussion](../REVIEW.md#9-discussion)

The [seven-layer lower bound](../research/depth/REAL_PAIRED_LIFT_REJECTION.md) concerns complete frames. Constant T-depth remains open for both tasks.

<a id="boundaries-and-stopping-point"></a>

## Appendices and separate material

| Placement | Content |
|---|---|
| Separate theorem | [Complete frames with exact borrowed return](../docs/ZERO_CLEAN_FRAMES.md) and the sharp precision threshold |
| Technical appendices | Detailed clock arithmetic, routing identities, induction constants, precision budgets and [finite verification](../docs/VERIFICATION.md) |
| Supporting Results A–D | [Exact synthesis](../docs/COMPILER_THEOREM.md) for every clean budget $`m\ge0`$ using the Yuan–Zhang toolkit, and [variable-precision count and depth tradeoffs](PUBLICATION_SCOPE.md#supporting-results) at their own workspace thresholds |
| Additional applications | [Multiplexors and literal diagonals](PUBLICATION_SCOPE.md#a-compiler-capability-beyond-hopf-frames), [fixed-decoder QBP](../docs/QBP_CONSEQUENCE.md) and [approximation bounds](../docs/QBP_APPROXIMATION.md) |
| Repository only | [Earlier approaches and their limitations](../research/ROUTE_DECISIONS.md), [research catalogue](../research/README.md) and the separate [changed-decoder supplement](../supplements/state_based_qbp/README.md) |

The [source map](../docs/SOURCE_MAP.md) records the imported results and
local contributions. The [publication scope](PUBLICATION_SCOPE.md) fixes
the hypotheses for each theorem. This guide and the walkthrough organize
the material for a paper. The full manuscript and external technical
review remain separate work.
