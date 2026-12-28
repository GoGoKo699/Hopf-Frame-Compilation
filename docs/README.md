# Documentation map

[Landing page](../README.md) · [Read the argument](../REVIEW.md) · [Publication scope](../manuscript/PUBLICATION_SCOPE.md)

## Proof chapters

The [paper order](../manuscript/README.md#paper-order) starts with the frame.
To verify the construction, follow the dependencies below. The
[workspace](../WORKSPACE.md#proof-and-audit-order) lists the checks for each step.

| Step | Proof and dependency |
|---|---|
| 1. Read relative clocks | [Extraction](../research/depth/RELATIVE_CLOCK_EXTRACTION.md) and [windows](../research/depth/RELATIVE_CLOCK_WINDOWS.md) recover a relative label. [Ternary routing](../research/depth/TERNARY_KEY_ROUTING.md) removes initialized work. [Signed clocks](../research/depth/SIGNED_CLOCK_ALIGNMENT.md) test equality with unknown initial labels. |
| 2. Reduce depth | [Shifted keys](../research/depth/SHIFTED_KEY_ROUTING.md#4-the-decreasing-recursion) reduce the address at each recursive call. [Normalization](../research/depth/SHIFTED_KEY_ROUTING.md#5-final-normalization) and [shared-layer fusion](../research/depth/POLYNOMIAL_OVERHEAD_INDICATOR_FUSION.md#fixed-singly-exponential-source-costs-suffice) give a complete indicator. |
| 3. Read a word | The [bilinear allocation](../research/depth/PARALLEL_BILINEAR_WORD_QUERY.md#4-an-allocation-at-every-sufficient-dirty-width) supplies [exact word queries](../research/depth/SIGNED_CLOCK_ALIGNMENT.md#5-normalization-and-fixed-accuracy-frames). One output bit gives [Theorem 3](../manuscript/PUBLICATION_SCOPE.md#theorem-3). |
| 4a. Joint approximation | [Guarded counts](../research/depth/GUARDED_COUNT.md), [four passes and local transfer](../research/depth/LOG_STAR_FRAMES.md) give the fastest fixed-precision bound. The exact indicator in step 2 supplies a fallback. |
| 4b. Exact work return | [Total layouts and a logical clock](../research/depth/EXACT_WORK_TRANSFER.md) require exact word queries on every input. |
| Earlier frame transfer | [R98](../research/depth/QUERY_DEPTH_FRAME_TRANSFER.md#1-a-precise-query-hypothesis-and-conditional-theorem) uses several output lengths and widths. It charges [paired permutations](../research/depth/PAIRED_PERMUTATION_ROUTING.md), the terminal circuit and literal phases. [Clifford resynthesis](../research/depth/CLIFFORD_COUNT_AT_SQUARE_ROOT_WIDTH.md#claim) applies to all versions of [Theorem 2](../manuscript/PUBLICATION_SCOPE.md#theorem-2) without adding T layers. |
| 5. Select the first column | Choose [magnitudes and leaf phases](HOPF_INTERFACE.md#6-phase-dressed-complex-magnitude-frame) and restrict to the [state column](HOPF_INTERFACE.md#state-column) for [Theorem 1](../manuscript/PUBLICATION_SCOPE.md#theorem-1). |
| 6. Check optimality | The [frame](FAULT_TOLERANT_COMPILER.md#10-matching-lower-bounds-and-their-lineage) and [state](../manuscript/PUBLICATION_SCOPE.md#proof-of-the-main-results) count lower bounds have different proofs. The [seven-layer lower bound](OPEN_PROBLEM.md#constant-depth-frontier) concerns complete frames. |

### Shared target and error contract

The [common error contract](../manuscript/PUBLICATION_SCOPE.md#the-common-error-contract)
covers all columns, literal phases, leakage and entangled borrowed inputs.
The [earlier fixed-precision corollary](JOINT_RETURN_FRAMES.md) removes the clean helper
with joint return error. [Exact borrowed return](ZERO_CLEAN_FRAMES.md) has a
separate phase threshold and depth guarantee. The [state construction with
exact initialized return](../research/depth/CLIFFORD_COUNT_AT_SQUARE_ROOT_WIDTH.md#arbitrary-pure-state-preparation-at-fixed-accuracy)
uses initialized ancillas and gives no new depth bound.

| Proof home | Role |
| --- | --- |
| [Hopf interface](HOPF_INTERFACE.md) | Coordinates, marker columns, singular charts, addressed layers, tangent metric and operator stability |
| [Frame-safe compilation](FRAME_SAFE_COMPILATION.md) | Complete-input error, actual adjoints, fixed-decoder necessity and singular exceptions |
| [Compiler boundaries](COMPILER_BOUNDARIES.md) | State preparation, weaker checkpoints and prescribed complete frames are different targets |

## Supporting results A–D and applications

### A. Exact compilation at every clean-workspace budget

The [exact compiler](COMPILER_THEOREM.md) uses arbitrary one-qubit gates
and CNOTs. Its bounds concern total depth and size, including CNOT count.

| Step | Canonical argument |
| --- | --- |
| No added work | [Borrowed-suffix echo](COMPILER_THEOREM.md#4-strict-zero-workspace), retaining all borrowed-bit sectors |
| Small positive work | [Direct flagged schedule](COMPILER_THEOREM.md#5-small-positive-workspace) |
| Larger work | [Tree cut](COMPILER_THEOREM.md#6-exact-tree-cut), [binary–one-hot decoder](COMPILER_THEOREM.md#7-conditioned-prefix-construction) and [routed parallel tails](COMPILER_THEOREM.md#8-routed-parallel-tail) |
| Optimality and phases | [Matching lower bounds](COMPILER_THEOREM.md#9-matching-lower-bounds) and [literal phase dressing](COMPILER_THEOREM.md#10-phase-dressed-complex-magnitude-frame) |

### B. Matching T-count with sufficient clean workspace

The [fault-tolerant compiler](FAULT_TOLERANT_COMPILER.md) uses Clifford+T.
Track the source, correction and recovery on the same circuit.

| Step | Canonical argument |
| --- | --- |
| Coarse/fine separation | [Grouped dictionaries](FAULT_TOLERANT_COMPILER.md#6-grouped-dictionaries-and-an-exactly-clean-coarse-frame) |
| Shared fine precision | [Reusable source and correction kernel](FAULT_TOLERANT_COMPILER.md#7-a-reusable-source-and-the-local-correction-kernel) |
| Recovery and return | [Full-output normalization](FAULT_TOLERANT_COMPILER.md#8-shared-private-work-history-and-the-final-normalization) |
| Lower bounds | [Family reduction, coherent counting and literal-phase witness](FAULT_TOLERANT_COMPILER.md#10-matching-lower-bounds-and-their-lineage) |

The lower bounds also support C and D. The sufficient clean allocation
gives no clean-space lower bound.

### C. One-clean compilation and its corollaries

The [one-clean proof](../research/endpoint/GROWING_SOURCE_COMPILER.md#11-precision-uniform-one-clean-count)
combines the low-precision baseline with the high-precision source.
The [banked extension](../research/endpoint/GROWING_SOURCE_COMPILER.md#12-optimal-banked-count-frontier)
uses a different [matching range](../manuscript/PUBLICATION_SCOPE.md#result-c-the-one-clean-count-theorem).
Neither result bounds T-depth.

| Dependency | Required role |
| --- | --- |
| [One-clean source and layerwise baseline](ONE_CLEAN_COMPILER.md#6-complete-real-frames-and-the-grouped-extension) | Exact conditioning, full-output amplification, low-precision banks and bounded-dimension fallback |
| [Growing sources](../research/endpoint/GROWING_SOURCE_COMPILER.md) | Precision/mode separation, sealed modes, actual dirty replay and compensated overlap |
| [Conjugate-signal recovery](../research/endpoint/CONJUGATE_SIGNAL_RECOVERY.md#2-lift-the-whole-high-level-word) | Borrow the phase signal while retaining the genuine initialized anchor and paying native interlayers |
| [Banked block/source interfaces](../research/endpoint/DISJOINT_BLOCK_COMPILER.md#banked-high-precision-interfaces) | Sum native costs at the stated reservations |
| [Conditional-suffix compiler](CONDITIONAL_SUFFIX_COMPILER.md#1-an-active-suffix-supplies-workspace-conditionally) | Exact inactive-work guards; its grouped count construction remains separately scoped |
| [Literal diagonals and U(2) multiplexors](ONE_CLEAN_COMPILER.md#7-literal-diagonals-and-complete-one-target-multiplexors) | Literal phase composition and separate dirty reservations |
| [Operator-source compiler](OPERATOR_SOURCE_COMPILER.md) | Full-input two-clean source, packed diagonal and amplification/error certificate |
| [Borrowed-workspace compiler](BORROWED_WORKSPACE_COMPILER.md) | Mixed clean/dirty allocations and their restricted matching splice |

<a id="d-simultaneous-real-frame-t-count-and-t-depth"></a>

### D. Simultaneous frame T-count and T-depth

[Result D](../manuscript/PUBLICATION_SCOPE.md#result-d-all-precision-count-and-depth)
combines the R78 decoder and R72 terminal on one clean flag. Check counts
and depth on the same circuit, including earlier leakage and literal phases.

| Dependency | Role |
| --- | --- |
| [Uniform subtree depth, R79](../research/depth/UNIFORM_SUBTREE_DEPTH.md) | Absolute all-precision source/predicate costs, protected suffix allocation and all-width composition |
| [Subtree-projector decoder, R78](../research/depth/SUBTREE_PROJECTOR_DECODER.md) | Native transported reflections and coherent spectral-label erasure |
| [One-clean depth, R72](../research/depth/ONE_CLEAN_DEPTH.md) | Protected terminal flag, width/precision fallback and one-clean literal phase composition |
| [High-precision branch, R69](../research/depth/HIGH_PRECISION_DEPTH.md) | Stronger additive-precision bound in its stated regime |
| [Uniform baseline](UNIFORM_PRECISION_DEPTH.md) | Rectangular allocation, cutoff, weighted sums and literal-width fallback |
| [Retained real R70](../research/depth/ALL_PRECISION_DEPTH.md) and [complex R71](../research/depth/COMPLEX_FRAME_DEPTH.md) | Separate two-clean proofs and their original allocations |

For later depth bounds, see the [precision comparison](OPEN_PROBLEM.md#large-width-t-depth)
and [research catalogue](../research/README.md#large-workspace-t-depth).
The following primitives support several schedules with different workspace budgets.

| Interface | Proof home |
| --- | --- |
| Dirty table selection | [Blocked bilinear lookup](BLOCKED_BILINEAR_LOOKUP.md), [parallel word-query refinement R91](../research/depth/PARALLEL_BILINEAR_WORD_QUERY.md), [selected routing](../research/depth/SELECTED_DIRTY_ROUTING.md) |
| Early precision and program lifetime | [Unary phase-source groups](UNARY_PHASE_GRADIENT.md), [grouped prefetch](GROUPED_PROGRAM_PREFETCH.md), [conditional geometric predecessor](CONDITIONAL_GEOMETRIC_SOURCE.md) |
| Tail and literal-width fallback | [Chunked indicators](CHUNKED_DIRTY_INDICATOR.md), [dirty-sum compression](DIRTY_SUM_COMPRESSION.md), [amortized lookup](AMORTIZED_DIRTY_LOOKUP.md), [parallel lookup](PARALLEL_DIRTY_LOOKUP.md) |
| Native scheduling and errors | [T-depth schedule](T_DEPTH_COMPILER.md), [Hopf angular error accumulation](HOPF_ERROR_ACCUMULATION.md) |
| Earlier linear-precision chain | [Complete early operator](../research/depth/SUBLINEAR_T_DEPTH.md), [descendant loader](../research/depth/COHERENT_DESCENDANT_LOADER.md), [shared gradient](../research/depth/SHARED_GRADIENT_RECOVERY.md), [dirty queries](../research/depth/SHALLOW_DIRTY_QUERIES.md), [binary terminal](../research/depth/SHARED_BINARY_TERMINAL.md), [whole-word prefetch](../research/depth/GROUPED_TERMINAL_DEPTH.md#2-prefetch-the-exact-coarse-native-word), [nonuniform indicators](../research/depth/NONUNIFORM_DIRTY_INDICATOR.md) |

### Fixed-decoder QBP consequence

[Exact QBP substitution](QBP_CONSEQUENCE.md) and [approximate QBP](QBP_APPROXIMATION.md)
retain the original inverse-frame decoder. They charge executions,
observable access, initialized protocol work and classical output separately.
They establish neither optimality among all gradient algorithms nor
end-to-end application advantage.

<a id="separate-supplements-and-optional-research"></a>
<a id="separate-endpoint-theorem"></a>
<a id="selected-endpoint-count-theorem-and-complex-magnitude-corollary"></a>
<a id="selected-precision-uniform-two-clean-count-theorem"></a>
<a id="selected-growing-source-count-theorems"></a>

### Retained two-clean count corollaries

[Growing-source Section 10](../research/endpoint/GROWING_SOURCE_COMPILER.md#10-precision-uniform-two-clean-count)
retains precision/mode separation. [Section 9's complex endpoint](../research/endpoint/GROWING_SOURCE_COMPILER.md#9-complex-magnitude-endpoint)
saves one dirty qubit over the one-clean complex theorem at the
[stated allocation](../manuscript/PUBLICATION_SCOPE.md#distinct-endpoint-and-remaining-depth-question).

### Completed changed-decoder supplement

The [state-based QBP supplement](../supplements/state_based_qbp/README.md)
has its own initialized state-preparation interface, real/complex theorem,
task costs and native checks. It does not replace the complete-frame
contract. Theorems 1–3 and supporting Results A–D are independent of it.

## Evidence and sources

| Read | Purpose |
| --- | --- |
| [Core-claim audit](CORE_CLAIM_AUDIT.md) | Internal claim-to-proof review and its evidence limits |
| [Verification](VERIFICATION.md) and [fault-tolerant receipts](../verification/fault_tolerant/README.md) | Proof-to-code coverage, exact certificates, native finite checks and reproduction |
| [Source map](SOURCE_MAP.md), [related work](RELATED_WORK.md) and [provenance](../provenance/README.md) | Imported premises, local contributions and source versions |
| [Implementation](../compiler_robust_hopf/README.md), [tests](../tests/README.md), [scripts](../scripts/README.md) and [diagrams](../assets/README.md) | Executable and rendering maps |
