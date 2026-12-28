<a id="research-results-for-complete-frame-compilation"></a>

# Research catalogue for state preparation and Hopf frames

[Theorems and supporting results](../manuscript/PUBLICATION_SCOPE.md) · [Resource frontier](../docs/OPEN_PROBLEM.md) · [Proof map](../docs/README.md#proof-chapters) · [Working checkpoint](../WORKSPACE.md)

## Main proof in dependency order

The [paper](../manuscript/README.md) centers on complete frames. The
[zero-clean theorem](../docs/ZERO_CLEAN_FRAMES.md) uses a separate
level-by-level schedule for the optimal counts at every feasible budget.
At fixed precision the following transfers distinguish joint error from exact return.

| Result | Proofs to read together |
|---|---|
| Theorem 3 · Exact Boolean lookup | [Clock alignment](depth/SIGNED_CLOCK_ALIGNMENT.md) and [recursive key routing](depth/SHIFTED_KEY_ROUTING.md) supply exact indicators without initialized work. In the [word query](depth/SIGNED_CLOCK_ALIGNMENT.md#5-normalization-and-fixed-accuracy-frames), take one output bit and square-root borrowed width. |
| Theorem 2 · Joint approximation | [Guarded counting](depth/GUARDED_COUNT.md) and [four-pass conversion](depth/LOG_STAR_FRAMES.md#four-pass) give approximate word lookup, parallel reference preparation and local helper removal. |
| Exact borrowed return | [Logical clock and total layouts](depth/EXACT_WORK_TRANSFER.md) preserve arbitrary borrowed inputs exactly at fixed precision. |
| Earlier one-helper bound | [Query transfer](depth/QUERY_DEPTH_FRAME_TRANSFER.md) uses the full range of output lengths and width allocations. [Clifford resynthesis](depth/CLIFFORD_COUNT_AT_SQUARE_ROOT_WIDTH.md#claim) retains the depth bound and gives optimal gate counts at fixed accuracy. |
| Theorem 1 · Arbitrary pure states | Choose the [phase-dressed frame](../docs/HOPF_INTERFACE.md#6-phase-dressed-complex-magnitude-frame) with the desired first column. This restriction retains the joint approximation guarantee. The [construction with exact work return](depth/CLIFFORD_COUNT_AT_SQUARE_ROOT_WIDTH.md#arbitrary-pure-state-preparation-at-fixed-accuracy) uses initialized ancillas and gives no new depth bound. |

## Supporting results and research history

The [count-proof chain](../docs/README.md#c-one-clean-compilation-and-its-corollaries)
covers the one-clean precision tradeoff. The [changed-decoder supplement](../supplements/state_based_qbp/README.md)
has a separate task-level guarantee. Each proof states its own hypotheses
and costs. The [route decisions](ROUTE_DECISIONS.md) record why earlier
methods stopped and when their limitations apply.

| Need | Catalogue section |
|---|---|
| One-clean count and earlier endpoint methods | [Endpoint results](#endpoint-results) |
| General depth constructions and promised families | [Large-workspace T-depth](#large-workspace-t-depth) |
| Complete indicator interfaces and paid promotion | [Query transfers](#complete-query-transfers-and-clean-source-promotion) |
| Encoded copy, field decoders and their screens | [Copy interfaces](#encoded-copy-and-field-bank-tools) · [Field source chain](#field-query-and-decoder-chain) |
| Source mechanisms and their limitations | [Components](#constructive-components-and-source-candidates) · [Scoped limits](#source-specific-limits-and-failed-compositions) |
| Native lower bounds and the focused scout | [Boolean rigidity](#native-boolean-rigidity-and-clean-code-structure) · [Physical pairs](#original-physical-pairs-and-the-four-band-scout) |
| Restricted query/source grammars | [Read-only transport](#read-only-queries-and-source-transport-classes) |
| Prior designs and outcome records | [Historical records](#session-records-and-designs) |

## Endpoint results

<a id="precision-uniform-two-clean-count"></a>

### Precision-uniform one-clean count

[Growing-source compilation](endpoint/GROWING_SOURCE_COMPILER.md) is the
proof home. Read the [one-clean theorem](endpoint/GROWING_SOURCE_COMPILER.md#11-precision-uniform-one-clean-count)
with its [two-clean predecessor](endpoint/GROWING_SOURCE_COMPILER.md#10-precision-uniform-two-clean-count).
The [supporting results](../manuscript/PUBLICATION_SCOPE.md#result-c-the-one-clean-count-theorem) retain the exact base-width matching qualification.

### Optimal banked count frontier

The [banked extension](endpoint/GROWING_SOURCE_COMPILER.md#12-optimal-banked-count-frontier)
is the proof home for Result C at its doubled-base reservation. Count
optimality does not add a T-depth guarantee.

### Constant-clean high-precision count

The retained [endpoint statement](../docs/OPEN_PROBLEM.md#constant-clean-high-precision-count)
and [complex-magnitude corollary](endpoint/GROWING_SOURCE_COMPILER.md#9-complex-magnitude-endpoint)
keep their sharper two-clean allocation. Their literal phases and full return
are not replaced by an arbitrary-complex-unitary synthesis claim.

<a id="native-primitives-and-promised-families"></a>

#### Retained primitives and promised families

| Proof home | Role and scope |
|---|---|
| [Disjoint native blocks](endpoint/DISJOINT_BLOCK_COMPILER.md) · [disjoint-block compilation of the fixed bottom levels](endpoint/DISJOINT_BLOCK_COMPILER.md#1-disjoint-unitary-blocks) · [disjoint source extensions](endpoint/DISJOINT_BLOCK_COMPILER.md#4-disjoint-reflection-and-state-sources) | Disjoint SU/block/state compilation; high-precision forms retain their threshold and separate clean allocations. |
| [Rank-weighted boundary compiler](endpoint/RANK_WEIGHTED_BOUNDARY_COMPILER.md) | Support-times-rank and common-basis fusion; growing sequential overlap is not free. |
| [Borrowed phase and recovery sectors](endpoint/CONJUGATE_SIGNAL_RECOVERY.md) | Borrowed phase and conjugate recovery; the initialized anchor and logical recovery coordinates remain. |
| [Borrowed selected axes](endpoint/BORROWED_AXIS_COMPILER.md) | Selected source-axis rotations and raw orientation fusion; transported logical prefixes are separate. |
| [Matching and leaf deflation](endpoint/MATCHING_LEAF_DEFLATION.md) | Forest-matching rank and exact deflation; levelwise precision retains its repeated cost. |
| [Precision-gauge compiler](endpoint/PRECISION_GAUGE_COMPILER.md) | Regular charts, exponent envelopes and cheap/ultraweak families; unchanged merge banks still repeat precision. |
| [Heterogeneous precision source](endpoint/HETEROGENEOUS_PRECISION_SOURCE.md) | Certified clipping, mixed local gauges and actual dirty replay; linear bottom trace gives linear count. |
| [Structured forests](endpoint/STRUCTURED_FOREST_COMPILERS.md) | Sub-binary growth and bounded-exit promises on the original computational tree. |
| [Antichain changes](endpoint/ANTICHAIN_COMPILER.md) | Literal native-baseline antichain promise, not arbitrary rounded frames. |
| [Sparse nested changes](endpoint/SPARSE_UPDATE_COMPILER.md) | Ancestor-closure update promise, including a changed path. |

<a id="full-frame-reductions-and-remaining-native-steps"></a>

#### Earlier full-frame reductions and their native limits

Unpaid steps below belong to these earlier approaches, not to gaps in the
proved growing-source theorem.

| Proof home | Role and scope |
|---|---|
| [Fixed-tree Cayley reduction](endpoint/TREE_CAYLEY_REDUCTION.md) | All-angle gauge and regular Cayley chart; direct fine-core synthesis retains its extra logarithmic factor. |
| [Boundary propagation](endpoint/BOUNDARY_PROPAGATION.md) | Complete feedback cancellation to a prefix encoder; repeated native calls remain charged. |
| [Coarse encoder](endpoint/COARSE_PREFIX_ENCODER.md) and [collective refinement](endpoint/COLLECTIVE_PRECISION_REFINEMENT.md) | Paid coarse/fixed-order refinement; no all-order linear-cost refinement ledger. |
| [Coupled tree resolvent](endpoint/COUPLED_TREE_RESOLVENT.md) | All-order graded inverse and scattering identities; direct native cost remains. |
| [Canonical-star resolvent](endpoint/CANONICAL_STAR_RESOLVENT.md) | Complete local oracle; descendant feedback inversion remains unpaid in this route. |
| [Original-tree residual](endpoint/ORIGINAL_TREE_RESIDUAL.md) | Exactly returned coarse word and fine source geometry; native fine preparation remains unpaid. |
| [Ordered block banks and finite histories](endpoint/ORDERED_BLOCK_BANKS.md) | Stored banks do not execute in order; fine chronological source/replay costs remain. |
| [Tree transport](endpoint/ENDPOINT_TREE_TRANSPORT.md) | Complete transport identities and small-mode circuits; representation size does not price the joint word. |
| [Weighted transport block](endpoint/WEIGHTED_TRANSPORT_BLOCK.md) | Complete dilation and dirty-return variants; repeated precision cost survives. |
| [Packed rejection banks](endpoint/PACKED_REJECTION_BANKS.md) | Compressed rejection modes and full comparison; fine prefix transport remains unpaid. |
| [Joint history compression](endpoint/JOINT_HISTORY_COMPRESSION.md) | Complete compressor interfaces; native history compression remains unconstructed. |
| [Residual assembly](endpoint/RESIDUAL_ASSEMBLY.md) | Forward/reverse repairs and capacity bounds; native assembly and refinement tables remain charged. |

#### Source programs and encodings

| Proof home | Role and scope |
|---|---|
| [Source reuse](endpoint/SOURCE_REUSE_LIMITS.md) | Raw fusion and scoped dirty-polar/echo bounds; reachability and invariant-input premises remain. |
| [Source-program resynthesis](endpoint/SOURCE_PROGRAM_RESYNTHESIS.md) | Raw resynthesis and grouped gauges; growing local costs and transported prefixes stay separate. |
| [Joint native words](endpoint/JOINT_NATIVE_WORDS.md) | Literal Pauli words and returned-dirty compression; no short-word selection rule. |
| [Canonical grouped scalar](endpoint/CANONICAL_SCALAR_COMPLETION.md) | Paid canonical scalar within the old group interface; precision is still paid per group. |
| [Paid logical encodings](endpoint/PAID_LOGICAL_ENCODINGS.md) | Complete native encoders and sector controls; common-core and phase-stage restrictions are scoped. |
| [Native realification and ring height](endpoint/NATIVE_REALIFICATION.md) | Paid realification and ring-height diagnostics; height alone does not price native synthesis. |
| [Spin decoding](endpoint/SPIN_DECODING_LIMITS.md) | Spectral limits for the stated doubled lift; unrelated source representations remain eligible. |
| [Schur source limits](endpoint/SCALAR_SCHUR_LIMITS.md) | Fixed-mode, logical-label-preserving source limits with arbitrary dirty work. |

#### Diagonal and reflection architectures

| Proof home | Role and scope |
|---|---|
| [Bounded diagonal factorization](endpoint/BOUNDED_DIAGONAL_FACTORIZATION.md) | Certified factor search, [conditional root stability](endpoint/BOUNDED_DIAGONAL_FACTORIZATION.md#positive-conditional-root-stability) and a [constant scalar-query transfer](depth/BOUNDED_DENSITY_DEPTH.md#bounded-density-scalar-transfer) at bounded relative density. |
| [Structural compilation limits](endpoint/STRUCTURAL_COMPILATION_LIMITS.md) | Differentiable Clifford-centered architectures; approximate bounds need a physical Lipschitz assumption. |
| [Center-phase reflections](endpoint/CENTERED_PHASE_REFLECTIONS.md) | One table/inverse pair with fixed centers; multiple-center words remain outside. |
| [Programmed reflections](endpoint/PROGRAMMED_REFLECTIONS.md) | Phase-orbit tests and fixed offsets; factor selection and native synthesis are separate. |

Additional endpoint derivations and their assumptions remain in
[route history](ROUTE_HISTORY.md).

## Large-workspace T-depth

R96 covers all precisions. R99–R102 and R104 improve its precision term in
overlapping ranges. R79 supplies supporting Result D. The [frontier statement](../docs/OPEN_PROBLEM.md#large-width-t-depth)
owns the formulas, literal allocations and remaining optimal-depth question.
The table identifies dependencies rather than repeating their proofs.

| Proof home | Role and scope |
|---|---|
| [Recursive depth improvement](depth/SHIFTED_KEY_ROUTING.md) | Reversible key shifts and smaller exact indicator calls give $`2^{O(\sqrt{\log\log(n+4)})}`$ native T-depth. |
| [Signed-clock alignment](depth/SIGNED_CLOCK_ALIGNMENT.md) | Sublogarithmic T-depth for complete frames at fixed accuracy via exact zero-clean word lookup, R98 and Clifford resynthesis. |
| [Relative extraction](depth/RELATIVE_CLOCK_EXTRACTION.md) | Symmetrization and one exact amplification step recover a relative Fourier label on a small clean workspace. |
| [Relative windows](depth/RELATIVE_CLOCK_WINDOWS.md) | Reuse scratch across windows of digits and remove it once to read out a pair of arbitrary clocks. |
| [Ternary key routing](depth/TERNARY_KEY_ROUTING.md) | Remove K clean inputs from an exact returned XOR at additive $`O(K\log(K+2)+1)`$ T-depth and singly exponential volume factor. |
| [Precision-uniform subtree depth](depth/UNIFORM_SUBTREE_DEPTH.md) | Supporting Result D combines the R78 decoder and R72 interfaces with uniform costs at every precision. |
| [Dirty catalogue terminal](depth/DIRTY_CATALOGUE_TERMINAL.md) | R90 fixed-accuracy catalogue construction; no uniform-in-precision or depth-optimality claim. |
| [Parallel bilinear word query](depth/PARALLEL_BILINEAR_WORD_QUERY.md) | R91 exact parallel word-query component; removes additive output-length depth. |
| [Uniform catalogue precision](depth/UNIFORM_CATALOGUE_PRECISION.md) | R92 absolute catalogue envelope; retains the other precision regimes. |
| [Grouped catalogue precision](depth/GROUPED_CATALOGUE_PRECISION.md) | R93 growing-precision grouped correction with shared matrix-unit sources. |
| [Portable workspace catalogue](depth/PORTABLE_WORKSPACE_CATALOGUE.md) | R94 complete local-workspace transfer through dirty selection. |
| [All-precision linear depth](depth/ALL_PRECISION_LINEAR_DEPTH.md) | R96 general upper theorem for all precisions, with original simultaneous budgets. |
| [Programmed rotation depth](depth/PROGRAMMED_ROTATION_DEPTH.md) | R99 keeps those budgets and replaces additive L by $`\log^2(L+2)`$ through $`L\le cn`$. |
| [Geometric source chunks](depth/GEOMETRIC_CHUNK_DEPTH.md) | R100 extends the sublinear precision term to subexponential L with fixed-source acceleration and unchanged whole-word mask volume. |
| [Grouped programmed precision](depth/GROUPED_PROGRAMMED_PRECISION.md) | R101 jointly programs geometrically sized groups, paying fine leakage only on candidate slots. |
| [Compact programme precision](depth/COMPACT_PROGRAM_PRECISION.md) | R102 computes residual coefficients by returned threshold arithmetic, with linear local coarse depth and constantly many groups through quadratic precision. Promoting each full fixed source once extends the bound through small exponential precision. |
| [Precision count–depth tradeoff](depth/PRECISION_COUNT_DEPTH_TRADEOFF.md) | R103 lower-bounds the product of native T-depth and T-count with arbitrary dirty width and approximate return. It matches R96 in the precision-dominated regime. |
| [Exact key covers](depth/EXACT_KEY_COVER_PRECISION.md) | R104 gives sublinear additive precision depth for $`2^{cn}\le L=o(N)`$ with the original width, count and error. Its slots carry only short chunks of the source. |
| [Clean-space precision depth](depth/CLEAN_SPACE_PRECISION_DEPTH.md) | R105 uses $`O(t)`$ additional returned clean wires with $`t\le L`$ at the same width and counts. Structured coarse prefix programming leaves $`O((L/t+P(n))\log(t+2))`$ additive depth for $`L\ge2^{cn}`$ and a fixed polynomial P. |
| [Global borrowed-precision stage](depth/GLOBAL_BORROWED_PRECISION_STAGE.md) | R96 component: separated precision scratch, global-prefix addresses and complete recovery. |
| [Fast capped geometric reference](depth/FAST_CAPPED_GEOMETRIC_REFERENCE.md) | R96 component: shorter exact cap and full-space actual-inverse comparison. |
| [Polynomial-precision bridge](depth/POLYNOMIAL_PRECISION_DEPTH.md) | Intermediate theorem through its stated polynomial-precision range. |
| [Direct-prefix high-precision terminal](depth/DIRECT_PREFIX_HIGH_PRECISION_TERMINAL.md) | R96 terminal: native coarse instructions and global-prefix fine-mask queries. |
| [Joint precision rotation](depth/JOINT_PRECISION_ROTATION.md) | Isolated one-clean rotation, projector-amplitude recovery, actual-signal Clifford threshold and paid balanced and 3:1 branches. |
| [Logarithmic precision depth](depth/LOGARITHMIC_PRECISION_DEPTH.md) | R95 logarithmic-depth law on its stated growing-precision range. |
| [Coarse flags and sparse correction](depth/COARSE_FLAG_SPARSE_CORRECTION.md) | R95 opening: sparse correction to a coarse frame implemented at final accuracy. |
| [Small-workspace descendant source](depth/SMALL_WORKSPACE_DESCENDANT_SOURCE.md) | Borrowed calibration reduces initialized scratch; full-space approximation includes dirty return. |
| [Local frame depth with relaxed counts](depth/RELAXED_COUNT_LOCAL_DEPTH.md) | One-clean local depth with fixed-polynomial relaxed count/width budgets. |
| [Causal compact-coin depth](depth/CAUSAL_COMPACT_COIN_DEPTH.md) | R89 causal matching and reference transforms; retained preserved-prefix recursion. |
| [Product-coin dilation](depth/COIN_DILATION_DEPTH.md) | R87 product-coin embedding and spectral-label erasure with actual return. |
| [Prefix-selected coin terminal](depth/PREFIX_SELECTED_COIN_TERMINAL.md) | R88 prefix-selected real terminal; separate literal-width fallback. |
| [Compact fixed coins](depth/COMPACT_COIN_FLAGS.md) | Exact compact representation; not itself an in-place native source. |
| [Short-label subset routing](depth/SHORT_LABEL_SUBSET_ROUTING.md) | Paid staged shears and matching; not a free arbitrary-permutation compiler. |
| [Interval-dilation depth](depth/INTERVAL_DILATION_DEPTH.md) | R86 general interval embedding and paid overlap recovery. |
| [Selected dirty routing](depth/SELECTED_DIRTY_ROUTING.md) · [contiguous coin layouts](depth/SELECTED_DIRTY_ROUTING.md#7-a-logarithmic-depth-specialization-for-contiguous-intervals) | Exact selected dirty permutations and contiguous-layout specialization. |
| [Subtree-projector decoder](depth/SUBTREE_PROJECTOR_DECODER.md) | R78 fixed-accuracy decoder and corollary; paid reflection and label erasure. |
| [One-clean count and depth](depth/ONE_CLEAN_DEPTH.md) | R72 one-clean layer, terminal, width/precision and literal-phase interfaces. |
| [All-precision composition](depth/ALL_PRECISION_DEPTH.md) | R70 retained two-clean all-precision composition. |
| [Complex magnitude-frame depth](depth/COMPLEX_FRAME_DEPTH.md) | R71 retained two-clean complex extension and its dirty reservation. |
| [Whole-frame binary stream](depth/WHOLE_FRAME_BINARY_DEPTH.md) | Binary-source reuse with explicit precision cardinality in all queries. |
| [High-precision depth schedule](depth/HIGH_PRECISION_DEPTH.md) | Complete real-mask lift and separately charged native remainder. |
| [Complete sublinear-depth construction](depth/SUBLINEAR_T_DEPTH.md) · [compressed-column theorem](depth/SUBLINEAR_T_DEPTH.md#10-a-precision-uniform-extension-through-linear-precision) | Retained two-clean compressed-column construction and source-error completion. |
| [Shared binary terminal source](depth/SHARED_BINARY_TERMINAL.md) | One compact source across residual kernels and coherent failure history. |
| [Coherent descendant loader](depth/COHERENT_DESCENDANT_LOADER.md) | Signed-state loading, source labels and native calibration. |
| [Shared-gradient recovery](depth/SHARED_GRADIENT_RECOVERY.md) | Paid shared-gradient preparation, arithmetic and actual return. |
| [Shallow dirty queries](depth/SHALLOW_DIRTY_QUERIES.md) | Private native layers, arbitrary-dirty phases and suffix echoes. |
| [Nonuniform indicators](depth/NONUNIFORM_DIRTY_INDICATOR.md) | Linear count/work and logarithmic-address-depth indicator baseline. |

### Promised families and retained depth interfaces

These promised-family or retained-interface results keep their own hypotheses. R80–R85 are not replacements for the unrestricted R96 theorem; the encoding bound is architecture-specific.

- [R80 — Logarithmic depth for homogeneous magnitudes](depth/HOMOGENEOUS_MAGNITUDE_DEPTH.md)
- [R81 — Recursive compilation of prefix-selected terminal frames](depth/RECURSIVE_TERMINAL_DEPTH.md)
- [R82 — Bounded-density compilation against a positive structured reference](depth/BOUNDED_DENSITY_DEPTH.md) · [Affine-oriented reference](depth/BOUNDED_DENSITY_DEPTH.md#affine-oriented-reference-extension) · [Constant scalar-query transfer](depth/BOUNDED_DENSITY_DEPTH.md#bounded-density-scalar-transfer)
- [R83 — Logarithmic depth for affine branch orientations](depth/AFFINE_ORIENTATION_DEPTH.md)
- [R84 — Exact depth for deterministic Hopf frames](depth/DETERMINISTIC_FRAME_DEPTH.md)
- [R85 — Geometric-band recovery for arbitrary branch orientations](depth/GEOMETRIC_BAND_ORIENTATION_DEPTH.md)
- [Grouped terminal layers with whole-word coarse programs](depth/GROUPED_TERMINAL_DEPTH.md)
- [A sharp normalization limit for entry-indexed frame encodings](depth/ENTRY_INDEXED_ENCODING_LIMIT.md)
- [Preparation map for the remaining depth problem](depth/DEPTH_OBSTACLE_MAP.md)

The [prescribed scalar transfer](depth/PRESCRIBED_SCALAR_TABLES.md) gives a
conditional general depth bound, with a
[fixed-error pair-reflection wrapper](depth/PRESCRIBED_SCALAR_TABLES.md#pair-reflection-scalar-amplification)
and its more general
[full-space signed-gap premise](depth/PRESCRIBED_SCALAR_TABLES.md#full-space-signed-gap-source).
The [one-clean decision alternative](depth/PRESCRIBED_SCALAR_TABLES.md#one-clean-decision-source)
amplifies before imposing complete return, allowing raw garbage and a
nonflat acceptance gap only on the initialized code.
The [recorded-address recovery](depth/PRESCRIBED_SCALAR_TABLES.md#recorded-address-decision-source)
can instead start from correctly signed diagonal address blocks and
bounded total off-diagonal coupling. Its comparison charges angular
error once and pays the clean-sector visit factor on leakage.
Its [fixed-boundary information screen](depth/PRESCRIBED_SCALAR_TABLES.md#fixed-boundary-decision-source)
rules out address-conjugated table programs at the desired width.
An [interior Clifford](depth/PRESCRIBED_SCALAR_TABLES.md#interior-clifford-decision-source)
retains table-sized decoder information, but paired-row singlets defeat the natural
graph/shear choices, and an explicit symmetry breaker still has the wrong sign.
An [all-ones spectral obstruction](depth/PRESCRIBED_SCALAR_TABLES.md#boundary-independent-spectral-obstruction)
excludes every conjugating boundary for the universal literal-table middle-word prescription;
separate constant-table handling, preprocessing and other words remain open.
The [square-root-width corollary](depth/PRESCRIBED_SCALAR_TABLES.md#square-root-width-signed-gap-transfer)
states the weaker source target needed for a first asymptotic improvement;
the [two-band spectral screen](depth/FOUR_LAYER_SCALAR_GAP.md#two-band-signed-gap-sources)
does not establish a growing-depth lower bound. The scalar chapter also contains the
[self-inverse shear source reduction](depth/PRESCRIBED_SCALAR_TABLES.md#self-inverse-shear-tables)
and [thin-kernel rank screen](depth/PRESCRIBED_SCALAR_TABLES.md#thin-kernel-rank-obstruction).
[Shared rotation profiles](depth/PREFIX_ROTATION_PROFILES.md) give
unconditional depth for structured complete frames.
The [source reductions](depth/RETURNED_MASK_AND_ZERO_TEST.md),
[gate distribution](depth/NATIVE_LAYER_COUNT_DISTRIBUTION.md) and
[quartic mixing witness](depth/QUARTIC_FRAME_MIXING.md) have separate scopes.
The structured proofs use the [dirty rotation bank](depth/DIRTY_ROTATION_BANK.md),
[positive Haar construction](depth/POSITIVE_HAAR_FINGERPRINT.md),
[gatewise read-only equality](depth/GATEWISE_READ_ONLY_EQUALITY.md),
[sparse word lookup](depth/SPARSE_WORD_AND_FRAME.md) and
[bounded-nesting Haar defects](depth/SPARSE_HAAR_DEFECTS.md).
The fixed-layer results have separate proofs for the [zero-clean scalar gap](depth/FOUR_LAYER_SCALAR_GAP.md),
[precision dependence](depth/FOUR_LAYER_LINEAR_PRECISION.md)
and [one-clean interfaces](depth/ONE_CLEAN_NATIVE_INTERFACES.md).
[Quantitative decision bias](depth/ROBUST_DECISION_BIAS.md) bounds
the margin for typical tables through three unrestricted native T bands.
[Complete return](depth/ROBUST_DECISION_BIAS.md#complete-return-four-band-floor)
excludes four native bands for typical deepest-corner frames at the sharp limiting error.
[R106](depth/CHOI_SIX_LAYER_LOWER_BOUND.md#six-layer-lower-bound) excludes
five bands for some phase-dressed complex frames at error $`1/64`$,
one clean input and fixed square-root physical width.
[Paired real-block rejection](depth/REAL_PAIRED_LIFT_REJECTION.md) uses the
[signed two-bank law](depth/TWO_BANK_SIGNED_LAW.md#depth-floors) to give
seven-layer floors for both families at arbitrary finite width and counts. The [R107 intersection proof](depth/TWO_BANK_INTERSECTION.md#middle-bank-intersection),
[partition theorem](depth/TWO_BANK_RELATION_COMPONENTS.md#middle-bank-partition-bound)
and [stabilizer extent bound](depth/STABILIZER_TRANSITION_RECORDS.md#middle-stabilizer-extent)
remain structural results for the two-bank geometry.
The [selector packing](depth/SELECTOR_MAGNITUDE_PACKING.md) sets a width-free
record target for a growing depth bound. The [sign-frame path records](depth/SIGN_FRAME_PATH_RECORDS.md)
and [cubic T histories](depth/CUBIC_T_HISTORY.md) quantify coherent interference
at larger depths.
The [November evidence index](archive/november-2026/README.md) locates
the supporting finite checks and alternatives.

## Complete query transfers and clean-source promotion

These are complete interfaces and conditional transfers, not constructions of the missing shallow source. Completed return does not imply native read-only sharing, and logical call lower bounds are not unrestricted T-depth bounds.

- [R98 — From native query depth to complete-frame depth](depth/QUERY_DEPTH_FRAME_TRANSFER.md)
- [Moving indicators and paid normalization](depth/NORMALIZED_INDICATOR_TRANSFER.md) and [iterated complete-frame transfer](depth/ITERATED_QUERY_FRAME_TRANSFER.md)
- [Precision amplification for read-only indicators](depth/INDICATOR_PRECISION_AMPLIFICATION.md)
- [Randomized indicator limits](depth/INDICATOR_SKETCH_LIMITS.md)
- [Pinched polar promotion of literal signs](depth/PINCHED_POLAR_SIGN_PROMOTION.md) — reduction to zero clean inputs with arbitrarily small fixed error slack
- [Constant-accuracy readouts and the complete frame transfer](depth/APPROXIMATE_QUERY_FRAME_TRANSFER.md)
- [Boolean XOR queries inside the complete real frame](depth/BOOLEAN_QUERY_FRAME_REDUCTION.md), including [near-uniform positive frames](depth/BOOLEAN_QUERY_FRAME_REDUCTION.md#near-uniform-positive-frames) and the [width-independent raw-decision T-count bound](depth/BOOLEAN_QUERY_FRAME_REDUCTION.md#raw-decision-count)
- [Short-label permutation wrappers with paired dirty arrays](depth/PAIRED_PERMUTATION_ROUTING.md)
- [Indicator fusion](depth/POLYNOMIAL_OVERHEAD_INDICATOR_FUSION.md) · [Shared layers](depth/POLYNOMIAL_OVERHEAD_INDICATOR_FUSION.md#shared-layer-indicator-fusion) · [Parallel blocks and polynomial decoding](depth/POLYNOMIAL_OVERHEAD_INDICATOR_FUSION.md#parallel-block-fusion)
- [Removing a bounded clean bank from a complete XOR query](depth/DIRTY_PROMOTION_OF_CLEAN_QUERIES.md) — [general-k extension](depth/DIRTY_PROMOTION_OF_CLEAN_QUERIES.md#63-recovering-a-general-clean-bank-compression-with-one-extra-flag)
- [Parallel clean-source promotion: packing and spectral alternatives](depth/PARALLEL_CLEAN_PROMOTION.md) — [shifted-sector votes](depth/PARALLEL_CLEAN_PROMOTION.md#random-shift-clean-promotion)
- [Spectral clean-source promotion with paid paving frames](depth/MSS_SPECTRAL_PROMOTION.md) — [seven-selector alternative](depth/MSS_SPECTRAL_PROMOTION.md#8-a-lazy-seven-selector-filter-improves-uniform-precision)
- [Clean-sector parallelism: what the native schedule actually buys](depth/CLEAN_SECTOR_PARALLELISM_AUDIT.md)
- [Dirty-tree compilation from complete branch differences](depth/DIRTY_TREE_DIFFERENTIAL_RECURRENCE.md)
- [Which incomplete indicator interfaces still contain the full operation](depth/WEAKER_INDICATOR_INTERFACES.md)
- [Bank mixing and the complete lookup phase](depth/BANK_MIXING_AND_LOOKUP_PHASE.md) — Complete phase/indicator equivalence; derivative gauge permits address/work motion.
- [Table-specific probes and the remaining joint-word freedom](depth/TABLE_SPECIFIC_INDICATOR_INTERFACES.md)
### Encoded copy and field-bank tools

The interface, copy feasibility and decoder contracts are distinct. Use the
linked scopes before combining a seed, query and physical copy. Numerical
allocations stay in their proof homes; finite pilots establish no all-size gain.

- [Encoded dirty copy without a synthesized decoder](depth/ENCODED_DIRTY_COPY_INTERFACE.md) — Physical indicator from jointly paid carrier transition and copy; the abstract decoder need not be synthesized.
- [Exact dirty copying as a parity grading](depth/DIRTY_COPY_GRADING.md) — Exact parity grading for arbitrary unitary families, robust word tests, and a noncommuting calibration.
- [Native copy interactions and dual readout](depth/NATIVE_COPY_INTERACTION.md) — Native components, copy count/support screens, and product-seed rigidity with Clifford output duals.
- [Complete one-band copy feasibility](depth/ONE_BAND_COPY_FEASIBILITY.md) — Walsh support plus the carrier fixed point; the triple-axis joint-wall family fails despite passing the tensor screen.
- [Clifford output-dual grading](depth/CLIFFORD_DUAL_COPY_GRADING.md) — Extensive dual-orbit abelianization for one-band copies with arbitrary seeds; robust relation-word certificates.
- [Affine Pauli-orbit copy screen](depth/PAULI_ORBIT_COPY_SCREEN.md) — Clifford-dual error floor, one-bit endpoint and paid dirty-mask gauge; field shear has a different scope.
- [Extensive non-Clifford copy-axis span](depth/COPY_AXIS_SPAN.md) — Robust output-axis and T-count requirement; no growing depth conclusion.
- [Monomial query-seed copy obstruction](depth/MONOMIAL_QUERY_SEED_OBSTRUCTION.md) — Commuting query and seed-conjugated algebras fail even with an arbitrary physical copy.
- [Four-address Clifford seed and physical copy](depth/FIELD_COPY_CLIFFORD_PILOT.md) — Four-address central-sector grading and complete native indicator; finite construction.
- [Flat-seed field bank and six-T decoder](depth/FLAT_FIELD_BANK_PILOT.md) — Four-address non-Clifford bank, six-T decoder and complete indicator; finite construction.
- [Projective field recoupler](depth/PROJECTIVE_FIELD_RECOUPLER.md) — Eight-address decoders with and without returned helpers; exponential line enumeration limits scaling.
- [Complete field decoder Pauli domain](depth/FIELD_DECODER_PAULI_DOMAIN.md) — Full-intertwiner axis/count bound; independent cells fail even with joint Clifford walls and moving helpers.
- [Weak complete-probe Pauli domain](depth/WEAK_PROBE_PAULI_DOMAIN.md) — Weaker complete-probe domain and independent-cell error floors, including moving decoded helpers.
- [Disjoint-span two-band field decoders](depth/TWO_BAND_FIELD_DECODER_OBSTRUCTION.md) — Disjoint absorbed spans fail at fixed error; overlapping spans remain outside the screen.
- [Scalar-field radical copy screen](depth/SCALAR_FIELD_RADICAL_COPY_SCREEN.md) — Scalar-shear algebra-automorphism model fails for every address embedding.
- [Clifford seed copy structure](depth/CLIFFORD_SEED_COPY_STRUCTURE.md) — Separate commuting-symplectic-orbit and commuting-copy-axis screens for Clifford seeds.
- [Joint bank routing and the complete dirty indicator](depth/JOINT_ROUTING_INDICATOR_INTERFACES.md)

## Constructive components and source candidates

Each home separates its paid native operations from its first unpaid conversion. A scalar predicate, forward XOR query, inverse-column formula or trace character is not by itself a normalized complete indicator.

- [Exact two-layer quadratic queries with one returned dirty qubit](depth/QUADRATIC_NATIVE_QUERY.md)
- [Parallel weighted-cubic phases with returned dirty work](depth/DIRTY_CUBIC_PHASE_COMPILER.md) — Paid parallel cubic phase compiler with shared controls and coefficient-cube parity layers.
- [Local HRT operations and complete coherent feedback](depth/COHERENT_FEEDBACK_SOURCES.md) · [twenty-four-band pair-star fusion](depth/COHERENT_FEEDBACK_SOURCES.md#pair-star-hadamard-fusion) — Encoded Hadamards and complete feedback repairs; forward/inverse-coordinate mismatch remains.
- [Balanced native compilation of the HRT algebra permutations](depth/BALANCED_ALGEBRA_PERMUTATION.md)
- [Full-input algebra queries and fast returned multiplication](depth/ALGEBRA_QUERY_EXTRACTION.md)
- [A complete bank from one nonlinear algebra source](depth/FULL_BANK_CHARACTER_TRANSPORT.md) — [quadratic-inverse component](depth/FULL_BANK_CHARACTER_TRANSPORT.md#5-the-quadratic-inverse-has-a-paid-xor-query-not-a-paid-in-place-map) · [coherent-correction audit](depth/FULL_BANK_CHARACTER_TRANSPORT.md#6-the-choi-basis-is-paid-its-coherent-x-correction-is-not)
- [Direct output readout and the weaker algebra-source contract](depth/OUTPUT_ALIASED_CHARACTER_SOURCE.md) — [direct output version](depth/OUTPUT_ALIASED_CHARACTER_SOURCE.md#3-the-arbitrary-key-correction-has-the-same-weaker-return-interface)
- [Complete observable transport and the shared-key source limit](depth/OBSERVABLE_TRANSPORT_SOURCE.md)
- [A nonhomomorphic affine-pencil source for the complete bank](depth/NILPOTENT_PENCIL_OBSERVABLE_SOURCE.md) — [paired projector-Gram interface](depth/NILPOTENT_PENCIL_OBSERVABLE_SOURCE.md#paired-projector-readout) · [one-clean two-band case](depth/NILPOTENT_PENCIL_OBSERVABLE_SOURCE.md#two-band-projector-gram-gap) · [four-call recovery](depth/NILPOTENT_PENCIL_OBSERVABLE_SOURCE.md#four-call-gram-readout) · [joint two-clean recovery](depth/NILPOTENT_PENCIL_OBSERVABLE_SOURCE.md#two-clean-joint-gram-readout) · [latent-center interface](depth/NILPOTENT_PENCIL_OBSERVABLE_SOURCE.md#latent-center-readout)
- [A paid constant-depth approximate zero reflection](depth/EXPANDER_ZERO_REFLECTION.md) · [exact shared address stage](depth/EXPANDER_ZERO_REFLECTION.md#synchronized-anchored-generator-stage) · [mixed-selector return failure](depth/EXPANDER_ZERO_REFLECTION.md#mixed-selector-commutator) · [paid quarter-phase stage](depth/EXPANDER_ZERO_REFLECTION.md#quarter-phase-selector-stage) · [actual one-clean source](depth/EXPANDER_ZERO_REFLECTION.md#quarter-phase-flip-difference-source) — Paid zero reflection and quarter-phase source; complete-bank Gram remains wrong.
- [Coherent counters: an exact odd-key code and the missing native schedule](depth/COHERENT_COUNTER_SOURCE.md) — [one-pass limits](depth/COHERENT_COUNTER_SOURCE.md#9-one-pass-row-filters-clean-dimension-error-and-dirty-mixing) · [distributed counters](depth/COHERENT_COUNTER_SOURCE.md#distributed-cyclic-counter) · [full degree on every sector](depth/COHERENT_COUNTER_SOURCE.md#signed-clock-translates) · [finite-angle precision target](depth/COHERENT_COUNTER_SOURCE.md#a-finite-angle-precision-target-suffices)
- [Exact arithmetic with virtual Boolean functions and dirty work](depth/VIRTUAL_FUNCTION_ARITHMETIC.md)
- [Complete bank difference: a paid nonlinear merge and its depth cost](depth/COMPLETE_BANK_DIFFERENCE.md)
- [A complete indicator from fermionic bank motion](depth/BANK_MOTION_WALSH_INDICATOR.md) — [full spectral error](depth/BANK_MOTION_WALSH_INDICATOR.md#fermionic-spectral-error-contract) · [paid expander lift](depth/BANK_MOTION_WALSH_INDICATOR.md#expander-fermionic-lift) · [sparse-word obstruction](depth/BANK_MOTION_WALSH_INDICATOR.md#sparse-expander-lift-obstruction)
- [A paid Majorana Walsh probe and its restricted source cost](depth/MAJORANA_WALSH_QUERY.md)
- [Selective inversion, dirty scalar echoes, and independent-row cost](depth/SELECTIVE_INVERSION_DIRTY_INDICATOR.md) — [distance-profile audit](depth/SELECTIVE_INVERSION_DIRTY_INDICATOR.md#51-a-complete-distance-certificate-and-the-native-scheduling-gap) · [joint fixed-angle resynthesis](depth/SELECTIVE_INVERSION_DIRTY_INDICATOR.md#52-joint-resynthesis-pays-one-special-angle-detuning-call) · [joint decoding analysis](depth/SELECTIVE_INVERSION_DIRTY_INDICATOR.md#53-joint-clifford-decoding-of-the-relative-call-still-stops)
- [Parallel affine detuning: a paid batch and the remaining composition](depth/PARALLEL_AFFINE_DETUNING.md)
- [Pauli representation products](depth/SCALAR_REPRESENTATION_PRODUCT.md) — [two-visit width](depth/SCALAR_REPRESENTATION_PRODUCT.md#two-visit-marked-width) · [fixed-error returned words](depth/SCALAR_REPRESENTATION_PRODUCT.md#two-visit-returned-word-packing)
- [A noncommutative cycle character with complete dirty return](depth/NONCOMMUTATIVE_CYCLE_CHARACTER.md)
- [A Gauss-sum table encoding and its missing dirty query](depth/GAUSS_SUM_QUERY_ENCODING.md) · [paid constant-depth raw decisions](depth/GAUSS_SUM_QUERY_ENCODING.md#constant-depth-raw-decisions), tight in T-count but false on fixed dirty product superpositions
- [Gaussian inverse extraction: an exact identity and its paid boundary](depth/GAUSSIAN_INVERSE_EXTRACTION.md)
- [Weighted-chain factorization of finite Haar trees](depth/WEIGHTED_CHAIN_FACTORIZATION.md)

## Source-specific limits and failed compositions

Use these only with their stated actual-boundary, fiber, normalization or source-call premises. The read-only two-band compression bound differs from the one-clean two-band Gram screen in the pencil proof; neither is a dimension-growing unrestricted depth theorem.

### Band, selector and transport screens

- [Complete two-band sources with native read-only address](depth/READ_ONLY_TWO_BAND_SOURCE_GAP.md)
- [A Clifford-sum gap excludes bounded-clean two-band indicator sources](depth/FIXED_CLIFFORD_SUM_SOURCE_GAP.md) — [rank--norm refinement](depth/FIXED_CLIFFORD_SUM_SOURCE_GAP.md#10-rank-norm-bounds-sharpen-the-exact-and-finite-error-source-screen) · [bounded-clean projector-Gram screen](depth/FIXED_CLIFFORD_SUM_SOURCE_GAP.md#bounded-clean-two-band-gram-screen)
- [Clifford averages cannot select the complete lookup eigenspace](depth/CLIFFORD_LOOKUP_FIXED_SPACE.md)
- [Joint Fourier words and native source limits](depth/JOINT_FOURIER_WORD_LIMITS.md) — [two-band half-amplitude screen](depth/JOINT_FOURIER_WORD_LIMITS.md#51-two-source-bands-at-half-amplitude-reduce-to-two-clean-bands)
- [Overlapping two-band sources and transported output probes](depth/OVERLAPPING_TWO_BAND_SOURCES.md)
- [Simultaneous output parities and native support rank](depth/SIMULTANEOUS_OUTPUT_PARITY_LIMITS.md)
- [Limits of structured frames for spectral promotion](depth/SPECTRAL_PROMOTION_FRAME_LIMITS.md)
- [Crossed cubic kernels and complete observable transport](depth/CROSSED_CUBIC_KERNEL_SOURCE.md) — [normalized forward source](depth/CROSSED_CUBIC_KERNEL_SOURCE.md#normalized-forward-gram-source) · [Clifford signal-image gap](depth/CROSSED_CUBIC_KERNEL_SOURCE.md#clifford-signal-gram-gap) · [normalized half-bilinear trial](depth/CROSSED_CUBIC_KERNEL_SOURCE.md#normalized-half-bilinear-source) · [XOR-carry trial and changed acceptance question](depth/CROSSED_CUBIC_KERNEL_SOURCE.md#normalized-xor-carry-source); constructed words retain wrong lookup sectors
- [Signal-interleaved kernel sources](depth/SIGNAL_INTERLEAVED_KERNEL_SOURCE.md) — Complete Grams and tail-bank commutant screen; changed-bank three-query trial fails.
- [Coupled quarter-phase sources](depth/COUPLED_QUARTER_PHASE_SOURCE.md) — Paid path words, complete relative action and row-selective partial source; scalar and Gram defects remain.
- [Quarter-phase matching limits](depth/QUARTER_PHASE_MATCHING_LIMITS.md) — Matching/row-covariance invariants and the one-row dressed-expander gap.
- [Complete bank response and row isolation](depth/BANK_BIT_RESPONSE_AND_ROW_ISOLATION.md) — Two-row defect, fixed-row SELECT and aggregation costs; affine-cube collision is scoped.
- [Co-moving lookup stages](depth/CO_MOVING_LOOKUP_STAGE.md) — Paid bank motion and global echo; retained trials fail complete acceptance.
- [Co-moving selector readout](depth/CO_MOVING_SELECTOR_READOUT.md) — Address-relative tags and full-bank sectors; covariant orbit-pair singlet limit.
- [Entangling selector acceptance](depth/ENTANGLING_SELECTOR_ACCEPTANCE.md) — Paid selector controls, call/crossing-rank limits and retained nonlocal components; affine-Pauli screen is scoped.
- [Bank-coupled selector dynamics](depth/BANK_COUPLED_SELECTOR_DYNAMICS.md) — Paid bank/signal controls and Bell-cell witness; the bank-Hadamard trial fails its full Gram.
- [MOD3 zeta transport](depth/MOD3_ZETA_TRANSPORT.md) — Paid order-three baselines and two-band/three-layer screens; sublogarithmic joint transport remains unpaid.
- [Weak Pauli orbit compression](depth/WEAK_PAULI_ORBIT_COMPRESSION.md) · [two-band coefficient shear and complete assembly](depth/WEAK_PAULI_ORBIT_COMPRESSION.md#complete-coefficient-shear) — Paid coefficient shears and complete assembly; the paused recurrence has linear depth and scoped rank limits.
- [Native fusion of complete coefficient shears](depth/COEFFICIENT_SHEAR_NATIVE_FUSION.md) — Complete exchanges; regrouping, fixed-angle and common-basis/replica screens.
- [Coordinate-weighted pulse limits](depth/COORDINATE_WEIGHTED_PULSE_LIMITS.md) — Paid quarter angles and total-pulse bounds; Clifford pulses are not T layers.
- [Clifford-interleaved lookup](depth/CLIFFORD_INTERLEAVED_LOOKUP.md) — Clifford-fiber block limits and later-key-mixing requirement; the long Clifford-zeta trial fails.
- [Unrestricted three-band lookup sources](depth/THREE_BAND_LOOKUP_SOURCE_OBSTRUCTION.md) — Unrestricted zero-clean three-band source screen with a fixed complete-error floor; no growing frame-depth bound.
### Probe and orbit mechanisms

- [Clifford involution source](depth/CLIFFORD_INVOLUTION_SOURCE.md) — Paid four-band traceless Hermitian-Clifford source and scoped conjugation/Galois screens.
- [Complete Clifford symmetries of lookup](depth/LOOKUP_CLIFFORD_SYMMETRIES.md) — Exact lookup normal form, robust rounding and address preservation; two-bit mixing exception.
- [Joint address, carrier and helper source](depth/JOINT_ADDRESS_HELPER_SOURCE.md) — Paid quartic trials/repair and weighted-phase alternative; fixed and arbitrary coefficients have different scope.
- [Coherent central transport](depth/COHERENT_CENTRAL_TRANSPORT.md) · [reduced pair-register gauge](depth/COHERENT_CENTRAL_TRANSPORT.md#reduced-carrier-gauge) — Carrier-linear root criterion, four-band completion and scoped polarization-query bounds.
- [Ordered-matching probe source](depth/ORDERED_MATCHING_PROBE_SOURCE.md) — Paid matching fusion and minimal-tree query; depth remains linear.
- [Fixed-readout syndrome bound](depth/FIXED_READOUT_SYNDROME_BOUND.md) — Near-full syndrome requirement after low-degree Pauli transport; query grammar, not unrestricted depth.
- [Interleaved tree-probe algebra](depth/INTERLEAVED_TREE_PROBE_SOURCE.md) — Paid later-address wall and one-query error floors with arbitrary probes; opposite-query words lie outside.
- [Clifford-orbit query rank](depth/CLIFFORD_ORBIT_QUERY_RANK.md) — Literal affine-query lower bound with a Clifford starting reflection and arbitrary fixed decoder.
- [Two-address interleaved pilot](depth/TWO_ADDRESS_INTERLEAVED_PILOT.md) — Complete controlled-Hadamard source, paid decoder and actual inverse; finite benchmark.
- [Non-Clifford seed spread](depth/NONCLIFFORD_SEED_SPREAD.md) — Exact and robust seed-spread bounds; extensive paid seed does not imply shallow decoding.
### Field query and decoder chain

The algebraic decoder, augmented native decoder and sector-degree screen use
different helper contracts. Follow those contracts through the complete echo.

- [Field-shear intertwiner](depth/FIELD_SHEAR_INTERTWINER.md) — Paid field query, two-bit decoder and helper-valued probe freedom; invariant-stabilizer seeds fail.
- [Recursive field-shear decoder](depth/RECURSIVE_FIELD_SHEAR_DECODER.md) — All-size algebraic intertwiner and paid XOR batches; original in-place maps remain uncompiled.
- [Augmented field recoupler](depth/AUGMENTED_FIELD_RECOUPLER.md) — Uniform field/helper intertwiner with full return. Four calls to the established dirty indicator give a logarithmic-depth decoder within the relaxed fusion budgets.
- [Clifford-sector degree barrier](depth/FIELD_SECTOR_DEGREE_BARRIER.md) — Sharp helper-tableau degree requirement for Clifford sectors; fixed-frame affine-stage screen only.
### Gram, Bell and scalar-source screens

- [Dirty Choi teleportation and a sufficient residual probe](depth/DIRTY_CHOI_OBSERVABLE_SOURCE.md) — Complete Bell diagnostics and residual-probe extraction; paid polarization and width reductions.
- [Coupled final encoders](depth/COUPLED_FINAL_ENCODER.md) — Paid address/tag and bank-motion components; retained repairs fail complete transition.
- [Coupled order interference](depth/COUPLED_ORDER_GRAM_SOURCE.md) — Balanced two-unitary square readout and paid anchors; two finite bank-moving trials fail.
- [Affine orbit reflection source](depth/AFFINE_ORBIT_REFLECTION_SOURCE.md) — Paid charge-preserving motion and phase cochains; scoped degree bound and failed local anchor.
- [Transverse orbit reflections](depth/TRANSVERSE_ORBIT_REFLECTION_SOURCE.md) — Controlled-dressing normalization; paid non-diagonal trial has an all-size sector error.
- [Boolean reflection Gram sources](depth/BOOLEAN_REFLECTION_GRAM_SOURCE.md) — Paid spectral queries/quarter phases and full Gram criterion; flat-mixer sector obstruction.
- [A normalized scalar-kernel partial source](depth/SCALAR_KERNEL_FILTER_SOURCE.md) — Normalized partial source and fixed-diagonal rigidity; paid determinant query has the wrong scalar sector.
- [Corank-one Fourier kernels and Bell acceptance](depth/CORANK_FOURIER_BELL_SOURCE.md) — Complete Bell dilation and normalized sources; coherent-sector failures and acceptance-error transfer.
- [Two complete key-mixing tests for observable transport](depth/KEY_MIXING_OBSERVABLE_SCREENS.md)
- [Gaussian compression with a small clean signal](depth/GAUSSIAN_COMPRESSION_SOURCE_LIMITS.md)
- [Clifford projector-Gram rigidity](depth/CLIFFORD_PROJECTOR_GRAM.md) — Interleaved Clifford-fiber Gram rigidity; separate read-only affine-query bound.
- [Involutory Gaussian loops and their unsquared scalar limit](depth/INVOLUTORY_GAUSS_SOURCE_LIMITS.md)
- [Scalar phases of closed Gaussian circuits have bounded degree](depth/GAUSSIAN_SCALAR_LOOP_OBSTRUCTION.md)
- [Complete-input limits of two approximate equality filters](depth/APPROXIMATE_INDICATOR_FILTER_LIMITS.md)
- [Phase-signal and coherent-frame interfaces for complete queries](depth/PHASE_SIGNAL_QUERY_LIMITS.md)
- [Dirty geometric phase loops and the complete-bank cost](depth/DIRTY_GEOMETRIC_PHASE_LOOPS.md)
- [Joint detuning and the cost of independent fine-angle replacement](depth/JOINT_DETUNING_PRECISION_LIMITS.md)
- [Native sharing and complete-probe support](depth/NATIVE_INDICATOR_SHARING.md) — Incidence and robust linear source-count constraints; no growing-depth conclusion.
- [The count cost of replacing two indicators by many](depth/MULTIWAY_QUERY_COST_BARRIER.md)
- [A source-count barrier for symplectic commutator readout](depth/SYMPLECTIC_MODULE_QUERY_BARRIER.md) — [universal-probe conversion](depth/SYMPLECTIC_MODULE_QUERY_BARRIER.md#6-universal-pauli-probes-contain-a-complete-dirty-indicator) · [all R98 word-query budgets](depth/SYMPLECTIC_MODULE_QUERY_BARRIER.md#7-the-complete-r98-word-query-interface-follows-conditionally) · [Walsh phase attempt](depth/SYMPLECTIC_MODULE_QUERY_BARRIER.md#71-a-dense-walsh-phase-program-does-not-supply-the-faster-source)
- [An exact T-count barrier for the separate Walsh dual readout](depth/DUAL_FRAME_READOUT_BARRIER.md)
- [Nonlinear character transport: a returned native mechanism and its width cost](depth/NONLINEAR_CHARACTER_TRANSPORT.md)
- [A whole-word native-depth limit for Majorana-preserving indicator circuits](depth/WHOLE_WORD_MAJORANA_LIMITS.md)

## Constant-depth frame obstructions

The [resource frontier](../docs/OPEN_PROBLEM.md) owns the exact witnesses and
thresholds. These are separate from the constructive chain.

| Proof home | Role and scope |
|---|---|
| [Clean-aware depth obstruction](depth/CLEAN_AWARE_DEPTH_OBSTRUCTION.md), R73 | Fixed-clean error floors at three layers; no dimension-growing depth bound. |
| [Four-layer crossing rank](depth/FOUR_LAYER_CROSSING_RANK.md), R74 | Explicit gap and necessary middle-rank growth over all decompositions. |
| [Four-layer operator rigidity](depth/FOUR_LAYER_OPERATOR_RIGIDITY.md), R75 | Zero-clean five-layer bound; one-clean sector return alone is insufficient. |
| [One-clean midpoint rigidity](depth/ONE_CLEAN_MIDPOINT_RIGIDITY.md), R76 | Pauli/Hermitian-Clifford midpoint floors; unrestricted non-Clifford midpoints remain open. |
| [Inner clean spread](depth/ONE_CLEAN_INNER_SPREAD.md), R77 | Bounded-spread extension and outer-layer growth; unbounded spread remains eligible. |
| [Outer-overlap rigidity](depth/OUTER_OVERLAP_RIGIDITY.md), R97 | Bounded outer-axis misalignment floor; both misalignments may grow. |
| [Choi six-layer lower bound](depth/CHOI_SIX_LAYER_LOWER_BOUND.md#six-layer-lower-bound), R106 | Worst-case phase-dressed complex frames at error $`1/64`$, one clean input and $`q\le K\sqrt N`$ for fixed K and sufficiently large n; analytic endpoint-law argument with an [exact local certificate](depth/CHOI_SIX_LAYER_LOWER_BOUND.md#exact-local-certificate). |
| [Signed two-bank law](depth/TWO_BANK_SIGNED_LAW.md#depth-floors) and [paired real-block rejection](depth/REAL_PAIRED_LIFT_REJECTION.md) | Width-independent signed law for two native banks. Paired endpoint lifts exclude depth six at error $`1/64`$ and one clean input for some real frames. |
| [Clifford interlayer resynthesis](depth/CLIFFORD_COUNT_AT_SQUARE_ROOT_WIDTH.md) | Exact replacement with the same native depth and count gives the sharp worst-case Clifford order at square-root allocation. |
| [Dense signed Choi packing](depth/FULL_SIGN_CHOI_PACKING.md) and [compatible continuation records](depth/HOPF_RETURN_CONDITIONED_RECORD.md) | Dense signed profile packing and scoped short prefix records under the complete-return promise. |
| [Bent-state obstruction](depth/TWO_BANK_BENT_STATE_OBSTRUCTION.md) | A significant Gaussian probe need not give a small cubic fiber on an analytic product input. |
| [All-layer novelty](depth/ALL_BANK_NOVELTY_RETURN.md) and [T gates outside three layers](depth/THREE_BULK_BANK_RETURN.md) | Complete return constrains exclusive Pauli directions. At square-root T-count, some frames require $`\Omega(\sqrt N)`$ T occurrences outside any three layers. |
| [Sparse Hopf frames](depth/POLYNOMIAL_FEATURE_COMPRESSION.md) | Constant native depth on at most $`n^A`$ touched labels for fixed A, with [sparse star factorization](depth/SPARSE_STAR_FRAME_TRANSFER.md) and [clean-assisted depth](depth/CLEAN_ASSISTED_FRAME_DEPTH.md). |
| [Exact-return clean rotation](depth/EXACT_RETURN_LINEAR_CLEAN_ROTATIONS.md) and [joint dirty-key barrier](depth/DIRTY_KEY_JOINT_OPERATOR.md) | Linear clean precision workspace gives sublogarithmic rotation depth. Basis-preserving dirty-key sequences retain the old depth order. |
| [Signed-law proof details](depth/two_bank_signed/GEOMETRY.md) | [Paired geometry and support checks](depth/two_bank_signed/GEOMETRY.md), [syndrome parity](depth/two_bank_signed/SYNDROME_PARITY.md), [signed Gaussian record](depth/two_bank_signed/SIGNED_GAUSSIAN.md) and [conditioned real contrast](depth/two_bank_signed/REAL_CONDITIONED_CONTRAST.md). |
| [Three-bank exact-support example](depth/THREE_BANK_EXACT_SUPPORT.md) | An arbitrary Boolean table can be present in exact Pauli-transfer support at exponentially small amplitude. |

## Native Boolean rigidity and clean-code structure

The unrestricted two-band and zero-clean three-band Boolean statements coexist with conditional clean-code components. The complete one-clean three-band case split is in the pair-collapse and central-parity homes; its conservative error radius is not an arbitrary-fixed-accuracy growing-depth bound.

- [A robust linear T-count bound for the complete dirty indicator](depth/INDICATOR_PAULI_NULLITY.md)
- [Temporal Pauli-axis overlap and anticommutation cuts](depth/TEMPORAL_AXIS_BIAS.md) — exact bias descriptions, returned probe cones and coherent-sign requirements at arbitrary depth
- [Pauli-axis dependence and orthogonal components](depth/AXIS_TRAJECTORY_BIAS.md) — coherent sign and [linear trace test for complete return](depth/AXIS_TRAJECTORY_BIAS.md#linear-trace-cut-dependence)
- [Relative four-band bias with paired halves](depth/RELATIVE_FOUR_BAND_BIAS.md) — dense midpoint-law inverse and complete returned frame test
- [Joint transfer constraints for unrestricted two-layer queries](depth/UNRESTRICTED_TWO_LAYER_QUERY.md)
- [Two native T layers: diagonal rigidity and its clean-work boundary](depth/TWO_LAYER_DIAGONAL_RIGIDITY.md)
- [Three native T layers: a degree bound and a paid cubic query](depth/THREE_LAYER_NATIVE_STRUCTURE.md)
- [Matching native one-T bands through Cliffords](depth/ONE_BAND_AXIS_MATCHING.md) — [projected-band extension](depth/ONE_BAND_AXIS_MATCHING.md#6-a-projected-band-with-one-relation)
- [Clifford rigidity on a non-Pauli clean code](depth/CLEAN_CODE_CLIFFORD_RIGIDITY.md)
- [Occupied logical transport and a diagonal pair-center normal form](depth/OCCUPIED_LOGICAL_TRANSPORT.md)
- [Three layers with Pauli clean images have bounded Boolean degree](depth/PAULI_BOUNDARY_THREE_LAYER_RIGIDITY.md)
- [Three native layers with a fixed number of non-diagonal coordinates](depth/PARTIAL_DIAGONAL_THREE_LAYER_FEATURES.md) — [Exact repacking](depth/PARTIAL_DIAGONAL_THREE_LAYER_FEATURES.md#8-both-non-pauli-images-of-active-rank-one-can-be-repacked)
- [Exact decoding of a one-band non-Pauli clean code](depth/NONPAULI_CODE_DECODING.md)
- [Bounded relations in three commuting phase bands](depth/BOUNDED_RELATION_NATIVE_MATCHING.md)
- [Three commuting phase bands with a finite Pauli-supported insertion](depth/FINITE_INSERTION_THREE_LAYER_FEATURES.md)
- [Representation parameters of easy clean transitions](depth/CLEAN_TRANSITION_PARAMETERS.md) — [identity-target family](depth/CLEAN_TRANSITION_PARAMETERS.md#5-unbounded-determinant-codimension-for-literal-occupied-identity)
- [A computational degree bound from the common determinant defect](depth/DETERMINANT_DEFECT_DEGREE.md)
- [A rank-one interface for an unbounded clean transition](depth/RANK_ONE_CLEAN_PHASE_INTERFACE.md)
- [A joint algebra for nonzero clean-code probe characters](depth/JOINT_NONPAULI_PROBE_ALGEBRA.md)
- [Computational derivatives of the completed clean-transition phase](depth/COMPUTATIONAL_PHASE_DERIVATIVES.md)
- [Global constraints for a quadratically controlled Pauli insertion](depth/QUADRATIC_CONTROL_NATIVE_MATCHING.md)
- [Constant endpoint translations force a cubic Boolean phase](depth/CONSTANT_TRANSLATION_NATIVE_CLOSURE.md)
- [Native center saturation and the limit of Clifford decoding](depth/NATIVE_CENTER_SATURATION_LIMITS.md)
- [Actual native center witness and safe-axis derivative pruning](depth/ACTUAL_NATIVE_CENTER_WITNESS.md)
- [The native middle defect confines the remaining quadratic control](depth/MIDDLE_DEFECT_SUPPORT_CLOSURE.md)
- [One middle Pauli absorbs the external center displacement](depth/EXTERNAL_CENTER_MIDDLE_CORRECTION.md)
- [Growing middle displacement reduces to native pair permutations](depth/GROWING_DISPLACEMENT_NATIVE_ORBITS.md)
- [One central parity removes the rank-two insertion](depth/CENTRAL_PARITY_QUADRATIC_REDUCTION.md) — [literal relation factorization](depth/CENTRAL_PARITY_QUADRATIC_REDUCTION.md#7-the-exceptional-relation-recreates-a-quadratic-controlled-pauli)

## Original physical pairs and the four-band scout

The paired three-band branch is closed by Boolean pair collapse and full-space diagonal reduction. Earlier matching/center results remain components, not live gaps in that theorem. Four-band center transport retains actual native lists, literal phases and the occupied clean code; no general four-band ceiling is claimed.

- [Complete Booleanity collapses the original physical pair count](depth/BOOLEAN_ORIGINAL_PAIR_COLLAPSE.md) — [exhaustive one-clean three-layer corollary](depth/BOOLEAN_ORIGINAL_PAIR_COLLAPSE.md#9-complete-native-three-corollary-with-the-no-pair-constant-retained)
- [All-active one-pair reduction to a diagonal native three-band word](depth/ALL_ACTIVE_PAIR_DIAGONAL_REDUCTION.md)
- [Boolean recognition of an all-active pair from positive singletons](depth/POSITIVE_SINGLETON_PAIR_RECOGNITION.md)
- [Four-band scout: actual pair transport and an added-band coupling certificate](depth/FOUR_BAND_ORIGINAL_PAIR_SCOUT.md)
- [Four-band center transport and the first unmatched native axis](depth/FOUR_BAND_CENTER_TRANSPORT.md) — [physical-pair revision](depth/FOUR_BAND_CENTER_TRANSPORT.md#g-a-sole-unmatched-anticommuting-factor-must-merge-natively) · [singular physical-block reduction](depth/FOUR_BAND_CENTER_TRANSPORT.md#i5-singular-silent-blocks-have-a-paid-kernel-size-reduction) · [paid paired resynthesis](depth/FOUR_BAND_CENTER_TRANSPORT.md#f-a-paid-two-band-resynthesis-of-the-fully-matched-mechanism) · [coupled six-wire endpoint obstruction](depth/FOUR_BAND_CENTER_TRANSPORT.md#coupled-six-wire-endpoint-obstruction) for every T/T-dagger orientation of the fixed axes
- [Higher-support physical pairs and the Boolean completion test](depth/HIGHER_SUPPORT_PAIR_BOOLEANITY.md)
- [Original middle pairs as a finite physical insertion](depth/ORIGINAL_MIDDLE_PAIR_INSERTIONS.md)
- [A common center forced by the occupied Boolean phase](depth/OCCUPIED_BOOLEAN_PAIR_CENTER.md)
- [Bounded native profile distortion modulo the genuine center](depth/CENTRAL_MODULE_NATIVE_PROFILES.md)
- [A minimal physical pair and its required output partner](depth/MINIMAL_PHYSICAL_PAIR_COMPLETION.md) — [paired rank-two extension](depth/MINIMAL_PHYSICAL_PAIR_COMPLETION.md#5-all-paired-sources-with-two-clean-active-axes-at-both-endpoints) · [one-sided rank-two extension](depth/MINIMAL_PHYSICAL_PAIR_COMPLETION.md#6-one-rank-two-endpoint-permits-the-other-active-rank-to-grow) · [larger-support analysis](depth/MINIMAL_PHYSICAL_PAIR_COMPLETION.md#8-larger-physical-support-a-two-band-sector-encoder-and-a-one-band-obstruction)
- [A complete original-pair bound when the input silent list commutes with the middle](depth/ALL_ACTIVE_ORIGINAL_PAIR_CLOSURE.md)
- [An original-pair bound with a bounded middle-singleton coupling rank](depth/ORIGINAL_PAIR_SINGLETON_COUPLING.md)
- [An enlarged actual center for one all-active pair without middle singletons](depth/PAIR_ONLY_ENLARGED_CENTER.md)
- [All-active original-pair closure with arbitrary singleton coupling](depth/ALL_ACTIVE_SINGLETON_CLOSURE.md)

## Read-only queries and source-transport classes

These results require their stated read-only boundaries, comparison operators, exact source classes or bounded parameters. Native layer counts, completed query rounds and source representation parameters are distinct.

- [Two-layer rigidity with a preserved address](depth/READ_ONLY_TWO_LAYER_RIGIDITY.md) — [exact one-clean two-layer phase argument](depth/READ_ONLY_TWO_LAYER_RIGIDITY.md#5-exact-one-clean-queries-are-affine)
- [Three- and four-layer rigidity with a preserved address](depth/READ_ONLY_THREE_LAYER_RIGIDITY.md) — [section 8 of the same proof home](depth/READ_ONLY_THREE_LAYER_RIGIDITY.md#8-four-layers-with-zero-clean-qubits-degree-at-most-two) · [word-valued extension](depth/READ_ONLY_THREE_LAYER_RIGIDITY.md#87-word-valued-queries-the-outer-shear-is-additive)
- [Five-layer read-only rigidity and native defects](depth/READ_ONLY_FIVE_LAYER_REDUCTION.md) — [Section 5.4](depth/READ_ONLY_FIVE_LAYER_REDUCTION.md#54-span-preserving-comparisons-a-finite-degree-bound) · [shared-prefix invariant](depth/READ_ONLY_FIVE_LAYER_REDUCTION.md#55-shared-prefix-comparisons-a-robust-quadratic-group-map) · [Section 5.6](depth/READ_ONLY_FIVE_LAYER_REDUCTION.md#56-native-defects-a-general-five-layer-degree-bound)
- [Six-layer native reduction and a Pauli-comparison degree bound](depth/READ_ONLY_SIX_LAYER_REDUCTION.md) — [six-layer source counterexample](depth/READ_ONLY_SIX_LAYER_REDUCTION.md#9-full-return-supplies-no-source-wide-inverse-coverage)
- [Exact phase relocation onto arbitrary dirty work](depth/READ_ONLY_PHASE_RELOCATION.md)
- [Clifford transport through a third-level source](depth/NATIVE_CLIFFORD_TRANSPORT.md)
- [Native band structure of third-level sources](depth/NATIVE_BAND_SOURCE_STRUCTURE.md)
- [Three native bands with at most one-dimensional overlap](depth/ONE_OVERLAP_SOURCE_STRUCTURE.md)
- [Three native bands with two-dimensional overlap](depth/TWO_OVERLAP_SOURCE_STRUCTURE.md)
- [Native source structure at arbitrary overlap](depth/ISOLATED_NATIVE_CORE_STRUCTURE.md)
- [Uniform native transport through controlled Paulis](depth/CONTROLLED_PAULI_TRANSPORT.md)
- [Native transport through a diagonal third-level source and a bounded core](depth/HYBRID_DIAGONAL_CORE_TRANSPORT.md)
- [Uniform Clifford transport from bounded Pauli deficiency](depth/BOUNDED_DEFICIENCY_TRANSPORT.md)
- [Transport through a literal permutation source](depth/PERMUTATION_SOURCE_TRANSPORT.md)
- [Returned diagonal source words have bounded Boolean degree](depth/RETURNED_DIAGONAL_ECHO_DEGREE.md)
- [Why a word cannot cancel the two native baseline families alone](depth/BASELINE_WORD_OBSTRUCTION.md)
- [Four-layer representations: exact scope checks](depth/FOUR_LAYER_REPRESENTATION_LIMITS.md)

## Retained grouped-source schedules and diagnostics

These earlier methods isolate costs and preserve counterexamples. Their
individual limitations do not obstruct the later complete-column compiler.

| Proof home | Role and scope |
|---|---|
| [Restricted source depth](depth/SOURCE_T_DEPTH.md) | Matching only in the stated Majorana-linear architecture. |
| [Two-layer source obstruction](depth/SHALLOW_SOURCE_OBSTRUCTION.md) | Full-input gaps in the specified two-layer source model. |
| [Source leakage](depth/SOURCE_LEAKAGE_DIAGNOSTICS.md) | Coherent radial leakage invalidates ideal-angle-only error substitution. |
| [Flag echoes](depth/HOPF_FLAG_ECHO.md) | Exact echo errors and a same-mask exception; generic leakage survives. |
| [Radial filter](depth/HOPF_RADIAL_FILTER.md) | Paid phase-correct filtering; inherited source depth order remains. |
| [Batched lookup](depth/BATCHED_DIRTY_LOOKUP.md) | Valid earlier lookup schedule with its own ledger. |
| [Common-source rearrangement](depth/COMMON_SOURCE_REUSE.md) | Stale-monitor and fresh-bank counterexamples; return mechanism still required. |
| [Protected unary source](depth/PROTECTED_UNARY_SOURCE.md) | One preparation across groups; removes only source-boundary overhead. |
| [Windowed predicates](depth/WINDOWED_GROUP_PREDICATES.md) | Consumed activity caches with exact inactive cancellation. |
| [Shared-prefix queries](depth/SHARED_PREFIX_QUERY_AUDIT.md) | Exact and approximate full-bank cache capacity with arbitrary dirty mixing, plus refresh and correction costs; special affine promises are separate. |
| [Retained-source fusion](depth/RETAINED_SOURCE_FUSION.md) | Paid fusion and stabilizer completion; ordered complementary transport remains. |

## Session records and designs

Consult these when a proof or route decision leaves an unresolved derivation,
failed attempt or design choice to recover. They retain the scope known at the
time; their instructions are historical unless WORKSPACE reaffirms them.
Prompts are labelled **design**, and do not establish results. Cross-topic
records are filed under their principal mechanism; original filenames remain
searchable. Every retained record is linked below.

[Sources/readout](#source-acceptance-and-readout-records) ·
[Transfers](#transfer-and-promotion-records) ·
[Depth/precision](#complete-frame-depth-and-precision-records) ·
[Native transport](#read-only-query-and-native-transport-records) ·
[Clean codes/pairs](#clean-code-and-physical-pair-records)

### Source, acceptance and readout records

- [Amplitude-uniform source limits and a paid joint detuning](depth/AMPLITUDE_UNIFORM_SOURCE_RESULT.md)
- [Complete bank motion is paid; a shallow source remains missing](depth/BANK_MOTION_CONTINUATION_RESULT.md)
- [One algebra source serves the whole indicator bank](depth/CHARACTER_SOURCE_REVISION_RESULT.md)
- [Weaker coherent sources and uniform all-active one-pair closure](depth/COHERENT_SOURCE_AND_ONE_PAIR_RESULT.md)
- [Coupled incidence, signed normalization and a complete inverse query](depth/COUPLED_INCIDENCE_SESSION_RESULT.md)
- [Pay the readout before claiming a shallower source](depth/DIRTY_KEY_REVISION_RESULT.md)
- [Spectral promotion, zero tests and complete sources](depth/EXPANDER_AND_SOURCE_SCOPE_REVISION_RESULT.md)
- [Gaussian readout, scalar phases and physical-center transport](depth/GAUSSIAN_AND_CENTER_REVISION_RESULT.md)
- [Complete joint indicators and growing native displacement](depth/JOINT_INDICATOR_SESSION_RESULT.md)
- [The complete selective word remains unpaid](depth/JOINT_SELECTIVE_CONTINUATION_RESULT.md)
- [Native sharing and table-specific indicator probes](depth/NATIVE_SHARING_SESSION_RESULT.md)
- [Keep the destination, change the source mechanism](depth/OBSERVABLE_SOURCE_REVISION_RESULT.md)
- [Complete transitions from overlapping two-band sources](depth/OVERLAPPING_SOURCE_SESSION_RESULT.md)
- [Parallel access is paid; selective dynamics remain missing](depth/PARALLEL_ACCESS_REVISION_RESULT.md)
- [Pay parallel promotion, then test the complete source](depth/PARALLEL_PROMOTION_AND_KERNEL_REVISION_RESULT.md)
- [Native source scope and complete projector readout](depth/READOUT_AND_NATIVE_SOURCE_REVISION_RESULT.md)
- [Two-band source obstruction and the continuing physical-pair scout](depth/TWO_BAND_SOURCE_GAP_SESSION_RESULT.md)
- [Zero-character source certificates and an intrinsic transport test](depth/ZERO_CHARACTER_SESSION_RESULT.md)

### Transfer and promotion records

- [A paid clean-source route to the dirty indicator](depth/CLEAN_PROMOTION_SESSION_RESULT.md)
- [Dirty-query reformulation: execution outcome](depth/DIRTY_QUERY_SESSION_RESULT.md)
- [Keep the depth destination, relax the source count requirement](depth/INDICATOR_FUSION_REVISION_RESULT.md)
- [Restored-address queries and the complete-frame transfer](depth/RESTORED_ADDRESS_SESSION_RESULT.md)

### Complete-frame depth and precision records

- [Runnable prompt for a five-hour depth research session](depth/RESEARCH_SESSION_PROMPT.md) — design
- [Fixed-accuracy depth research session: execution record](depth/RESEARCH_SESSION_RESULT.md)
- [Read the complete flag and pay precision once](depth/FULL_FLAG_DEPTH_PROMPT.md) — design
- [Complete flags and local precision: execution outcome](depth/FULL_FLAG_DEPTH_SESSION_RESULT.md)
- [General magnitudes from exposed clean space](depth/GENERAL_MAGNITUDE_RECOVERY_PROMPT.md) — design
- [General-magnitude recovery: session result](depth/GENERAL_MAGNITUDE_RECOVERY_SESSION_RESULT.md)
- [Branch-orientation depth session](depth/BRANCH_ORIENTATION_SESSION_RESULT.md)
- [Joint orientation and recovery](depth/JOINT_ORIENTATION_RECOVERY_PROMPT.md) — design
- [Joint orientation and recovery: session result](depth/JOINT_ORIENTATION_RECOVERY_SESSION_RESULT.md)
- [Algebraic side results from the joint orientation session](depth/JOINT_ORIENTATION_DISCOVERY_NOTES.md)
- [Joint decoder and terminal depth session](depth/JOINT_DEPTH_SESSION_RESULT.md)
- [Factor the interval recovery](depth/INTERVAL_RECOVERY_FACTORIZATION_PROMPT.md) — design
- [Interval-recovery factorization: session result](depth/INTERVAL_RECOVERY_FACTORIZATION_SESSION_RESULT.md)
- [Product-coin continuation: causal batching and recursive depth](depth/COIN_CONTINUATION_SESSION_RESULT.md)
- [Move precision into borrowed work](depth/BORROWED_PRECISION_BRIDGE_PROMPT.md) — design
- [Borrowed precision and direct programming: execution outcome](depth/BORROWED_PRECISION_BRIDGE_SESSION_RESULT.md)
- [Carry the workspace through the catalogue](depth/CATALOGUE_BOOTSTRAP_PROMPT.md) — design
- [Catalogue bootstrap session: the local compiler carries its workspace](depth/CATALOGUE_BOOTSTRAP_SESSION_RESULT.md)
- [Precision without repeated long-prefix work](depth/PRECISION_TERMINAL_PROMPT.md) — design
- [Precision-terminal session: grouping the noncommuting middle](depth/PRECISION_TERMINAL_SESSION_RESULT.md)
- [Compose the terminal with returned borrowed work](depth/TERMINAL_SOURCE_GAUGE_PROMPT.md) — design
- [Whole-terminal session: logarithmic general depth](depth/TERMINAL_SOURCE_GAUGE_SESSION_RESULT.md)
- [Precision-uniform follow-up: execution record](depth/UNIFORM_PRECISION_SESSION_RESULT.md)

### Read-only query and native transport records

- [Unrestricted two-layer queries: joint constraints and native return](depth/JOINT_TRANSFER_SESSION_RESULT.md)
- [Three-layer queries: execution outcome](depth/THREE_LAYER_QUERY_SESSION_RESULT.md)
- [Three-layer revision: a native degree invariant and a paid cubic query](depth/THREE_LAYER_NATIVE_SESSION_RESULT.md)
- [Four-layer query closure: follow-up outcome](depth/FOUR_LAYER_QUERY_SESSION_RESULT.md)
- [Five-layer query continuation: a normalizer gap and two mechanism tests](depth/FIVE_LAYER_QUERY_SESSION_RESULT.md)
- [Native defects close the five-layer read-only degree gap](depth/NATIVE_DEFECT_SESSION_RESULT.md)
- [Six-layer Pauli comparisons and diagonal-source bounds](depth/SIX_LAYER_TRANSPORT_SESSION_RESULT.md)
- [Span-preserving comparisons and the cost of returned sources](depth/SPAN_PRESERVING_SESSION_RESULT.md)
- [Returned-query invariants: execution outcome](depth/RETURNED_QUERY_SESSION_RESULT.md)
- [Native axes, scalar return and the missing relation](depth/RETURNED_RELATIONS_SESSION_RESULT.md)
- [Native partial conjugation: cube relations and returned phase mechanisms](depth/NATIVE_PARTIAL_ACTION_SESSION_RESULT.md)
- [Native Clifford transport and nonlinear returned characters](depth/NATIVE_TRANSPORT_SESSION_RESULT.md)
- [Three native bands and a noncommutative return mechanism](depth/THREE_BAND_NONLINEAR_SESSION_RESULT.md)
- [Overlap-one closure and the cost of the cycle source](depth/ONE_OVERLAP_SESSION_RESULT.md)
- [Overlap-two sources, bounded-core transport, and commuting inverse pivots](depth/TWO_OVERLAP_SESSION_RESULT.md)
- [Unbounded paired cores and controlled-Pauli transport](depth/UNBOUNDED_CONTROL_SESSION_RESULT.md)
- [The in-place permutation checkpoint](depth/PERMUTATION_BRIDGE_SESSION_RESULT.md)

### Clean-code and physical-pair records

- [The unrestricted one-clean four-layer gap](depth/ONE_CLEAN_FOUR_LAYER_PROMPT.md) — design
- [One-clean four-layer session: outer misalignment and the remaining gap](depth/ONE_CLEAN_FOUR_LAYER_SESSION_RESULT.md)
- [Joint encodings: unrestricted one-clean two-layer Boolean rigidity](depth/DIAGONAL_ENCODING_SESSION_RESULT.md)
- [Clean-code revision and a paid algebra recovery](depth/CLEAN_CODE_ALGEBRA_SESSION_RESULT.md)
- [Non-Pauli clean codes and the cost of changing representations](depth/NONPAULI_BOUNDARY_SESSION_RESULT.md)
- [Logical transport, native algebra costs, and the remaining depth question](depth/OCCUPIED_TRANSPORT_SESSION_RESULT.md)
- [Clean-transition phase and representation cost](depth/CLEAN_TRANSITION_PHASE_SESSION_RESULT.md)
- [The computational phase and the complete native source](depth/COMPUTATIONAL_PHASE_SESSION_RESULT.md)
- [Constant translations and approximate query transfer](depth/CENTRAL_COCYCLE_SESSION_RESULT.md)
- [Joint defects, bounded relations, and the complete probe task](depth/JOINT_NONPAULI_TRANSPORT_SESSION_RESULT.md)
- [Global native matching and the exact readout cost](depth/SHARED_CENTER_SESSION_RESULT.md)
- [Retain the native middle and bound its probe action](depth/EXTERNAL_CENTER_SESSION_RESULT.md)
- [Where the remaining native cubic defect can live](depth/MIDDLE_DEFECT_SESSION_RESULT.md)
- [Fix one genuine parity before counting matrix features](depth/CENTRAL_PARITY_REVISION_RESULT.md)
- [Remove the matrix core before counting its features](depth/STRUCTURAL_PAIR_REVISION_RESULT.md)
- [Use Booleanity before resynthesizing negative singletons](depth/ORIGINAL_PAIR_COLLAPSE_RESULT.md)

## Attribution and reproducibility

The [research literature notes](RELATED_WORK.md) retain comparisons.
Stable source/result identifiers belong to the
[source catalogue](../docs/reference/SOURCE_CATALOGUE.md); executable checks and
their limitations belong to the
[verification catalogue](../docs/reference/VERIFICATION_CATALOGUE.md).

The binary-source terminal retains shared-source composition R12/R14,
LCU recovery F1/F10/F11 and exact bounded controls R20 as identified in those
homes. The [older uniform construction](../docs/UNIFORM_PRECISION_DEPTH.md),
[independent precision lower bounds](../docs/FAULT_TOLERANT_COMPILER.md#10-matching-lower-bounds-and-their-lineage)
and [full-frame geometry](../docs/HOPF_INTERFACE.md) remain authoritative.
Finite checks support literal identities, not asymptotic proofs or scalable
emitters. The entire research corpus remains in link, mathematics and
presentation validation.
