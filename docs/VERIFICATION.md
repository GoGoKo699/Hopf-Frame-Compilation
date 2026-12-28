# Proof and executable correspondence

[← QBP consequence](QBP_CONSEQUENCE.md) · [Complete narrative](../REVIEW.md) · [Source map →](SOURCE_MAP.md)

Use the [claim index](#claim-to-evidence-index) to find a check, or
[reproduce the checks](#9-reproduce-the-checks) from the repository root.

## 1. Evidence levels

| Level | Meaning in this repository |
|---|---|
| analytic proof | a dimension-independent operator or resource argument |
| explicit construction | a complete reversible or logical-gate schedule is supplied |
| imported exact synthesis | an elementary compiler theorem is used under its stated model |
| finite regression check | independently constructed matrices, states, schedules, or ledgers are compared |

## Claim-to-evidence index

The [three theorems](../manuscript/PUBLICATION_SCOPE.md#model-and-main-results)
are analytic. The following checks cover parts of their proofs. The
[full validation procedure](../scripts/README.md#research-validation)
also covers the supporting results A–D and their separate contracts.

| Theorem | Argument | What can be replayed |
|---|---|---|
| 2. Complete frames | [Transfer word queries](../research/depth/QUERY_DEPTH_FRAME_TRANSFER.md) and [resynthesize Clifford layers](../research/depth/CLIFFORD_COUNT_AT_SQUARE_ROOT_WIDTH.md). | The [Clifford check](../scripts/certificates/native_depth_frontier/verify_clifford_frames.py) tests small words, inverses and phases. The full asymptotic circuit has no general native emitter. |
| 1. State preparation | [Restrict the complete frame to its first column](../REVIEW.md#3-from-state-preparation-to-hopf-frames). The joint vector error includes return of all work. | The [frame tests](../tests/test_frames.py) include the three-qubit example with a trivial state column and a complex right subtree. The [walkthrough](../scripts/reviewer_walkthrough.py) checks the marker convention. The general restriction and count lower bounds are analytic. |
| 3. Exact lookup | [Align signed clocks](../research/depth/SIGNED_CLOCK_ALIGNMENT.md), [recurse on shorter keys](../research/depth/SHIFTED_KEY_ROUTING.md) and use the [word allocation](../research/depth/PARALLEL_BILINEAR_WORD_QUERY.md). | [Indicator replays](../scripts/certificates/indicator_transfer/README.md) check extraction, phase correction, key selection and alignment. The all-size recurrence and volume bounds are analytic. |

At fixed precision the [guarded count and four-pass tests](../tests/test_guarded_count.py)
check the nested calls and error ledger. The [Gram certificate](../scripts/certificates/indicator_transfer/verify_four_pass.py)
uses exact rational interpolation. The [work-return tests](../tests/test_exact_work_transfer.py)
cover leakage, occupied selectors and the small real-frame fallback.
See [what the tests establish](reference/VERIFICATION_CATALOGUE.md#prescribed-tables-and-complete-frame-depth).

The [earlier joint-return corollary](JOINT_RETURN_FRAMES.md) has [operator checks](../tests/test_joint_return_frames.py)
for nonzero clock sectors, helper leakage, selected digits and literal
leaf phases. Run `python -m unittest tests.test_joint_return_frames`.
The tests model completed queries and one-helper circuits.

The [exact-return proof](ZERO_CLEAN_FRAMES.md) has a
[separate test module](../tests/test_zero_clean_frames.py). It compares
the full layer product with the recursive marker construction and checks
off-axis perturbations, cancellation, quantized inputs and phase ties.
It checks the exact recursive phase on all borrowed values and the
packing at several precisions. Run
`python -m unittest tests.test_zero_clean_frames`. The query costs,
entropy bounds and determinant obstruction are analytic.

### Lower bounds, supporting theorems and earlier constructions

| Claim | Analytic proof | Principal executable evidence | Boundary |
|---|---|---|---|
| Complex six-layer lower bound R106 | [Choi-measurement proof](../research/depth/CHOI_SIX_LAYER_LOWER_BOUND.md#six-layer-lower-bound) | [Exact certificate replay](../scripts/verify_choi_six_layer_certificate.py), with [sources and provenance](../scripts/certificates/choi_six_layer/README.md) | Exhaustive four-bit finite certificate supplies the local envelope in the analytic packing argument. Five-layer moment compression, concentration and the sufficiently-large-n one-clean theorem remain analytic; real-only and growing-depth claims are separate. |
| Signed two-bank depth floors | [Two-bank law and depth application](../research/depth/TWO_BANK_SIGNED_LAW.md#depth-floors) | [Real contrast and signed Gaussian replays](../research/depth/TWO_BANK_SIGNED_LAW.md#6-reproduction), plus the R106 complex certificate | The bounded cases give local inequalities and test chronological phases. Signed record compression and the width-independent packing are analytic. |
| Real seven-layer floor | [Paired real-block proof](../research/depth/REAL_PAIRED_LIFT_REJECTION.md) | [Paired-lift replay](../scripts/certificates/native_depth_frontier/verify_real_paired_lift.py) | Exact local binomial certificates and bounded coherent rectangles supplement the all-size incidence and signed-record arguments. |
| A: exact complete frame | [Compiler theorem](COMPILER_THEOREM.md) | Exact-frame, strict-zero, decoder, router, and resource suites in §§2–8 below | UCG and multi-controlled-X elementary synthesis are imported |
| B: sufficient-clean matching T count | [Fault-tolerant compiler](FAULT_TOLERANT_COMPILER.md) | [Four exact receipt suites](../verification/fault_tolerant/README.md), resource ledgers, and full-input approximation checks | Finite kernels and analytic resource proxies; no general native frame emitter |
| C: one-clean count frontier | [Growing-source theorem](../research/endpoint/GROWING_SOURCE_COMPILER.md#11-precision-uniform-one-clean-count), [banked frontier](../research/endpoint/GROWING_SOURCE_COMPILER.md#12-optimal-banked-count-frontier), [one-clean baseline](ONE_CLEAN_COMPILER.md) | [Operator-source checks](../tests/test_operator_source_compiler.py), native phase and query checks; bounded growing-source, conjugate-recovery and bank-allocation diagnostics | Finite emitted components and supplied diagnostic matrices; no general native frame emitter; full joint return error is included |
| D. Optimal count and simultaneous depth | [R79](../research/depth/UNIFORM_SUBTREE_DEPTH.md) uses the R78 decoder and R72 terminal | [Subtree and spectral tests](../tests/test_subtree_projector_decoder.py), [one-clean words](../tests/test_one_clean_compiler.py) and [R78–R79 fixture records](reference/DEPTH_FIXTURES.md#r78-r79) | All-precision allocation, terminal composition and width splices are analytic. |
| All-precision depth | [R96](../research/depth/ALL_PRECISION_LINEAR_DEPTH.md) | [Capped references](../tests/test_fast_capped_geometric_reference.py) and [R96 fixtures](reference/DEPTH_FIXTURES.md#r96) | Dense completions test comparisons. The simultaneous resource bounds and full-isometry error are analytic. |
| Earlier depth schedules | [R95](../research/depth/LOGARITHMIC_PRECISION_DEPTH.md) and [R90](../research/depth/DIRTY_CATALOGUE_TERMINAL.md) | [Sparse correction](reference/DEPTH_FIXTURES.md#r95) and [dilation, routing and catalogue checks, R86–R90](reference/DEPTH_FIXTURES.md#r86-r90) | R95 treats logarithmic precision. The earlier schedules use fixed-precision constants. |
| Entry-indexed normalization barrier | [Encoding limit](../research/depth/ENTRY_INDEXED_ENCODING_LIMIT.md) | Exact Haar spectrum, explicit optimal factorization and nuclear-norm dual witness | Analytic proof for the stated factorization contract; no unrestricted native-depth or recovery-query lower bound |
| Zero-clean five-layer obstruction | [Operator rigidity, R75](../research/depth/FOUR_LAYER_OPERATOR_RIGIDITY.md) | [Exact image orbit, native split words, Clifford boundaries, and common-commutant audits](../tests/test_four_layer_operator_rigidity.py) | The [full-space scalar gap](../research/depth/FOUR_LAYER_SCALAR_GAP.md) holds at arbitrary dirty width. [Typical deepest-corner frames](../research/depth/ROBUST_DECISION_BIAS.md#complete-return-four-band-floor) require at least five layers at fixed clean count and small fixed error. |
| Fixed-clean four-layer rank requirement | [Initialized-sector rigidity, R74](../research/depth/FOUR_LAYER_CROSSING_RANK.md#51-quantitative-rigidity-on-the-initialized-sector) | [Symplectic, weighted-phase, and initialized-projector audits](../tests/test_four_layer_crossing_rank.py) | Analytic [linear precision bound](../research/depth/FOUR_LAYER_LINEAR_PRECISION.md) $`\Omega_a(L)`$ for the R74 witness. Whether four layers can approximate this rotation arbitrarily accurately with one clean qubit remains open. |
| Restricted one-clean five-layer obstructions | [Midpoint rigidity and finite projective order, R76](../research/depth/ONE_CLEAN_MIDPOINT_RIGIDITY.md) | [Phase descent, native midpoint, compressed-commutant, finite-boundary and cyclotomic checks](../tests/test_one_clean_midpoint_rigidity.py) | Pauli or Hermitian-Clifford encoded midpoint with unrestricted crossing rank; separate finite-projective-order occupied-block obstruction; neither condition follows from terminal return |
| Non-Clifford midpoint obstruction at bounded inner spread | [Inner clean-spread rigidity, R77](../research/depth/ONE_CLEAN_INNER_SPREAD.md) | [Flat expansions, exact sector moments, literal four-layer return, and finite-boundary audits](../tests/test_one_clean_inner_spread.py) | Explicit gap at each spread t; necessary minimum $`\Omega(\log\log L)`$ spread by the original R77 argument, strengthened to linear in L for the rotation witness in the [interface proof](../research/depth/ONE_CLEAN_NATIVE_INTERFACES.md); exact common-flip counterexample has constant occupied defect and does not refute the unrestricted conjecture |
| One-clean obstruction at bounded outer-axis misalignment | [Outer-overlap rigidity, R97](../research/depth/OUTER_OVERLAP_RIGIDITY.md), with [representation limits](../research/depth/FOUR_LAYER_REPRESENTATION_LIMITS.md) | [Nine exact fixtures](../tests/test_outer_overlap_rigidity.py): physical-axis signs and routing, transverse midpoint gauge, small parity families and center mixing, literal three-layer resplitting, and every occupied entry and determinant of the descent counterexample | The gap at bounded misalignment and uniform aligned threshold are analytic; finite fixtures check native identities and scope, not the unrestricted gap. Displayed complexity does not exclude another split; two added dirty wires remove only the demonstrated determinant obstruction |

The [November evidence index](../research/archive/november-2026/README.md)
maps the scalar transfer, prefix profiles, zero-clean scalar gap and
additional route proofs to their original checks. Its portable replay
exercises finite identities, recovery on arbitrary inputs and resource
arithmetic. The all-size depth claims follow from the linked proofs.

<a id="endpoint-count-evidence"></a>

<a id="two-clean-count-evidence"></a>

### One-clean count evidence

[Count-source checks](reference/SOURCE_AND_OPERATOR_FIXTURES.md#count-source-checks)
cover non-dyadic scales, phase dressing and conjugate recovery. Compare
the [base and banked ranges](../manuscript/PUBLICATION_SCOPE.md#result-c-the-one-clean-count-theorem)
before applying the lower bounds.

### Subtree-projector decoder evidence

[R78 and R79](reference/DEPTH_FIXTURES.md#r78-r79) share the same decoder.
The precision-dependent cost argument in R79 introduces no new circuit identity.

### Sublinear-depth evidence

The [shared-source and recovery checks](reference/SHARED_SOURCE_FIXTURES.md)
record the sublinear predecessor, native calibration, shared-gradient,
grouped-terminal and shared-binary-source fixtures. Their bounded words
and supplied table actions do not emit a complete native descendant
loader or certify asymptotic cutoffs and preprocessing.

### Detailed evidence records

The [verification catalogue](reference/VERIFICATION_CATALOGUE.md#reading-index)
connects modules, negative controls and implementation limits. See the
[endpoint fixtures](reference/VERIFICATION_CATALOGUE.md#endpoint-source-and-representation-checks)
for source and representation restrictions and the [state-based QBP checks](reference/VERIFICATION_CATALOGUE.md#state-based-qbp-coverage)
for the separate changed decoder.

## 2. What is represented locally

| Component | Local representation | Principal executable check | Imported ingredient |
|---|---|---|---|
| Hopf states and frames | dense matrices from independent recursive and addressed-layer constructions | complete equality, orthogonality, state and marker columns, chart domains, singular coordinates | Hopf geometry inherited from the earlier work |
| strict-zero echo | dense logical gates and exact reversible permutations | all four sectors, every nonfinal depth, full frames, inverse, and complex composition | UCG and ancilla-free MCT resource theorems |
| binary–one-hot decoder | explicit X/CNOT/Toffoli layers | basis action, arbitrary-basis reversibility, disjoint layers, counts, and clean return | constant-cost elementary decompositions |
| coherent router | explicit CNOT-fanout and Fredkin layers with sparse complex-state simulation | basis routing, entangled inputs, tail direct sum, complete cut, and zero leakage | coherent copy and constant-cost controlled gates |
| controlled subtree frames | exact logical token/flag-controlled rotations | equality to the ideal block-diagonal tail and flag cleanup | UCG and MCT synthesis |
| leaf-phase diagonal | exact block-diagonal UCG matrix | complete diagonal, inverse, common phase, and complex magnitude composition | UCG synthesis |
| resource theorem | integer and exact-rational ledgers | workspace peaks, schedule dispatch, endpoints, geometric sums, and cut inequalities | asymptotic primitive bounds |
| gradient records | parity, signed-histogram, and fast Walsh–Hadamard decoders | agreement of routes, empirical means, and deterministic record norms | QBP record identities |

The repository does not reproduce the elementary UCG or multi-controlled-X
compiler.  Those exact results are imported from the all-workspace
state-preparation framework.  Toffoli, Fredkin, controlled one-qubit gates, and
fixed-width controlled Givens rotations have exact constant-size,
constant-depth decompositions in the declared arbitrary-one-qubit+CNOT model.

## 3. Geometry and compiler contract

The frame suite checks:

- equality of the recursive and addressed-layer frames;
- real-frame orthogonality;
- phase-dressed complex magnitude-frame unitarity;
- the breadth-first marker convention;
- $g_{j,j}=a_j^2$ for unrestricted angles;
- $a_j=\sqrt{g_{j,j}}$ on the canonical domains;
- tolerance-aware regularity at floating-point chart boundaries;
- zero raw derivative and a unit chart-selected marker continuation at a
  singular coordinate.

The compiler-boundary fixtures check:

- two unitaries with the same prepared state but different marker columns;
- the resulting gradient change
  ```math
  (2,0,0)\longmapsto(0,\sqrt2,0);
  ```
- a checkpoint suffix that preserves one state but changes a derivative;
- an active-interface-safe suffix that preserves designated means without
  preserving the complete distribution.

Additional boundary tests exercise the sharp worst-observable sensitivity,
common-phase cancellation, projected marker error versus physical leakage,
and singular-marker ambiguity across all two-qubit Pauli observables.

Files:

- [frame implementation](../compiler_robust_hopf/frames.py)
- [frame tests](../tests/test_frames.py)
- [complex geometry tests](../tests/test_complex_analysis.py)
- [compiler-boundary implementation](../compiler_robust_hopf/compiler_boundaries.py)
- [compiler-boundary tests](../tests/test_compiler_boundaries.py)

## 4. Strict-zero construction

The strict-zero suite checks:

1. $C^2=R_y(\theta)$ and $XCX=C^{-1}$;
2. all four $(h,b)$ sectors;
3. exact restoration of the borrowed logical suffix bit;
4. absence of hidden workspace;
5. every nonfinal addressed depth through $n=8$;
6. complete real frames through $n=8$;
7. inverse frames and phase-dressed complex magnitude frames;
8. the endpoints $n=1$, $d=0$, $d=n-2$, and the final depth.

The resource audit checks, using exact arithmetic,

```math
\sum_{q=2}^{n}\frac{2^q}{q}
\leq6\frac{2^n}{n}
```

and the absorption of the polynomial predicate terms into $O(2^n/n)$.

Files:

- [strict-zero construction](../compiler_robust_hopf/strict_zero_echo.py)
- [operator tests](../tests/test_strict_zero_echo.py)
- [exact-rational resource audit](../compiler_robust_hopf/strict_zero_audit.py)
- [resource-audit tests](../tests/test_strict_zero_audit.py)

## 5. Binary–one-hot prefix decoder

The decoder is tested as a complete reversible permutation, not only on its
intended clean input.  The suite verifies:

- $\lvert x\rangle\lvert0\rangle$ maps to $\lvert0\rangle\lvert e_x\rangle\lvert0\rangle$ and returns under the inverse;
- arbitrary computational-basis contents return after forward and inverse;
- every declared layer has disjoint wire support;
- the exact workspace formula
  ```math
  3\,2^t-2-t;
  ```
- the exact gate and depth formulas;
- the one-hot Givens network equals the complete prefix Hopf frame on the code.

Files:

- [decoder schedule](../compiler_robust_hopf/tree_decoder.py)
- [decoder tests](../tests/test_tree_decoder.py)

## 6. Coherent route–operate–unroute

The router is supplied as an explicit schedule.  The tests cover:

- branch-data, token, copy, and reusable-flag register allocation;
- balanced prefix fanout and exact uncopy;
- disjoint Fredkin layers;
- every clean basis input routed to its prefix-selected branch;
- forward route followed by inverse route on arbitrary complex inputs;
- prefix–suffix-entangled inputs;
- token-controlled action of all subtree frames;
- cleanup of every branch flag before inverse routing;
- equality to
  ```math
  \bigoplus_r W_s^{(r)};
  ```
- equality of the complete routed cut to the direct Hopf frame;
- zero probability outside the clean-workspace subspace.

The explicit schedule is cross-checked against

```math
\text{copy wires}=(2^t-1)(s+1)-t,
```

```math
\text{forward Fredkins}=(2^t-1)(s+1).
```

The simulator iterates over branches for convenience.  The circuit-depth claim
uses the declared parallel schedule: branch data, tokens, flags, and subtree
frames have disjoint physical support.

Files:

- [router and sparse-state simulator](../compiler_robust_hopf/router.py)
- [router operator tests](../tests/test_router.py)
- [tree identities](../compiler_robust_hopf/tree_structure.py)

## 7. Resource theorem

The ledgers use integer or exact-rational checks rather than fitted slopes.  They
cover:

- strict zero workspace;
- the one-clean-flag endpoint;
- the direct-to-routed transition;
- maximal feasible cuts over broad $n,m$ grids;
- copy-pool reuse as branch flags;
- the $s=1$ routed endpoint;
- arbitrarily large workspace;
- matching real-state parameter and light-cone lower bounds.

Representative checked implications are

```math
n^2
=O\left(\frac{2^n}{n+m}\right)
\qquad(1\leq m\lt 4n),
```

and

```math
\frac{2^s}{s}
=O\left(1+\frac{2^n}{n+m}\right)
```

for the maximal routed cut, including the saturated endpoint $`s=1`$.

Files:

- [all-workspace resource selection](../compiler_robust_hopf/unified_compiler.py)
- [resource diagnostics](../compiler_robust_hopf/resource_bounds.py)
- [general resource tests](../tests/test_resource_bounds.py)
- [unified compiler tests](../tests/test_unified_compiler.py)

## 8. Gradient records

The decoder suite compares:

- direct record-wise parity averages;
- dense Walsh transforms;
- the fast Walsh–Hadamard implementation;
- direct phase-stream signed one-hot records.

It verifies the deterministic norm-two record property used by the
coordinatewise concentration statement.

Files:

- [decoders](../compiler_robust_hopf/decoders.py)
- [decoder tests](../tests/test_decoders.py)

## 9. Reproduce the checks

With Python 3.11 or 3.13, install the dependencies from the repository root.

```bash
python -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
```

The [validation instructions](../scripts/README.md#research-validation)
give the focused checks and complete command sequence, including native
examples, resource ledgers and offline provenance.

The [rendering guide](../assets/README.md#rendering-checks) covers diagrams,
Markdown, MathJax, and native MathML; [detailed coverage](reference/VERIFICATION_CATALOGUE.md#rendering-checks)
records its limits. Local previews do not reproduce GitHub's private renderer.

## 10. Evidence boundary

The repository does not use finite experiments to establish asymptotic
optimality.  It also does not test:

- device connectivity or routing overhead;
- a hardware-native gate set;
- a general elementary-gate emitter for the full asymptotic Clifford+T compiler;
- noisy execution or readout mitigation;
- application-specific controlled-observable implementations;
- arbitrary non-Hopf differential frames.

The proof should be assessed in four separate steps:

1. the Hopf operator identities;
2. the logical circuits and workspace cleanup;
3. the imported synthesis bounds and resource sums;
4. the matched QBP output and access conventions.

## 11. Fault-tolerant evidence and approximate QBP

For the [fault-tolerant theorem](FAULT_TOLERANT_COMPILER.md),
`python scripts/verify_fault_tolerant.py` replays the exact Gray-source,
shift-kernel, resource and reflection checks. The [receipt map](../verification/fault_tolerant/README.md#what-the-suites-establish)
lists the fixture ranges and limits. The runner checks scientific fields
and [source hashes](../verification/fault_tolerant/README.md#saved-evidence-and-dependency-closure)
separately, leaving the saved receipts unchanged.

The [approximation bridge](QBP_APPROXIMATION.md) has tests for full-input error,
actual-adjoint transfer, leakage, reference-entangled borrowed inputs, and
bounded estimator bias. These validate the finite examples behind the general
proof, not differentiation of a synthesized family.

The approximation suite also checks the complex phase stream directly,
reflection-term sampling, pathwise finite-weight error, and a two-shot
measurement instrument whose retained dirty state changes the next-shot law.
The last fixture tests the conditional-mean premise of the martingale proof;
it is not a fitted statistical scaling experiment.

---

[← QBP consequence](QBP_CONSEQUENCE.md) · [Complete narrative](../REVIEW.md) · [Source map →](SOURCE_MAP.md)
