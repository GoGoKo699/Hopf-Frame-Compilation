# Related work and contribution boundary

[← Source map](SOURCE_MAP.md) · [Complete narrative](../REVIEW.md) · [Landing page →](../README.md)

The paper asks how few sequential T layers suffice for a complete
prescribed frame at optimal gate counts. [Theorem 2](../manuscript/PUBLICATION_SCOPE.md#theorem-2)
uses [guarded counting](../research/depth/GUARDED_COUNT.md) for its fastest joint bound. Restricting
the frame to its first column yields Theorem 1.

[Gosset, Kothari and Wu](https://arxiv.org/pdf/2411.04790v3) give the
optimal T-count for arbitrary states. Their Theorem 4.1 supplies the
T-count lower bound used here. The earlier exact-query route combines
[signed-clock queries](../research/depth/SIGNED_CLOCK_ALIGNMENT.md),
[recursive routing](../research/depth/SHIFTED_KEY_ROUTING.md) and
[frame synthesis](../research/depth/QUERY_DEPTH_FRAME_TRANSFER.md).
[Clifford resynthesis](../research/depth/CLIFFORD_COUNT_AT_SQUARE_ROOT_WIDTH.md)
preserves the depth bound and brings the total count to optimal order.
Applying the same rewrite to the earlier state-preparation circuit
separately answers its authors' simultaneous-count question with exact
ancilla reset. The two constructions have different workspace guarantees.

[Høyer and Špalek](https://arxiv.org/abs/quant-ph/0208043) give
log-star depth for exact-weight tests with unbounded fan-out.
[Takahashi and Tani](https://arxiv.org/abs/1608.07020) use uninitialized
work alongside logarithmically many initialized auxiliaries for symmetric
functions. The [four-pass transfer](../research/depth/LOG_STAR_FRAMES.md)
addresses a different combination of requirements. The entire prescribed
operator is approximated with no clean ancillas, native T layers and
simultaneous count bounds. [Exact work return](../research/depth/EXACT_WORK_TRANSFER.md)
uses a separate depth estimate.

The sections below trace the ingredients and supporting Results A–D.
No priority claim follows from a bounded literature search. The
[source catalogue](reference/SOURCE_CATALOGUE.md#extended-lineage-for-the-core-and-its-supporting-constructions)
retains the detailed comparisons, precise locators, and bibliography.
[Research comparisons](../research/RELATED_WORK.md) and the
[state-based QBP supplement](../supplements/state_based_qbp/RELATED_WORK.md)
have separate reading routes and claim boundaries.

## Shared lookup and state preparation

Ruge Lin, [The Cost of Initialization in Quantum State Preparation](https://github.com/GoGoKo699/Borrowed-Qubit-State-Preparation),
develops a direct construction for a single vector. The output wires
start at zero, and the circuit can choose the remaining columns.
The paper obtains exact borrowed return and determines both optimal
gate counts across workspace and precision. Initialization can reduce
T-depth even at [fixed error](https://github.com/GoGoKo699/Borrowed-Qubit-State-Preparation/blob/main/paper/02-results.md#28-initialization-at-fixed-accuracy).
At $`1/64`$, typical homogeneous cubic phase states take one T layer
with initialized helpers and four with borrowed helpers alone. Under
shared near-minimal Hadamard and T budgets, borrowed depth grows linearly in $`n`$. These
target-specific bounds leave open whether constant T-depth suffices
for every state at the general worst-case counts and square-root width.

The two proofs share signed-clock extraction, alignment and recursive
routing. The [companion provenance map](https://github.com/GoGoKo699/Borrowed-Qubit-State-Preparation/blob/2ce466285f4e5f46c69b4c006c77a3fa5997fba4/PROVENANCE.md)
traces them to [Hopf v1.1.0](https://github.com/GoGoKo699/Hopf-Frame-Compilation/tree/v1.1.0).
In the other direction, the [zero-clean frame theorem](ZERO_CLEAN_FRAMES.md)
uses the companion paper's scalar and word queries, rotation synthesis,
classical scheduling and counting records. The suffix controls and phase correction enforce the
prescribed action on all columns. The original proof of Theorem 2 is
independent of the companion paper.

## 1. Exact state preparation and the target frontier

P. Yuan and S. Zhang, *Quantum* **7**, 956 (2023), give the active exact
compiler toolkit and all-workspace state-preparation frontier:

```math
S=\Theta(2^n),\qquad
D=\Theta\!\left(n+\frac{2^n}{n+m}\right).
```

The published `arXiv:2202.11302v2` statements were also checked in v3.
Their Theorem 2, Lemma 5, Lemma 6, and Lemma 9 supply the comparison
frontier, ancilla-free multi-controlled X, complete UCG synthesis, and
coherent copy–uncopy. X. Sun, G. Tian, S. Yang, P. Yuan, and S. Zhang's
earlier time–space result is the historical predecessor.

These state-preparation tools can be adapted after the Hopf completion
is factored into addressed complete-operator layers. Preserving designated
marker columns is the additional obligation; preparing the correct state
alone does not meet it.

## 2. Uniformly controlled gates and the Möttönen route

Möttönen and coauthors developed uniformly controlled rotations, and
Bergholm and coauthors the general UCG language. The inherited one-clean
Hopf compiler computes a common zero-suffix flag and applies a prefix/flag
multiplexor. At zero workspace, padding one full-width UCG with identity
blocks leaves a generally dense Walsh/Gray-code angle table. The local
borrowed-suffix factorization instead retains two narrow half-angle UCGs
per addressed depth.

## 3. Borrowed workspace and controlled-unitary roots

Barenco and coauthors' controlled-unitary roots, later borrowed-wire
constructions, and conditional-clean/toggle-detection methods supply the
established cancellation context. Khattar–Gidney organize conditional work
and dirty-helper predicates. The local strict-zero echo uses
$C_p^2=R_y(\theta_p)$ and $XC_pX=C_p^{-1}$.

### Narrow strict-zero contribution

One original logical suffix bit carries a predicate temporarily. The target
operation depends on its original value, and the complete word restores it
on arbitrary entangled inputs. Two total-width-$`(d+2)`$ UCGs and linear
predicate toggles realize one addressed depth. Summing this construction
proves the strict-zero complete-frame frontier; borrowed wires, UCGs, and
conjugation identities themselves are inherited.

## 4. Sparse and restricted multiplexors

Xu and coauthors study restricted UCG structures and savings from limited
control participation. The Hopf specialization has one long zero-suffix
predicate shared by all prefix-selected rotations. Factoring that predicate
reduces physical UCG width; logical sparsity alone does not prune the
full-width rotation table. The [catalogue comparison](reference/SOURCE_CATALOGUE.md#4-sparse-and-restricted-multiplexors)
retains the primary reference and its distinct scope.

## 5. Coherent routing and workspace parallelism

The Hopf tail is an exact direct sum of subtree frames. Standard CNOT
fanout, Fredkin routing, controlled operations, and uncomputation realize
that sum. The local contributions are the tree-cut identity, register
layout, route–operate–unroute schedule, and common workspace envelope
for prefix and tail. The [explicit router](../compiler_robust_hopf/router.py)
is checked on complex prefix–suffix-entangled inputs.

## 6. Hopf coordinates and inverse-frame gradients

The first Hopf work supplies the balanced chart, inverse map, metric, and
coordinate directions. Hopf-QBP supplies the addressed state-and-marker
frame, shared magnitude record, separate phase stream, and checkpoint
interface. The compiler preserves these prescribed columns:

```math
W_{\mathbb R}|0^n\rangle=|\psi\rangle,\qquad
W_{\mathbb R}|\lambda(j)\rangle=|e_j\rangle.
```

The oriented incoming amplitude obeys
$\partial_{\theta_j}|\psi\rangle=a_j|e_j\rangle$ and $g_{j,j}=a_j^2$.
Canonical amplitudes are nonnegative; singular raw derivatives vanish
while marker continuations remain selected by the full parameter tuple.
The complex magnitude frame is $D_{\mathrm{ph}}W_{\mathbb R}$, with a
separate leaf-phase gradient stream.

## 7. Comparison by mathematical role

| Result | Established ingredients | Additional construction here |
|---|---|---|
| A: exact frame | State-preparation UCGs, borrowed-wire cancellation, reversible routing, Hopf geometry | Prescribed columns, strict-zero echo, tree cut and routed all-workspace schedule |
| B: sufficient-clean T count | Geometric bit sources, dirty lookup, compression, LCU/amplification, counting and diagonal lower bounds | Complete residual representation and shared-source composition, uniformly in precision |
| C: one-clean count frontier | Full-space loaders, Clifford overlap algebra, exact dirty word-bank queries, standard amplification, and existing width-sensitive lower bounds | Native one-clean source, growing precision sources, whole-source conjugate lift, retained-anchor recovery, summed native charges, and uniform regime composition |
| D: count and T-depth | Returned dirty indicators, controlled Clifford circuits, phase synthesis, arithmetic, phase-reference reuse | Charged source reuse, complete-input queries, rectangular width allocation, native one-clean schedules, protected terminal work, literal phase composition, and fixed-accuracy spectral-label erasure |
| Endpoint count | Dirty scalar and diagonal synthesis, disjoint-block/state interfaces, literal amplification | Growing precision sources, sealed rejection modes, compensated recovery and summable native charges; same-workspace phase dressing |
| Precision-uniform two-clean count | The same native interfaces and the existing layerwise baseline | Separate logical mode and source-precision scales, uniform high-precision block/state interfaces, and low-precision/bounded-dimension splicing |

## 8. Contribution at theorem level

The [supporting statements](../manuscript/PUBLICATION_SCOPE.md#supporting-results) give Results
A–D with their full reservations. A matches exact size and depth at every
clean budget. B matches the precision-uniform T-count frontier with
sufficient clean work, including small dirty budgets. D gives simultaneous
count and T-depth bounds for real and phase-dressed complex magnitude frames,
at distinct dirty reservations, and matches both on explicit ranges.

For every $`n\ge1`$ and integer $`L\ge6`$, C gives $`T=O(N+L)`$
and $`G=O(NL)`$ at error $`2^{-L}`$, with fixed $`a=1`$ and base dirty reservation
$`B=L+n+7`$ for real frames or $`B=L+n+8`$ for complex magnitude
frames. Its [banked theorem](../research/endpoint/GROWING_SOURCE_COMPILER.md#12-optimal-banked-count-frontier)
matches $`T^\star=\Theta(\sqrt{NL}+L+NL/b)`$ at $`b\ge2B`$.
At exactly $`b=B`$, $`\Theta(N+L)`$ is matching when
$`L\ge\max\{6,n\}`$. These are specializations of the retained
counting and diagonal lower bounds, not a new lower-bound method.

The [growing-source construction](../research/endpoint/GROWING_SOURCE_COMPILER.md#11-precision-uniform-one-clean-count)
separates source precision from logical mode capacity and lifts whole
sources into conjugate sectors while retaining the initialized anchor.
Its high-precision banked interfaces meet the layerwise one-clean baseline
at $`L=N/n^2`$; the bounded dimensions use that same baseline.
The source, query and amplification premises retain their original
attribution. The [two-clean endpoint](../research/endpoint/GROWING_SOURCE_COMPILER.md#9-complex-magnitude-endpoint)
has the distinct complex reservation $`b=N+n+7`$ at $`L=N`$.
Neither C nor these supporting corollaries supplies a new T-depth or
general native-emitter guarantee.

The [frame-safety proof](FRAME_SAFE_COMPILATION.md) and two-qubit
counterexample explain why the completion matters. The
[QBP consequence](QBP_CONSEQUENCE.md) transfers the compiler result under
matched program, observable-access, and raw-gradient output conventions.
It neither proves a general gradient-query optimum nor differentiates a
discretely synthesized gate word.

## 9. Fault-tolerant lineage and the precision register

Gosset–Kothari–Wu (GKW), Theorems 1.1–1.2 and 4.1–4.2, supply optimal
unrestricted state/diagonal T-count benchmarks and ancilla-independent
lower bounds. Appendix B treats complete one-qubit multiplexors and
geometric error allocation. The local frame reduction uses the diagonal
subfamily; state preparation by itself leaves the completion unspecified.

Low–Kliuchnikov–Schaeffer (LKS), Section 2 and Appendix C, supply exact
dirty-bank lookup, reversible selection, and dirty indicators; Section 5
supplies finite-width circuit counting. Their bank identity extends to
reference-entangled inputs by linearity. The dirty banks do not turn an
arbitrary dirty output word into an initialized instruction register.

Bausch's Eqs. (4), (6), and Section 2.3.3 supply geometric precision weights,
an address-and-digit oracle, and a capped source. Its exact preparation
uses unary temporary work before binary conversion. The compact local
Gray construction proves the simultaneous linear T-count/logarithmic
peak-clean-width guarantee with ordinary binary labels and returned work.
Neither geometric sampling nor general dirty lookup is claimed as new.

## 10. What the full-frame T theorem adds

The [sufficient-clean construction](FAULT_TOLERANT_COMPILER.md) retains a
shared source across complete residual corrections and applies one final
amplification. Failure-history compression is inherited from Low–Wiebe,
Lemma 13, in the form explained by Fang–Lin–Tong, Lemma 3 and Appendix D.
LCU and normalization-two amplification follow Berry and coauthors.
The new specialization is the residual representation and charged frame
schedule, with complete initialized-isometry error.

This gives $\Theta(\sqrt{NL}+L+NL/(n+a+b))$ T count under its sufficient
clean reservation, with exact dirty return and $O(NL)$ Clifford cost.
The simpler direct sampler already matches this in some polynomial-
precision regimes. Shared-source composition removes its repeated $nL$
precision charge uniformly; those easier regimes are not a separate gain
attributed to the composition.

## 11. Operator sources and the one-clean refinement

Kerenidis–Prakash's full-space anticommuting loaders, the overlap algebra
also used by Chee and coauthors, and Bravyi's paired-Majorana representation
supply the source algebra. LKS supplies dirty lookup; Berry and coauthors
supply the oblivious amplification setting. The
[two-clean baseline](OPERATOR_SOURCE_COMPILER.md) gives $O(N+nL)$ T count
at $b\ge L+n+7$ by programming full-space operator identities on a dirty
core. Lookup banks and selectors return exactly; core return is approximate
within the joint isometry norm.

### One initialized flag

The [one-clean word](ONE_CLEAN_COMPILER.md) conjugates scalar-source blocks
and routes rejected components through different logical Pauli operators.
Its head-and-two-tail source packs the scalar coefficients into the stated
dirty reservation. Five-call amplification at $\sin(\pi/10)$ specializes
the standard Brassard–Høyer–Mosca–Tapp success law, with a local proof of
literal phase, full-output error, and core return.

[Conditional-suffix grouping](CONDITIONAL_SUFFIX_COMPILER.md) uses logical
suffix work only in its selected sector and streams coarse programs. With
the one-clean refinement it gives $`O(N+L\ell_*(n))`$ T gates at
$b\ge L+n+7$, where $`\ell_*(n)=1+\log_2^*(n+2)`$.
Its final conditional-work return error is included in the norm.
Result C uses the [growing-source construction](../research/endpoint/GROWING_SOURCE_COMPILER.md#11-precision-uniform-one-clean-count)
and the layerwise banked baseline to obtain its stronger counts. The
grouped estimate remains a proved corollary; its exact conditional-work
guards remain local inputs, while the iterated grouping is no longer
needed for C's precision splice.

## 12. Contemporary comparisons and the broader compiler contribution

The retained comparisons distinguish initialization, literal phase,
complete-input error, and precision uniformity. Tan and Yuan–Zhang–Zi treat
generic unitary synthesis with initialized ancillary allocations; the
complete initialized-isometry criterion already occurs there. GKW's
instruction-based diagonal construction and Yamazaki–Akibue's precision
improvements retain initialized precision-length instruction work in their
displayed dirty-assisted constructions. General uncomputation/compression
results keep their original query or dilation hypotheses. These are
different contracts, not missing attribution.

The one-clean construction covers every literal diagonal and complete
one-target U(2) multiplexor, with certified approximate Euler coordinates,
its explicit dirty reservations, and worst-case matching banked T counts.
It preserves literal block phases and joint core-return error. It asserts
neither better leading constants nor efficient general classical coordinate
search. [Detailed comparisons and exact thresholds](reference/SOURCE_CATALOGUE.md#12-contemporary-comparisons-and-the-broader-compiler-contribution)
remain in the catalogue.

For D, Khattar–Gidney's two-dirty logarithmic-depth MCX provides predicates;
LKS-based dirty echoes supply lookup. Established controlled-Clifford,
commuting-selection, phase-synthesis, arithmetic, and phase-reference ideas
are credited individually in F29–F37. The local result composes charged
native source boundaries and complete-input queries with a rectangular
workspace allocation. The all-precision branch has error and resource
constants uniform in precision. The [one-clean theorem](../research/depth/ONE_CLEAN_DEPTH.md),
R72, keeps dirty reservation $`17(L+n+7)`$ for real frames and
$`17(L+n+8)`$ for phase-dressed complex magnitude frames. It
charges native one-clean words, protected terminal flag relocation, the
width/precision splice, and literal diagonal composition on one shared
clean flag. The [real R70](../research/depth/ALL_PRECISION_DEPTH.md) and
[complex R71](../research/depth/COMPLEX_FRAME_DEPTH.md) proofs retain their
two-clean statements.

At fixed accuracy, the [subtree-projector decoder](../research/depth/SUBTREE_PROJECTOR_DECODER.md),
R78, gives $`D_T=O_\eta(N/b^2+\log^2(n+2))`$ for both families
at those one-clean thresholds, retaining optimal count and $`G=O_\eta(N)`$.
Its native subtree reflections and coherent spectral-label erasure use the
existing descendant-state loader and dirty-query interfaces, followed by
the retained one-clean terminal and phase composition. It adds no imported
premise or external priority claim; its constants may depend on accuracy.
The later [precision-uniform extension R79](../research/depth/UNIFORM_SUBTREE_DEPTH.md)
exposes the source's exponential precision costs, absorbs them with a
larger protected suffix, and uses R72's one-clean terminal and fallback
circuits. It gives absolute constants in the improved depth bound at
the same widths and count budgets, with no new imported premise.
These results concern T-depth with
Clifford interlayers. Standalone source
obstructions and radial filters supply no additional premise for these
upper bounds. The [dated development record](../research/RELATED_WORK.md)
retains the narrower intermediate comparisons and later optional studies.

The separate [clean-aware lower bound](../research/depth/CLEAN_AWARE_DEPTH_OBSTRUCTION.md),
R73, excludes arbitrarily accurate compilation with at most three T
layers for every fixed clean budget, even with unbounded dirty width
and arbitrary Clifford interlayers. Its explicit one-clean two-layer
bound applies at $`L\ge8`$. The elementary refinement in
[R74 and its cyclotomic refinement](../research/depth/FOUR_LAYER_LINEAR_PRECISION.md)
also makes the fixed-clean three-layer gap explicit and gives an
$`\Omega_a(L)`$ crossing-rank requirement at four layers.
[R75](../research/depth/FOUR_LAYER_OPERATOR_RIGIDITY.md) uses operator
norm and exact Pauli commutants to require five layers at $`L\ge3`$
with no clean work and arbitrary dirty width. No additional external
premise or literature-priority claim is made. The [literature comparison](../research/RELATED_WORK.md#29-constant-depth-obstructions-with-initialized-work)
attributes the polynomial-limit and stabilizer premises (F43–F44) and
distinguishes existing exact denominator results (F45).

[R76](../research/depth/ONE_CLEAN_MIDPOINT_RIGIDITY.md) extends the
one-clean obstruction to realizations with a Pauli or Hermitian-Clifford
encoded clean observable at a two-layer midpoint, without bounding
middle crossing rank. Its phase-polynomial descent, finite-boundary
argument and compressed-commutant lift reuse the preceding local proofs.
A complementary cyclotomic norm proof excludes finite-projective-order
occupied blocks. These restricted results add no imported premise or
priority claim. The [inner clean-spread extension R77](../research/depth/ONE_CLEAN_INNER_SPREAD.md)
also freezes non-Clifford midpoint conjugations when either two-layer
encoder has bounded inner clean spread, with no new imported premise.
Its explicit gap requires minimum spread $`\Omega(\log\log L)`$ at
error $`2^{-L}`$. The unrestricted one-clean four-layer question remains
open when the spread grows in both encoders.

## References highlighted here

- Exact toolkit: P. Yuan and S. Zhang; historical predecessor: X. Sun and coauthors.
- Controlled operations and UCGs: Barenco; Möttönen; Bergholm; Khattar–Gidney.
- Fault-tolerant count and lookup: Bausch; LKS; GKW.
- Coherent compression and amplification: Low–Wiebe; Fang–Lin–Tong; Berry and coauthors; Brassard and coauthors.
- Full bibliographic entries and precise imported propositions: [source catalogue](reference/SOURCE_CATALOGUE.md#references-highlighted-here).
