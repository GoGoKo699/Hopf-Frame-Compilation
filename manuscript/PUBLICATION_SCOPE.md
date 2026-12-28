# Sublogarithmic T-Depth for Complete Hopf Frames

<a id="sublogarithmic-t-depth-for-quantum-state-preparation-and-hopf-frames"></a>

<a id="publication-scope"></a>

[Paper architecture](README.md) · [Read the argument](../REVIEW.md) · [Verification](../docs/VERIFICATION.md)

## The central claim

[Theorem 2](#theorem-2) compiles prescribed frames in sublogarithmic
native T-depth with both counts worst-case optimal. The
[guarded construction](../research/depth/LOG_STAR_FRAMES.md) gives the fastest
joint guarantee. Restriction to the first column gives [Theorem 1](#theorem-1).
[Theorem 3](#theorem-3) supplies exact queries for the separate
[exact-return construction](#complete-frames-without-initialized-helpers).
The theorem numbers are stable.

## Model and main results

Write $`N=2^n`$ for $`n\ge1`$. Count T and T-dagger gates together as
$`T`$, and elementary H, S and CNOT gates as $`G`$. Native T-depth
$`D_T`$ counts sequential layers of T or T-dagger gates on distinct
wires, allowing arbitrary Clifford circuits between layers. Total circuit
depth is a separate resource. The circuits are measurement-free and
charge sources, table queries and their actual inverses. They require
no resets, postselection or QRAM. Certified classical preprocessing
is outside the quantum gate counts and can be expensive.

Write $`\log^*n`$ for the number of binary logarithms needed to reach
at most one. For exact queries and the exact-return construction use
$`d(n)=2^{C\sqrt{\log_2\log_2(n+4)}}`$ for a sufficiently large absolute
constant $`C`$. Thus $`d(n)=(\log n)^{o(1)}=o(\log n)`$.

<a id="theorem-2"></a>

### Theorem 2. Complete Hopf frames

Let $`W`$ be any prescribed real frame $`W_{\mathbb R}`$ or phase-dressed
complex magnitude frame $`D_\phi W_{\mathbb R}`$. Let $`J_1`$ insert a clean zero.
One circuit $`V`$ uses one clean ancilla and $`b=O(\sqrt N)`$ borrowed
qubits. It satisfies all of the following bounds together.

```math
T=O(\sqrt N),\qquad G+T=O(N/n),\qquad D_T=2^{O(1+\log^* n)}.
```

```math
\|VJ_1-J_1(W\otimes I_b)\|_{\rm op}\le 1/64.
```

The guarantee covers all input superpositions, literal phases, arbitrary
entangled borrowed inputs, clean leakage and joint work return. The
[specified parameters](../docs/HOPF_INTERFACE.md)
fix all marker columns even at singular coordinates. Both gate counts
are worst-case optimal for each family.

**Corollary with zero initialized helpers.** For every fixed integer
$`L\ge6`$, both families admit a circuit on the data and $`b=O_L(\sqrt N)`$
arbitrary borrowed qubits alone, with

```math
\begin{aligned}
\|\widehat W-W\otimes I_b\|_{\rm op}&\lt 2^{-L},\\
T&=O_L(\sqrt N),\\
G+T&=O_L(N/n),\qquad D_T=2^{O_L(1+\log^* n)}.
\end{aligned}
```

The [zero-helper proof](../research/depth/LOG_STAR_FRAMES.md) gives
the one-helper statement at $`L=6`$ by leaving the clean wire untouched.
Both count lower bounds persist under this restriction. The
[earlier joint-return construction](../docs/JOINT_RETURN_FRAMES.md)
uses exact lookup and gives $`O_L(d(n))`$ depth.

<a id="theorem-1"></a>

### Theorem 1. Arbitrary quantum state preparation

**First-column corollary of Theorem 2.**

For every complex $`n`$-qubit pure state $`|\psi\rangle`$, one circuit
$`V`$ uses one clean ancilla and $`b=O(\sqrt N)`$ borrowed qubits with

```math
T=O(\sqrt N),\qquad G+T=O(N/n),\qquad D_T=2^{O(1+\log^* n)}.
```

For every unit vector
$`|\chi\rangle`$ on the borrowed register and any external reference,
with the identity on the reference implicit,

```math
\left\|VJ_1(|0^n\rangle\otimes|\chi\rangle)
      -J_1(|\psi\rangle\otimes|\chi\rangle)\right\|_2\le 1/64.
```

The error includes the return of **all** work. Both gate counts are
worst-case optimal. A [separate construction](../research/depth/CLIFFORD_COUNT_AT_SQUARE_ROOT_WIDTH.md#arbitrary-pure-state-preparation-at-fixed-accuracy)
resynthesizes the Clifford layers of Gosset, Kothari and Wu (GKW).
It attains the same count orders with $`O(\sqrt N)`$ initialized
ancillas returned **exactly** to zero. That result alone gives no
sublogarithmic depth guarantee.

**Deriving Theorem 1.** At each binary split of the amplitudes, choose
the cosine and sine in proportion to the norms of the left and right
amplitude subvectors. A zero parent allows any continuation. Leaf phases
supply the complex arguments, with any phase at zero leaves. This gives
$`W|0^n\rangle=|\psi\rangle`$. Restrict the operator estimate to that
input and tensor with the identity on the reference.

The same restriction applied to the corollary removes the clean qubit
from both sides of the estimate, with the same asymptotic bounds.

Given certified amplitudes, one can avoid deciding exact zeros.
Enumerate a dense set of rational angle and phase tuples. At step $`k`$,
refine the first $`k`$ vector error estimates to accuracy $`2^{-k}`$.
Stop when a first column is certified within $`1/128`$ of the target. Continuity and density guarantee
termination. At $`L=7`$, the [joint compiler](../research/depth/LOG_STAR_FRAMES.md)
spends at most another $`1/128`$ with the same asymptotic bounds.
This choice of completion applies only when preparing a state.

For a direct preparation using no initialized helpers and exact borrowed
return, see [The Cost of Initialization in Quantum State Preparation](https://github.com/GoGoKo699/Borrowed-Qubit-State-Preparation).
Its state guarantee leaves the other columns free.

<a id="theorem-3"></a>

### Theorem 3. Exact coherent Boolean lookup

Every Boolean function $`f`$ on $`n`$ bits has a circuit with no initialized ancillas,
$`T=O(\sqrt N)`$, $`O(\sqrt N)`$ borrowed qubits and $`D_T=O(d(n))`$.
For an arbitrary target bit $`y`$ and work register $`w`$ its action is

```math
|x,y,w\rangle\longmapsto |x,y\oplus f(x),w\rangle.
```

This identity is exact on the full space, including literal phase and
all reference extensions.

**Word lookup used in the proof.** The construction handles every table
of $`M=2^p`$ rows of $`s\ge1`$ bits, with the same exact XOR action on an
arbitrary $`s`$-bit target. For every $`B\ge C_Q(p+2)`$ it uses at most
$`B`$ borrowed helpers, no initialized work and

```math
T=O(\sqrt{Ms}+Ms/B),\qquad G=O(Ms),\qquad
D_T=O(d(p)+Ms/B^2).
```

Here $`C_Q`$ is an absolute constant and a zero-bit address needs only
a constant row of bit flips. Take $`p=n`$, $`s=1`$ and a sufficiently
large $`B=\Theta(\sqrt N)`$ for the Boolean statement. The exact-return compiler
uses the full word bound at several widths.

## Proof of the main results

**Upper bounds.** [Recursive key shifts](../research/depth/SHIFTED_KEY_ROUTING.md)
and [shared-layer fusion](../research/depth/POLYNOMIAL_OVERHEAD_INDICATOR_FUSION.md#fixed-singly-exponential-source-costs-suffice)
supply the indicators for the [bilinear word allocation](../research/depth/PARALLEL_BILINEAR_WORD_QUERY.md#4-an-allocation-at-every-sufficient-dirty-width).
This proves Theorem 3. The [earlier transfer](../research/depth/QUERY_DEPTH_FRAME_TRANSFER.md#1-a-precise-query-hypothesis-and-conditional-theorem)
has an additive doubly logarithmic depth cost.

For the stronger joint bound, the [guarded count](../research/depth/GUARDED_COUNT.md)
is exact on every mask sector, with a data-independent failure flag.
In the [four-pass conversion](../research/depth/LOG_STAR_FRAMES.md#four-pass)
the matching row has two failure projectors $`P,Q`$. The phase error
at an active character is exactly $`2\mu\sqrt{2-\mu^2}`$ with
$`\mu=\|PQ\|_{\mathrm{op}}`$ before replacing the shorter shift queries.
The [word construction](../research/depth/LOG_STAR_FRAMES.md#word-lookup)
pays for all recursive calls. Local helper removal, parallel capped
references and the terminal catalogue then give the asserted joint depth.

At physical width $`q=\Theta(\sqrt N)`$,
[Clifford resynthesis](../research/depth/CLIFFORD_COUNT_AT_SQUARE_ROOT_WIDTH.md#claim)
gives $`G=O((q^2+qT)/\log_2(q+2))=O(N/n)`$. It preserves the unitary and
T-count without increasing T-depth. This proves Theorem 2. The
[proof map](../docs/README.md#proof-chapters) traces each step to its construction.

**Optimality of the two counts.** For Theorem 1, specialize the borrowed
input to zero. [GKW, Theorem 4.1](https://arxiv.org/pdf/2411.04790v3)
gives $`T=\Omega(\sqrt N)`$ because joint vector error bounds trace
distance on the system. The [counting argument for total gates](../research/depth/CLIFFORD_COUNT_AT_SQUARE_ROOT_WIDTH.md#arbitrary-pure-state-preparation-at-fixed-accuracy)
still applies with approximate work return. Project a candidate output
onto zero work and normalize its system vector. This can only increase
its absolute overlap with the target, so each successful circuit still
covers at most $`(1/64)^{2(N-1)}`$ of Haar measure. Covering the sphere forces
$`G+T=\Omega(N/n)`$. For Theorem 2,
use the [diagonal reduction](../docs/FAULT_TOLERANT_COMPILER.md#101-the-real-frame-contains-arbitrary-diagonals)
and [sign-frame packing](../research/depth/CLIFFORD_COUNT_AT_SQUARE_ROOT_WIDTH.md#matching-lower-bound-and-implications)
for the two counts. These lower bounds leave the optimal depth order open.

## Complete frames without initialized helpers

For integer precision $`L\ge6`$, budget $`B\ge0`$ and no initialized
helpers, every phase-dressed frame $`F`$ admits a circuit
$`U\otimes I_b`$ with $`b\le B`$ and $`\|U-F\|_{\rm op}\lt 2^{-L}`$
exactly when $`n+\min\{B,3\}\ge L+2`$. The [determinant
argument](../docs/ZERO_CLEAN_FRAMES.md#4-why-three-borrowed-wires-are-enough-for-the-phase)
also gives the error infimum for each frame on at least four qubits.

In that range both families have the following simultaneous bounds with
$`q=n+B`$ and $`W=\min\{q,\sqrt{NL}\}`$.

```math
\begin{aligned}
T&=O(NL/W),\qquad G+T=O(NL/\log_2(W+2)),\\
D_T&=O(NL/q^2+n(L+\log_2(n+2)+d(n))).
\end{aligned}
```

The [layerwise construction](../docs/ZERO_CLEAN_FRAMES.md) has optimal
worst-case counts at every feasible budget, and optimal depth whenever
$`NL/q^2=\Omega(n(L+\log(n+2)+d(n)))`$. Its finite input and
classical time bounds apply only to that construction. The [joint approximation](../research/depth/LOG_STAR_FRAMES.md)
allows small work error and has no such threshold.

**Fixed precision with exact work return.** For fixed $`L`$ put
$`w=\min\{n+B,\sqrt N\}`$. The [logical-clock construction](../research/depth/EXACT_WORK_TRANSFER.md)
gives $`\widehat W=U\otimes I_b`$ literally, $`b\le B`$ and
$`\|U-F\|_{\mathrm{op}}\lt 2^{-L}`$, with

```math
\begin{aligned}
 T&=O_L(N/w),\qquad G+T=O_L(N/\log_2(w+2)),\\
 D_T&=O_L(N/w^2+d(n)).
\end{aligned}
```

It covers every real frame at every budget and the phase-dressed family
in the same sharp range. The proof requires exact word queries and
factorization on both initial values of the temporary flag. The
joint bound alone does not imply that identity.

<a id="four-principal-results"></a>

## Supporting results

Results A–D give exact-model and variable-precision comparisons for the
appendices. They use different circuits. In particular, D records the
all-precision R79 schedule. The fixed-accuracy depth in Theorem 2
uses the guarded lookup and the local transfer above.

Write $`N=2^n`$, $`n\ge1`$. The exact model uses arbitrary one-qubit gates
and CNOTs with all-to-all connectivity. Its workspace budget is $`m`$ clean
qubits. The coherent Clifford+T model uses $`a`$ clean and $`b`$ dirty
qubits, $`q=n+a+b`$, and

```math
0\lt \eta\le1/64,\qquad
L=\max\{6,\lceil\log_2(1/\eta)\rceil\},\qquad
h=1+\lceil\log_2(L+n+2)\rceil.
```

All four results apply to both real and phase-dressed complex magnitude
frames. Upper bounds hold for every prescribed parameter tuple.
Matching lower bounds concern the worst case within each family.
Finite-precision synthesis assumes certified evaluation of the angles and phases.
$`T^\star`$ denotes the worst-case minimum T-count within each family.

| Result | Guarantee | Workspace |
|---|---|---|
| [A. Exact compilation](../docs/COMPILER_THEOREM.md) | Size $`\Theta(N)`$, depth $`\Theta(n+N/(n+m))`$ and CNOT count $`\Theta(N)`$ for $`n\ge2`$ (zero for $`n=1`$) | Every integer $`m\ge0`$, exact return |
| [B. Sufficient clean work](../docs/FAULT_TOLERANT_COMPILER.md) | $`T^\star=\Theta(\sqrt{NL}+L+NL/q)`$ with $`G=O(NL)`$ | $`a\ge C(n+h)`$ for a sufficiently large absolute $`C`$ |
| [**C. Optimal one-clean count**](#result-c-the-one-clean-count-theorem) | Base and banked bounds below | $`a=1`$, family-specific dirty reservation |
| [D. Simultaneous count and depth](#result-d-all-precision-count-and-depth) | Optimal T-count with an all-precision T-depth bound | $`a=1`$, seventeen times the base reservation or more |

For A, even with arbitrary one-qubit gates free, a circuit with $`K`$
CNOTs has at most $`n+4K`$ relevant one-qubit slots after removing
inactive clean ancillas. This gives the separate CNOT lower bound.
B includes allocations without dirty qubits.

### Result C: the one-clean count theorem

For every $`n\ge1`$ and integer $`L\ge6`$, the
[one-clean theorem](../research/endpoint/GROWING_SOURCE_COMPILER.md#11-precision-uniform-one-clean-count)
compiles both frame families with full-input error at most $`2^{-L}`$,
hence at most $`\eta`$ under the convention above. Define B by

| Family | Base dirty reservation B |
|---|---|
| Complete real frame | $`L+n+7`$ |
| Phase-dressed complex magnitude frame | $`L+n+8`$ |

With universal constants, the upper bound is

```math
a=1,\qquad b\ge B,\qquad T=O(N+L),\qquad G=O(NL).
```

At **exactly** $`b=B`$ and $`L\ge\max\{6,n\}`$, the worst-case
count matches: $`T^\star=\Theta(N+L)`$. The physical width is
$`q=L+2n+8`$ or $`q=L+2n+9`$, so $`q=\Theta(L)`$ and the
retained lower bound $`\Omega(L+NL/q)`$ gives $`\Omega(N+L)`$.
This base-width optimality statement does not extend to $`L\lt n`$.

At every $`b\ge2B`$, the [banked construction](../research/endpoint/GROWING_SOURCE_COMPILER.md#12-optimal-banked-count-frontier)
attains the complete worst-case count frontier:

```math
a=1,\qquad
T^\star=\Theta\!\left(\sqrt{NL}+L+\frac{NL}{b}\right),
\qquad G=O(NL).
```

Here $`q=n+1+b=\Theta(b)`$, so the existing family lower bound
matches throughout this banked range. No matching transition is asserted
at every intermediate allocation $`B\lt b\lt2B`$.

The upper circuit charges growing sources, exact dirty queries, coarse
interlayers, actual inverses, and all workspace return. Conjugate-signal
recovery retains the genuine initialized anchor. The layerwise baseline
covers low precision and bounded n, including $`n=1,2`$. Literal leaf
phases compose with the real frame at error $`2^{-L-1}`$ per factor,
reusing the sole clean flag and dirty pool. This compiles
$`D_\phi W_{\mathbb R}`$. It is not arbitrary complex-unitary synthesis.
The theorem supplies no new T-depth guarantee.

<a id="result-d-the-current-countdepth-tradeoff"></a>

### Result D. All-precision count and depth

The [uniform subtree-depth theorem](../research/depth/UNIFORM_SUBTREE_DEPTH.md), R79,
applies to both families for every $`n\ge1`$, integer $`L\ge6`$,
and one clean flag. Use the [base reservation](#result-c-the-one-clean-count-theorem)
$`B_D=B`$ for each family and take $`b\ge17B_D`$.

With $`\ell=\log_2(n+2)`$ and $`\lambda=\log_2(n+L+2)`$, put

```math
F(n,L)=\min\{nL,(L+\ell)\lambda\}.
```

One complete circuit for either target satisfies, with absolute constants,

```math
T=O\!\left(\sqrt{NL}+L+\frac{NL}{b}\right),\qquad G=O(NL),
```

```math
D_T=O\!\left(\frac{NL}{b^2}+F(n,L)\right).
```

Its full initialized-isometry error is at most $`2^{-L}`$. The T-count
is worst-case optimal at every eligible width. Count and depth match
simultaneously throughout every nonempty interval

```math
17B_D\le b\le\sqrt{NL/F(n,L)},
\qquad T^\star=\Theta(NL/b),\quad D_T^\star=\Theta(NL/b^2).
```

For $`L>N/n^2`$, the one-clean high-precision branch gives the
stronger $`D_T=O(NL/b^2+L)`$ with the same count and Clifford
bounds. For $`L=\Theta(\log n)`$ and sufficient $`b=\Theta(\sqrt{NL})`$,
R79 gives $`O(\log^2 n)`$ depth at inverse-polynomial error in $`n`$.
The [proof dependencies](../docs/README.md#d-simultaneous-frame-t-count-and-t-depth)
include the one-clean terminal and a separately scheduled literal diagonal.
The real frame and diagonal share the flag and dirty pool at precision $`L+1`$.
The [common error contract](#the-common-error-contract) includes earlier leakage.

## A compiler capability beyond Hopf frames

The one-clean mechanism also compiles **every literal diagonal and every
complete one-target U(2) multiplexor**.

For a multiplexor with $`k\ge1`$ address qubits, one target, and $`M=2^k`$
arbitrary U(2) blocks, the [proof](../docs/ONE_CLEAN_COMPILER.md#7-literal-diagonals-and-complete-one-target-multiplexors)
gives

```math
a=1,\quad b\ge2(L+k+9),\qquad
T^\star_{\mathrm{mux}}
=\Theta\!\left(\sqrt{ML}+L+\frac{ML}{k+2+b}\right),
\qquad G=O(ML).
```

The unbanked construction gives $`O(M+L)`$ T gates at $`b\ge L+k+9`$.
Four addressed Euler factors reuse the same flag and dirty pool. Certified
approximate coordinates avoid singular inversion assumptions and preserve
literal phases and complete-input error. Their separate classical computation
has no universal efficiency guarantee for arbitrary evaluators. Upper bounds
also cover $`k=0`$; the matching claim uses $`k\ge1`$.

The two-clean multiplexor has base reservation $`L+k+7`$ and matching
banked count from twice that reservation. For a **literal diagonal** on
$`k\ge1`$ wires, the [one-clean construction](../docs/ONE_CLEAN_COMPILER.md#7-literal-diagonals-and-complete-one-target-multiplexors)
uses $`B_{\rm diag}=L+k+7`$ and the [two-clean construction](../docs/OPERATOR_SOURCE_COMPILER.md#8-literal-diagonal-unitaries-and-phase-dressed-frames)
uses $`B_{\rm diag}=k+1+\lceil(L+4)/2\rceil`$. At error $`2^{-L}`$,
both give $`T=O(M+L)`$ for $`b\ge B_{\rm diag}`$ and the optimal
$`T^\star=\Theta(\sqrt{ML}+L+ML/b)`$ for $`b\ge2B_{\rm diag}`$,
with $`G=O(ML)`$ throughout.

The [literal-diagonal depth lemma](../research/depth/COMPLEX_FRAME_DEPTH.md)
also gives $`D_T=O(ML/b^2+L+\log_2(k+2))`$ on the same optimal-count
circuit when $`k\ge1`$, $`a=2`$, and $`b\ge17(L+k+7)`$. This
additional depth guarantee has its own sufficient width; it does not change
the smaller count-only reservations above.

<a id="corollaries-that-stay-in-the-paper"></a>

## Additional applications and appendix comparisons

| Corollary | Statement and placement |
|---|---|
| Zero-clean real-frame baseline | The [signal-symmetry corollary](../docs/ONE_CLEAN_COMPILER.md#9-a-borrowed-signal-suffices-for-real-rotations) gives $`T=O(N+nL)`$, $`G=O(NL)`$, with $`a=0`$ and $`b\ge L+n+7`$. Its layerwise circuit borrows the signal qubit and includes its return error. This does not extend the grouped or literal-phase constructions to zero clean qubits. |
| Smaller clean/dirty allocations | For every $`a,b\ge0`$, the real-frame [borrowed-workspace compiler](../docs/BORROWED_WORKSPACE_COMPILER.md) gives $`T=O(NL/q+L\sqrt N)`$ and $`G=O(NL)`$. Its matching splice requires $`h+b\le c\sqrt N`$ for fixed $`c>0`$. Retain as an appendix comparison at allocations outside C's dirty reservation. |
| [Fixed-parameter QBP robustness](../docs/QBP_APPROXIMATION.md) | [Exact substitution](../docs/QBP_CONSEQUENCE.md) preserves the global record. Magnitude bias is at most $`4\lvert a_j\rvert(\eta+\eta_O)`$; the separate phase-vector bias is at most $`4(\eta+\eta_O)`$. The full complex gradient, reflection-sum observables, rounded classical weights, and correlated dirty-bank reuse have explicit error and cost budgets. |

[Alternative allocations and fallback circuits](../docs/README.md#supporting-results-ad-and-applications)
have their own workspace requirements. Leaf-phase derivatives use a
separate measurement stream outside the magnitude frame.

## The common error contract

Let $`J_a`$ append the initialized clean work. The finite-precision target is

```math
\|VJ_a-J_a(W\otimes I_b)\|_{\rm op}\le\eta.
```

This includes all system inputs, arbitrary dirty inputs and their external
references, and leakage outside the clean-work subspace. Literal phases are
retained. No measurements, resets, postselection, QRAM, free target-frame
oracle, or supplied precision source is used. Coherent queries and actual
inverse calls are charged.

The sufficient-clean compiler returns dirty work exactly. In the two-clean
baseline, lookup banks, selectors and suffix controls return exactly,
while the operator core returns approximately. The same norm covers
one-clean core disturbance and, in the [conditional-suffix refinement](../docs/CONDITIONAL_SUFFIX_COMPILER.md),
final error in the logical suffix and clean predicate despite exact return
by intermediate table and selector subroutines.

The [frame-safe proof](../docs/FRAME_SAFE_COMPILATION.md) establishes the
need for the prescribed completion for the fixed inverse-frame decoder at
regular points, up to common phase, with stated singular exceptions.
QBP concerns simultaneous absolute accuracy of the raw coordinate gradient
at a fixed ideal parameter tuple. It assumes phase-calibrated controlled
access to the specified Hermitian-unitary observable. The matched-program
comparison separately charges quantum executions, per-execution circuit
cost, and classical output. It neither differentiates a discretely synthesized
gate word nor proves optimality among all gradient algorithms or an
end-to-end application advantage.

<a id="two-unresolved-resource-questions"></a>
<a id="endpoint-research-and-the-remaining-depth-question"></a>

<a id="selected-endpoint-count-claim-and-the-remaining-depth-question"></a>

<a id="selected-two-clean-count-theorem-and-the-remaining-depth-question"></a>

<a id="selected-one-clean-count-frontier-and-the-remaining-depth-question"></a>

## Distinct endpoint and remaining depth question

The [earlier two-clean theorem](../research/endpoint/GROWING_SOURCE_COMPILER.md#10-precision-uniform-two-clean-count)
retains its independent proof. At $`L=N`$, its
[sharper complex-magnitude endpoint](../research/endpoint/GROWING_SOURCE_COMPILER.md#9-complex-magnitude-endpoint)
saves one dirty qubit relative to the uniform complex reservation:

```math
a=2,\qquad b=N+n+7,\qquad L=N,\qquad n\ge3,
\qquad
2N-1\le T^\star\le O(N),\qquad T^\star=\Theta(N).
```

The [root-angle precision witness](../docs/FAULT_TOLERANT_COMPILER.md#103-an-explicit-width-independent-precision-witness)
proves this lower bound at arbitrary workspace width under the literal-phase
contract. Zero leaf phases include this witness in the complex magnitude
family. Result C also gives linear count for real frames at this allocation.

At fixed accuracy and square-root width, [R78](../research/depth/SUBTREE_PROJECTOR_DECODER.md)
gives $`O_\eta(\log^2(n+2))`$ depth and [R96](../research/depth/ALL_PRECISION_LINEAR_DEPTH.md)
gives $`O_\eta(\log(n+2))`$. Theorem 2 improves both bounds. At error
$`1/64`$ and one clean input, the [paired real-block proof](../research/depth/REAL_PAIRED_LIFT_REJECTION.md)
gives a seven-layer worst-case floor for both frame families at arbitrary
finite width and gate counts for sufficiently large $`n`$. The optimal
asymptotic T-depth remains an [open problem](../docs/OPEN_PROBLEM.md#constant-depth-frontier).

## Contribution and evidence boundaries

The two transfers use guarded or exact signed-clock queries and
Clifford resynthesis. The Hopf geometry and QBP records come from the
earlier Hopf work. UCG synthesis, dirty lookup, Clifford-algebra
loaders, geometric weighting, oblivious amplification, and block-product
compression retain their attribution in the [source map](../docs/SOURCE_MAP.md).

Finite checks test identities, conventions and resource accounting.
They do not prove universal statements, certify priority or supply a
general elementary Clifford+T emitter. Hardware connectivity, physical
noise thresholds, the unrestricted T-depth frontier, optimizer convergence, and practical
end-to-end speedups are outside the selected claims.

<a id="proof-chain-and-manuscript-placement"></a>

## Supporting proofs and manuscript placement

The [appendix plan](README.md#appendices-and-separate-material) separates
[Results A–D and their dependencies](../docs/README.md#supporting-results-ad-and-applications)
from the [changed-decoder supplement](../supplements/state_based_qbp/README.md).
The [depth catalogue](../research/README.md#large-workspace-t-depth)
preserves the [two-clean compressed-column construction](../research/depth/SUBLINEAR_T_DEPTH.md#10-a-precision-uniform-extension-through-linear-precision)
and the earlier precision ranges. The [entry-indexed obstruction](../research/depth/ENTRY_INDEXED_ENCODING_LIMIT.md)
applies only to its stated factorization.

[Related work](../docs/RELATED_WORK.md) · [Verification](../docs/VERIFICATION.md) · [Internal proof audit](../docs/CORE_CLAIM_AUDIT.md)
