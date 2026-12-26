# Sublogarithmic T-Depth for Complete Hopf Frames

<a id="sublogarithmic-t-depth-for-quantum-state-preparation-and-hopf-frames"></a>

<a id="publication-scope"></a>

[Paper architecture](README.md) · [Read the argument](../REVIEW.md) · [Verification](../docs/VERIFICATION.md)

## The central claim

Theorem 2 gives sublogarithmic native T-depth for every prescribed
real or phase-dressed complex magnitude frame, with both gate counts
optimal in the worst case. Its proof uses the word lookup behind
Theorem 3. Theorem 1 follows by restricting the input to one column.
The numbering is stable across editions.

The [fixed-precision corollary](../docs/JOINT_RETURN_FRAMES.md) removes
the initialized helper for both families. The [separate layerwise theorem](#complete-frames-without-initialized-helpers)
determines when every phase-dressed frame admits exact borrowed return.
The same condition suffices for the real family. Necessity for real
frames alone does not follow from the determinant argument.
The [supporting results](#supporting-results) retain the separate exact and
variable-precision guarantees under their original labels A–D.

## Model and main results

Write $`N=2^n`$ for $`n\ge1`$. Count T and T-dagger gates together as
$`T`$, and elementary H, S and CNOT gates as $`G`$. Native T-depth
$`D_T`$ counts sequential layers of T or T-dagger gates on distinct
wires, allowing arbitrary Clifford circuits between layers. Total circuit
depth is a separate resource. The circuits are measurement-free and
charge sources, table queries and their actual inverses. They require
no resets, postselection or QRAM. Certified classical preprocessing
is outside the quantum gate counts and can be expensive.

Use a common nondecreasing depth bound
$`d(n)=2^{C\sqrt{\log_2\log_2(n+4)}}`$ for a sufficiently large absolute
constant $`C`$. Thus $`d(n)=(\log n)^{o(1)}=o(\log n)`$.

<a id="theorem-2"></a>

### Theorem 2. Complete Hopf frames

Let $`W`$ be any prescribed real frame $`W_{\mathbb R}`$ or phase-dressed
complex magnitude frame $`D_\phi W_{\mathbb R}`$. Let $`J_1`$ insert a clean zero.
One circuit $`V`$ uses one clean ancilla and $`b=O(\sqrt N)`$ borrowed
qubits. It satisfies all of the following bounds together.

```math
T=O(\sqrt N),\qquad G+T=O(N/n),\qquad D_T=O(d(n)).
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
G+T&=O_L(N/n),\qquad D_T=O_L(d(n)).
\end{aligned}
```

The [proof](../docs/JOINT_RETURN_FRAMES.md) uses the fixed-precision
one-helper transfer inside two conjugations per stage on trailing data bits.
It adds the leaf phases by modular addition on an arbitrary borrowed word.
Both count lower bounds persist since the one-helper model allows
leaving its helper untouched.

<a id="theorem-1"></a>

### Theorem 1. Arbitrary quantum state preparation

**First-column corollary of Theorem 2.**

For every complex $`n`$-qubit pure state $`|\psi\rangle`$, one circuit
$`V`$ uses one clean ancilla and $`b=O(\sqrt N)`$ borrowed qubits with

```math
T=O(\sqrt N),\qquad G+T=O(N/n),\qquad D_T=O(d(n)).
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
termination. The [fixed-precision transfer](../research/depth/QUERY_DEPTH_FRAME_TRANSFER.md#1-a-precise-query-hypothesis-and-conditional-theorem)
at $`L=7`$ spends at most another $`1/128`$, with the same asymptotic
bounds. This choice of completion applies only when preparing a state.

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
large $`B=\Theta(\sqrt N)`$ for the Boolean statement. Theorem 2
uses the full word bound at several widths.

## Proof of the main results

| Paper sections | Argument and primary sources |
|---|---|
| 1–3 | State the three contracts. Use the [binary splits and marker convention](../docs/HOPF_INTERFACE.md) to deduce Theorem 1 from Theorem 2. |
| 4 | The [query-to-frame reduction](../research/depth/QUERY_DEPTH_FRAME_TRANSFER.md) isolates exact word lookup and removes the logarithmic routing cost through [paired permutations](../research/depth/PAIRED_PERMUTATION_ROUTING.md). |
| 5 | [Relative extraction](../research/depth/RELATIVE_CLOCK_EXTRACTION.md), [window correction](../research/depth/RELATIVE_CLOCK_WINDOWS.md) and [signed-clock alignment](../research/depth/SIGNED_CLOCK_ALIGNMENT.md) let rows compare counters without knowing their origins. [Ternary routing](../research/depth/TERNARY_KEY_ROUTING.md) already gives sublogarithmic depth. |
| 6 | [Recursive key shifts](../research/depth/SHIFTED_KEY_ROUTING.md) sharpen the depth to $`O(d(p))`$. [Shared-layer fusion](../research/depth/POLYNOMIAL_OVERHEAD_INDICATOR_FUSION.md#fixed-singly-exponential-source-costs-suffice) and the [bilinear allocation](../research/depth/PARALLEL_BILINEAR_WORD_QUERY.md#4-an-allocation-at-every-sufficient-dirty-width) give the word bound and Theorem 3. |
| 7 | Apply [R98](../research/depth/QUERY_DEPTH_FRAME_TRANSFER.md#1-a-precise-query-hypothesis-and-conditional-theorem) with $`L=6`$ and sufficiently large $`b=\Theta(\sqrt N)`$ for both families. The exact queries introduce no error. The depth is $`O(N/b^2+d(2n+10)+\log_2\log_2(n+4))=O(d(n))`$. |
| 8 | [Exact Clifford resynthesis](../research/depth/CLIFFORD_COUNT_AT_SQUARE_ROOT_WIDTH.md#claim) at physical width $`q=\Theta(\sqrt N)`$ gives $`G=O((q^2+qT)/\log_2(q+2))=O(N/n)`$. It preserves the unitary and T-count and cannot increase T-depth. This completes Theorem 2. |
| 9 | [Depth bounds](../docs/OPEN_PROBLEM.md) leave constant T-depth open for state preparation and for frame compilation. The seven-layer worst-case lower bound concerns the complete frames with one clean ancilla. |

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
classical time bounds apply only to that construction. The [sublogarithmic
corollary](../docs/JOINT_RETURN_FRAMES.md) allows joint return error and
therefore has no such determinant threshold.

<a id="four-principal-results"></a>

## Supporting results

Results A–D give exact-model and variable-precision comparisons for the
appendices. They use different circuits. In particular, D records the
all-precision R79 schedule. The fixed-accuracy depth in Theorem 2
comes from the exact queries and R98 above.

Write $`N=2^n`$, $`n\ge1`$. The exact model uses arbitrary one-qubit gates
and CNOTs with all-to-all connectivity. Its workspace budget is $`m`$ clean
qubits. The coherent Clifford+T model uses $`a`$ clean and $`b`$ dirty
qubits, $`q=n+a+b`$, and

```math
0\lt \eta\le1/64,\qquad
L=\max\{6,\lceil\log_2(1/\eta)\rceil\},\qquad
h=1+\lceil\log_2(L+n+2)\rceil.
```

Here G counts elementary Clifford gates. Upper bounds hold for every prescribed
parameter tuple. Matching lower bounds are worst-case statements over the
named family, not costs imposed on every individual frame.

Write $`T^\star_{F,\mathbb R}(n,a,b,\eta)`$ and
$`T^\star_{F,\mathbb C,\mathrm{mag}}`$ for worst-case minimum T-count in
the real and complex magnitude families. A displayed $`T^\star`$ applies to
each explicitly named family. Supplied angles/phases admit certified evaluation;
classical coefficient generation and preprocessing are excluded from gate counts.

| Result | Supporting statement | Required scope |
|---|---|---|
| **A. Exact complete-frame compilation** | Total elementary size $`\Theta(N)`$, CNOT count $`\Theta(N)`$ for $`n\ge2`$, and depth $`\Theta(n+N/(n+m))`$ | Every integer $`m\ge0`$; real and phase-dressed complex magnitude frames; workspace returned exactly; CNOT count is zero for $`n=1`$ |
| **B. Matching fault-tolerant frontier** | $`T^\star=\Theta(\sqrt{NL}+L+NL/q)`$, with $`O(NL)`$ Clifford cost for the upper construction | Real frame and, by Corollary 7, the phase-dressed complex magnitude frame; sufficient clean reservation $`a\ge C(n+h)`$ for a sufficiently large fixed $`C`$; literal-phase, complete-input error |
| **C. Optimal one-clean count** | $`T=O(N+L)`$ at the base reservation; matching banked frontier stated below; $`G=O(NL)`$ | Real and phase-dressed complex magnitude frames; $`n\ge1`$, $`L\ge6`$, $`a=1`$; family-specific dirty reservations and full initialized-isometry error |
| **D. Simultaneous T-count and T-depth** | All-precision optimal count and simultaneous depth bounds, including polylogarithmic depth at fixed accuracy and $`L=\Theta(\log n)`$ | Real and phase-dressed complex magnitude frames; $`a=1`$; family-specific dirty thresholds, full initialized-isometry error, and absolute constants in R79 |

Result A includes a separate CNOT lower bound with arbitrary one-qubit gates
free: a circuit with $`K`$ CNOTs has at most $`n+4K`$ relevant one-qubit
slots after removing inactive clean ancillas. No optimal leading constant is
claimed. Result B is precision-uniform under its sufficient clean reservation,
including allocations where no dirty qubits are supplied. Result C uses one
clean qubit and the explicit dirty reservations below. Their workspace-return
promises remain distinct.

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
$`D_\phi W_{\mathbb R}`$; it is not arbitrary complex-unitary synthesis.
The theorem supplies no new T-depth guarantee.

<a id="result-d-the-current-countdepth-tradeoff"></a>

### Result D. All-precision count and depth

The [uniform subtree-depth theorem](../research/depth/UNIFORM_SUBTREE_DEPTH.md), R79,
applies to both families for every $`n\ge1`$, integer $`L\ge6`$,
and one clean flag.
Write $`B_D`$ for the family-specific reservation:

| Target | $`B_D`$ | Required dirty width |
|---|---|---|
| Complete real frame | $`L+n+7`$ | $`b\ge17B_D`$ |
| Phase-dressed complex magnitude frame $`D_\phi W_{\mathbb R}`$ | $`L+n+8`$ | $`b\ge17B_D`$ |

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
bounds. R79 charges the precision-dependent source and predicate costs
of R78's native subtree-projector decoder. The retained
[one-clean baseline, R72](../research/depth/ONE_CLEAN_DEPTH.md), supplies
the protected terminal stream, explicit width and precision splices, and
literal phase composition. The earlier [real](../research/depth/ALL_PRECISION_DEPTH.md)
and [complex](../research/depth/COMPLEX_FRAME_DEPTH.md) two-clean proofs
retain their original statements.

D obeys the common full-input error contract below, with source preparation,
queries, inverses, and conditional work charged. The complex extension
separately proves the literal diagonal's depth schedule, then composes both
factors at precision $`L+1`$ on the same clean flag and dirty pool. It preserves
the high-precision clause and includes earlier leakage without a reset.
T-depth permits arbitrary Clifford interlayers and differs from total circuit
depth. For $`L=\Theta(\log n)`$ and sufficient $`b=\Theta(\sqrt{NL})`$,
R79 gives $`O(\log^2 n)`$ depth with error inverse polynomial in n.
The retained linear-precision construction and fixed-accuracy corollary
are stated below.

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

With two clean flags, the
[packed literal-diagonal compiler](../docs/OPERATOR_SOURCE_COMPILER.md#8-literal-diagonal-unitaries-and-phase-dressed-frames)
has base dirty reservation $`B_{\rm diag}=k+1+\lceil(L+4)/2\rceil`$,
T-count $`O(M+L)`$, and matching banked count at $`b\ge2B_{\rm diag}`$.
The two-clean multiplexor retains its separate base reservation $`L+k+7`$
and matching banked bound at twice that reservation.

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
| Literal diagonal synthesis | For $`\ell\ge6`$, error $`2^{-\ell}`$ and $`T=O(N+\ell)`$ use base dirty reservation $`B=\ell+n+7`$ with one clean flag, or $`B=n+1+\lceil(\ell+4)/2\rceil`$ with two. At $`b\ge2B`$, $`O(\sqrt{N\ell}+\ell+N\ell/b)`$ matches the diagonal lower bound; $`G=O(N\ell)`$. |
| Smaller clean/dirty allocations | For every $`a,b\ge0`$, the real-frame borrowed-workspace compiler gives $`T=O(NL/q+L\sqrt N)`$ and $`G=O(NL)`$. Its matching splice requires $`h+b\le c\sqrt N`$ for fixed $`c>0`$. Retain as an appendix comparison at allocations outside C's dirty reservation. |
| Fixed-parameter QBP robustness | Exact substitution preserves the global record. Magnitude bias is at most $`4\lvert a_j\rvert(\eta+\eta_O)`$; the separate phase-vector bias is at most $`4(\eta+\eta_O)`$. The full complex gradient, reflection-sum observables, rounded classical weights, and correlated dirty-bank reuse have explicit error and cost budgets. |

Earlier [depth-oriented schedules](../docs/T_DEPTH_COMPILER.md) and
[parallel dirty lookup](../docs/PARALLEL_DIRTY_LOOKUP.md) remain proof
dependencies and alternative resource points, including smaller literal
dirty reservations and distinct count/depth allocations. Present their
applicable fallbacks in the appendices; Result D retains its stated
one-clean allocation and literal dirty threshold.

The [operator-source baseline](../docs/OPERATOR_SOURCE_COMPILER.md) retains
its source/digit primitives, dirty queries, amplification, and certified table
generation. The [conditional-suffix construction](../docs/CONDITIONAL_SUFFIX_COMPILER.md)
retains its standalone grouped bounds and the conditional-work interfaces
used by other schedules. Leaf-phase derivatives use a separate measurement
stream; they are not additional columns of the magnitude frame.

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

The sufficient-clean compiler returns its dirty work exactly. In the
baseline two-clean construction, lookup banks, selectors, and suffix-control work
return exactly, while the operator core returns approximately within the
displayed norm. The one-clean construction also includes core disturbance in that norm.
In the conditional-suffix refinement, final return of the
logical suffix scratch and its clean predicate is also approximate within
that norm; intermediate table and selector subroutines return their work
exactly. The paper must preserve these distinctions wherever it states
workspace return.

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
contract; zero leaf phases include it in the complex magnitude family.
Result C also gives linear count for real frames at this dirty allocation;
its complex reservation uses one more dirty qubit. Source-interface
restrictions remain distinct from unrestricted lower bounds.

The earlier [compressed-column special case](../research/depth/SUBLINEAR_T_DEPTH.md#10-a-precision-uniform-extension-through-linear-precision)
retains its proof components; R79 supersedes its resource bound. Its original
statement has absolute constants for some absolute $`c>0`$, every integer
$`6\le L\le cn`$, two external clean flags, and every
$`b\ge17(L+n+7)`$. Define

```math
F_{66}(n,L)=\min\{nL,(\sqrt n+L)\log_2(n+2)\}.
```

The theorem gives

```math
T=O(\sqrt{NL}+NL/b),\qquad G=O(NL),\qquad
D_T=O(NL/b^2+F_{66}(n,L)).
```

These are simultaneous complete-real-frame bounds with full
initialized-isometry error at most $`2^{-L}`$. Count is worst-case
optimal throughout this range. Count and depth match their inherited
lower bounds through $`b\le\sqrt{NL/F_{66}(n,L)}`$, whenever the
interval above the literal lower threshold is nonempty. At sufficient
$`b=\Theta(\sqrt{NL})`$, depth remains sublinear for
$`L=o(n/\log(n+2))`$.

The coherent descendant source uses the Boolean-phase method of
Gosset–Kothari–Wu, exact dirty queries, and a local certifiable selection
rule. [Shared-gradient recovery](../research/depth/SHARED_GRADIENT_RECOVERY.md)
charges one native phase-source preparation and actual return across
early recovery, including its arithmetic and coefficient tables.
The [shared binary terminal compiler](../research/depth/SHARED_BINARY_TERMINAL.md)
uses a separate capped geometric source, retained failure history, and
one recovery for the terminal stream. A protected logarithmic bank holds
its conditional work; only logarithmically many capped bottom layers
remain. Its full ledger gives the stated precision dependence without
changing the count or Clifford budgets. Classical preprocessing terminates,
with no efficiency claim.

For every fixed $`0\lt\eta\le1/64`$, the
[subtree-projector decoder](../research/depth/SUBTREE_PROJECTOR_DECODER.md), R78,
gives both complete-frame families a one-clean circuit for every $`n\ge1`$,
at $`b\ge17(L+n+7)`$ for real frames and $`b\ge17(L+n+8)`$ for
phase-dressed complex magnitude frames, with
$`T=O_\eta(\sqrt N+N/b)`$, $`G=O_\eta(N)`$, and

```math
D_T=O_\eta(N/b^2+\log_2^2(n+2)).
```

Its full initialized-isometry error is at most eta. Count remains worst-case
optimal at every eligible width; count and depth match through
$`b\le\sqrt N/\log_2(n+2)`$ whenever the interval above the literal
threshold is nonempty. Native subtree reflections and coherent label erasure
replace the early amplitude-amplification recovery, with the one-clean tail,
width splice, and literal phase composition charged. Constants may depend
on the fixed accuracy in R78; R79 now recovers this corollary from its
absolute all-precision bound.
At sufficient square-root width, this R78 corollary has depth
$`O_\eta(\log^2(n+2))`$; the [R96 upper bound](../research/depth/ALL_PRECISION_LINEAR_DEPTH.md)
is $`O_\eta(\log(n+2))`$. At error $`1/64`$ with one clean input,
the [paired real-block proof](../research/depth/REAL_PAIRED_LIFT_REJECTION.md)
gives a seven-layer worst-case floor for both real and phase-dressed frames,
at arbitrary finite width and counts for sufficiently large n. The same
square-root T and dirty allocation attains the sharp worst-case elementary
Clifford count $`\Theta(N/n)`$ by [exact resynthesis](../research/depth/CLIFFORD_COUNT_AT_SQUARE_ROOT_WIDTH.md).
Theorem 2 improves the R96 depth at fixed accuracy while preserving these
counts. Optimal asymptotic T-depth remains an open problem.

The separate
[entry-indexed normalization bound](../research/depth/ENTRY_INDEXED_ENCODING_LIMIT.md)
is restricted to its overlap architecture and is not an
unrestricted native-depth lower bound.

The [research catalogue](../research/README.md) preserves the endpoint
dependencies and earlier linear-count native compilers for disjoint SU
blocks with a linear squared-dimension budget,
regular and specified scale-separated forests, and computational forests
with certified sub-binary degree-window growth, or bounded exceptional path
depth over a cheap or fixed-ratio base family. Canonical-star, scalar-source,
and diagonal-stage theorems retain
their explicit representation hypotheses. These supporting and earlier
results are not additional principal claims or unrestricted lower bounds. The completed
[state-based QBP supplement](../supplements/state_based_qbp/README.md) uses a
changed decoder and remains a separate result; the fixed-decoder necessity
claim here does not apply to every gradient algorithm.

## Contribution and evidence boundaries

The main proof combines exact signed-clock queries, complete-frame transfer and
Clifford resynthesis. Supporting proofs cover complete-operator factorizations and charged workspace,
residual, one-clean, conditional-suffix, and query/source schedules. Earlier
two-clean results retain their stated scope. Hopf geometry and QBP records are
inherited from the earlier Hopf work. UCG synthesis, dirty lookup, Clifford-algebra
loaders, geometric weighting, oblivious amplification, and block-product
compression retain their attribution in the [source map](../docs/SOURCE_MAP.md).

The submission is a theoretical construction paper with executable finite
checks. Those checks support fragile identities, conventions, and resource
ledgers; they do not prove universal statements, certify priority, or supply
a general elementary Clifford+T emitter. Hardware connectivity, physical
noise thresholds, the unrestricted T-depth frontier, optimizer convergence, and practical
end-to-end speedups are outside the selected claims.

<a id="proof-chain-and-manuscript-placement"></a>

## Supporting proofs and manuscript placement

| Ingredient | Primary proof home and role |
|---|---|
| Target and necessity | [Hopf interface](../docs/HOPF_INTERFACE.md) and [frame-safe contract](../docs/FRAME_SAFE_COMPILATION.md): prescribed columns, chart continuation, fixed-decoder necessity |
| A | [Exact theorem](../docs/COMPILER_THEOREM.md): all clean budgets, size, CNOT-only count, and depth |
| B | [Fault-tolerant theorem](../docs/FAULT_TOLERANT_COMPILER.md): shared precision source, residual dictionaries, failure history, full error, complex extension, lower bounds |
| C | [One-clean theorem](../research/endpoint/GROWING_SOURCE_COMPILER.md#11-precision-uniform-one-clean-count) and [banked proof](../research/endpoint/GROWING_SOURCE_COMPILER.md#12-optimal-banked-count-frontier), using growing precision sources, [conjugate-signal recovery](../research/endpoint/CONJUGATE_SIGNAL_RECOVERY.md), exact dirty word banks, and the [layerwise one-clean baseline](../docs/ONE_CLEAN_COMPILER.md) |
| D | [Uniform subtree depth](../research/depth/UNIFORM_SUBTREE_DEPTH.md), R79: absolute precision-dependent source and predicate ledger, protected suffix allocation, and the retained [R72](../research/depth/ONE_CLEAN_DEPTH.md) terminal, fallback, and phase composition at family-specific widths |
| Native decoder and fixed-accuracy corollary | [Subtree-projector decoder](../research/depth/SUBTREE_PROJECTOR_DECODER.md), R78: transported reflections, coherent spectral-label erasure, and the original one-clean fixed-accuracy theorem |
| Retained linear-precision construction | [Sublinear-depth theorem](../research/depth/SUBLINEAR_T_DEPTH.md#10-a-precision-uniform-extension-through-linear-precision): coherent descendant sources, one charged early gradient, native dirty queries, complete-column recovery, and a separate [shared binary terminal stream](../research/depth/SHARED_BINARY_TERMINAL.md) |
| Compiler corollaries and distinct allocations | [One-clean primitives](../docs/ONE_CLEAN_COMPILER.md), [operator sources](../docs/OPERATOR_SOURCE_COMPILER.md), [borrowed-workspace compiler](../docs/BORROWED_WORKSPACE_COMPILER.md), and [sharper two-clean endpoint](../research/endpoint/GROWING_SOURCE_COMPILER.md#9-complex-magnitude-endpoint); each keeps its literal reservation |
| QBP consequence | [Exact record and costs](../docs/QBP_CONSEQUENCE.md), [approximation budgets](../docs/QBP_APPROXIMATION.md) |
| Attribution and evidence | [Related work](../docs/RELATED_WORK.md), [source map](../docs/SOURCE_MAP.md), [verification](../docs/VERIFICATION.md), and [internal audit](../docs/CORE_CLAIM_AUDIT.md) |

Technical appendices contain exact echo/decoder/router schedules, source preparation,
dirty queries, residual composition, amplification, error and resource sums,
Euler/diagonal details, lower-bound reductions, and classical preprocessing.

The stopping criteria are complete proofs, charged resource/error contracts,
consistent attribution, scoped finite checks, and passing verification gates.
The completed internal audit is not external peer review. Practical crossover
constants and a scalable native emitter remain outside the selected claims.

Closing the remaining depth gap or adding further fixtures is not a readiness requirement.
