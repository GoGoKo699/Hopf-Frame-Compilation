# Sublogarithmic T-Depth for Complete Hopf Frames

<a id="sublogarithmic-t-depth-for-quantum-state-preparation-and-hopf-frames"></a>

<a id="proof-roadmap-exact-and-fault-tolerant-hopf-frame-compilation"></a>

[Overview](README.md) · [Paper structure](manuscript/README.md) · [Full statements](manuscript/PUBLICATION_SCOPE.md) · [Proof index](docs/README.md) · [Evidence](docs/VERIFICATION.md)

## 1. Introduction

A prescribed Hopf frame fixes the state column and every marker column.
The inverse frame reads gradient coordinates in those directions.
Changing a marker can change the decoded gradient while leaving the
prepared state intact.

Can the compiler preserve the whole operator at the optimal gate counts
for preparing one state? At error $`1/64`$, Theorem 2 does so with
**fewer than any positive power of $`\log n`$ T rounds**. Section 3
derives the state corollary. Sections 5–6 construct exact lookup,
Section 7 compiles the frame and Section 8 proves the count bounds.

## 2. Computational model and main results

Let $`N=2^n`$, $`n\ge1`$. Count physical layers of T or T-dagger gates
on disjoint wires, allowing arbitrary Clifford circuits between layers.
Every elementary H, S and CNOT contributes to the gate count. The circuit
uses no measurements, resets, postselection, free table oracle or supplied
precision state. The bounds concern quantum resources. The classical
searches terminate for certified input data and can be very expensive.

Write $`d(n)=2^{C\sqrt{\log_2\log_2(n+4)}}`$ for a sufficiently large
absolute constant $`C`$. Each row gives simultaneous bounds on one circuit
for the specified target.

| Theorem | Task | Clean ancillas | Borrowed qubits | T gates | T-depth |
|---|---|---:|---:|---:|---:|
| 2 | Implement a complete real or phase-dressed complex magnitude frame | 0 | $`O(\sqrt N)`$ | $`O(\sqrt N)`$ | $`O(d(n))`$ |
| 1 | Prepare an arbitrary complex pure state | 0 | $`O(\sqrt N)`$ | $`O(\sqrt N)`$ | $`O(d(n))`$ |
| 3 | XOR one prescribed Boolean table entry into an arbitrary target | 0 | $`O(\sqrt N)`$ | $`O(\sqrt N)`$ | $`O(d(n))`$ |

Rows 1 and 2 include the [helper-removal corollary](docs/JOINT_RETURN_FRAMES.md).
They use $`O(N/n)`$ total gates. The error $`1/64`$ includes borrowed return. Theorem 3 is exact, including workspace return and literal phase.

<a id="1-why-the-complete-operator-is-the-target"></a>

## 3. From state preparation to Hopf frames

For state preparation with exact borrowed return and no initialized
helpers, see [the companion manuscript](https://github.com/GoGoKo699/Borrowed-Qubit-State-Preparation).

**Theorem 2 implies Theorem 1.** For target amplitudes $`\psi_x`$, let
$`r_p`$ be the Euclidean norm of all amplitudes whose labels start with
prefix $`p`$. At each node with $`r_p>0`$ choose a rotation with
cosine $`r_{p0}/r_p`$ and sine $`r_{p1}/r_p`$. Starting from unit
amplitude at the root produces $`|\psi_x|`$ on each leaf. A diagonal
$`D_\phi`$ supplies the leaf phases. One may choose any continuation
below a zero-weight node and any phase at a zero leaf for this reduction.
For a prescribed frame those choices are part of the input.

Let $`W=D_\phi W_{\mathbb R}`$ be this frame, $`b`$ the number of
borrowed qubits and $`J_1`$ the insertion of one clean zero. Theorem 2
bounds the compiled unitary $`V`$ by

```math
\|VJ_1-J_1(W\otimes I_b)\|_{\rm op}\le 1/64.
```

Tensor with the identity on any reference and evaluate on
$`|0^n\rangle|\omega\rangle`$, where $`|\omega\rangle`$ is an arbitrary
joint state of the borrowed qubits and reference. The output is within
$`1/64`$ in vector norm of $`J_1(|\psi\rangle|\omega\rangle)`$.
This restriction adds no gates or wires. For certified amplitudes the
[finite-precision reduction](manuscript/PUBLICATION_SCOPE.md#theorem-1)
splits the error budget between choosing the angles and compiling the
frame, avoiding an exact zero test.

**What the other columns can encode.** Set the root rotation and all
left-subtree rotations to zero. Keep the left leaf phases zero. The
right subtree can still prescribe

```math
W|0^n\rangle=|0^n\rangle,\qquad
W|10^{n-1}\rangle=|1\rangle|\varphi\rangle
```

for any $`(n-1)`$-qubit state $`|\varphi\rangle`$. An easy first
column thus coexists with a full state-preparation problem in another
column. The [three-qubit test](tests/test_frames.py) uses right-subtree
amplitudes proportional to $`(1,2i,-3,-4i)`$. The comparison of optimal
counts is a worst-case statement.

More generally, each [real frame](docs/HOPF_INTERFACE.md) maps marker
$`|\lambda(j)\rangle`$ to $`|e_j\rangle`$ with
$`\partial_{\theta_j}|\psi\rangle=a_j|e_j\rangle`$. The oriented incoming
amplitude $`a_j`$ may vanish. The marker still has the chart-selected
orthogonal continuation. Multiplication by $`D_\phi`$ dresses the magnitude
columns with phases. Phase derivatives use a separate measurement record.

## 4. Overview of the construction

The real frame is a product $`W_{\mathbb R}=L_{n-1}\cdots L_0`$.
Each layer rotates the next qubit by $`R_y(\theta)=e^{-i\theta Y}`$
using a prefix-selected angle, only when the remaining suffix is zero.

```math
L_d=I+\sum_{p=0}^{2^d-1}|p\rangle\langle p|
\otimes(R_y(\theta_{d,p})-I)
\otimes|0^{n-d-1}\rangle\langle0^{n-d-1}|.
```

Two parts of this product need special care to achieve sublogarithmic depth.

1. **Testing a long address.** An indicator toggles bit $`x`$ in an
   arbitrary bank $`Y`$ by $`Y\mapsto Y\oplus e_x`$, where $`e_x`$
   is a binary unit vector. The signed clocks below compare the address
   with every row in parallel. A bilinear construction then needs indicators
   on only about half the address bits for a single Boolean output.
2. **Applying many selected rotations.** Compiling the layers consecutively
   would lose the query's depth advantage. The compiler groups large
   parts of the tree into a bounded number of stages and pays for the
   permutations needed to address their tables coherently.

## 5. Exact coherent lookup with borrowed workspace

For a $`p`$-bit address $`x`$ and a candidate row $`v`$, set
$`m=|x\oplus v|`$, $`k=\lceil\log_2(p+1)\rceil`$ and $`Q=2^k`$.
The test is $`m=0`$. A counter can start at any unknown value if its
initial and final values can be compared in the same units.

**Obtaining a common unit.** A signed cycle on $`Q/2`$ labels changes
sign on wraparound. Its Fourier eigenvalues are indexed by odd residues
$`\beta_i`$ modulo $`Q`$, all invertible. These eigenvectors form a
basis for analyzing the borrowed registers. The circuit requires no
prepared eigenvector.

[Relative extraction](research/depth/RELATIVE_CLOCK_EXTRACTION.md)
computes a ratio of labels coherently. It calibrates the probability
of obtaining the correct ratio to exactly $`1/4`$, so one amplification
step suffices. [Windowed readout](research/depth/RELATIVE_CLOCK_WINDOWS.md)
extracts several digits at once and corrects the phase over the entire
remaining numerator. The extracted digits occupy the retired wires.
This permits reuse of a small clean register, whose initialization
requirement [routing](research/depth/TERNARY_KEY_ROUTING.md) removes
once around the complete operation and its reversal.

**Eliminating the unknown origin.** Place the clocks on a binary
tree and read parent-to-child ratios in three disjoint edge matchings.
The product along the path to clock $`i`$ is
$`\beta_1\beta_i^{-1}\bmod Q`$. The
[alignment circuit](research/depth/SIGNED_CLOCK_ALIGNMENT.md) evaluates
these products from changes to arbitrary registers. It uses four visits
to the joint shift and its inverse for all products together. The
resulting powers make each mismatch contribute the same root label.
In units of that label the old and new counter readings differ by $`m`$.
For the unknown initial reading $`u`$ the comparison is

```math
u\oplus ((u-m)\bmod Q)=0
\quad\Longleftrightarrow\quad x=v,
```

since $`0\le m\le p\lt Q`$. The displaced word can depend on the
clock labels. Its zero test is independent of every label. Reversing
the comparison restores the clocks and all other work, including
on superpositions. The rows have disjoint private registers and share
only address bits used as CNOT controls. Aligning their T layers gives
depth $`O(\sqrt{k}\log^4(k+2))=o(\log p)`$ even before recursion.

## 6. Recursive depth reduction

[Reversible shifts](research/depth/SHIFTED_KEY_ROUTING.md) replace
the routing step for a shorter depth bound. For $`K`$ clean inputs
the construction uses slots of $`K`$-bit keys and data. In one sector
of a borrowed control bit a reversible permutation guarantees a slot
with an all-zero key. For each fixed choice of the remaining
key coordinates, a shift pairs every bad label with a good one.
Routing to a zero key, copying the result selectively and reversing the
routing implements the required XOR on that sector. Conjugating by X
handles the other sector.

Only the routing tables call smaller indicators recursively. Set
$`u(k)=\sqrt{\log_2(k+2)}`$ and choose a readout window of order
$`k2^{-u(k)}`$. The largest child address length is $`p^{o(1)}`$.
The construction counts every physical slot before recursing and uses
an earlier exact circuit whenever a child would exceed $`p/4`$. Along
each sufficiently large step, $`u`$ decreases by at least $`1/4`$.
Each step makes a constant number of sequential child calls and
adds local depth at most $`2^{O(u(k))}`$. This gives
$`D_T=2^{O(u(k))}=O(d(p))`$.

The raw indicator uses at most $`O(2^{2p})`$ gates and wires.
[Three-block fusion](research/depth/POLYNOMIAL_OVERHEAD_INDICATOR_FUSION.md#fixed-singly-exponential-source-costs-suffice)
splits the address into three balanced parts and shares each part's
indicator across an entire layer. The three smaller indicators cost
$`O(2^{2\lceil p/3\rceil})`$ in total. Including the combining
operations gives $`O(2^p)`$ gates and borrowed wires with the same
depth order.

**From indicators to Theorem 3.** For a single output, divide the
address into two almost equal fields $`i,j`$ and view the table as a
binary matrix $`M`$. On two arbitrary banks evaluate the bilinear
form $`F(Y,X)=Y^{\mathsf T}MX`$ at four points. Over the binary field,

```math
\begin{aligned}
&F(Y,X)+F(Y+e_i,X)\\
&\quad +F(Y+e_i,X+e_j)+F(Y,X+e_j)=M_{ij}.
\end{aligned}
```

The unknown bank contents cancel. The
[bilinear circuit](research/depth/PARALLEL_BILINEAR_WORD_QUERY.md#2-parallel-bilinear-outputs-and-their-controlled-version)
uses one private dirty T target per matrix row for this single output.
Each evaluation costs constant T-depth and has $`O(\sqrt N)`$ T gates.
Each bank has length $`O(\sqrt N)`$ and its indicator is visited twice.
This proves the exact Boolean claim.

**The stronger query used by Theorem 2.** The frame compiler needs a
whole word and a choice of widths. For $`M_0=2^a`$ rows of $`s\ge1`$
bits and a budget of $`B\ge C_Q(a+2)`$ additional borrowed qubits,
the [word allocation](research/depth/PARALLEL_BILINEAR_WORD_QUERY.md#4-an-allocation-at-every-sufficient-dirty-width)
and [recursive indicators](research/depth/SHIFTED_KEY_ROUTING.md#5-final-normalization)
give the exact operation $`|x,Z,w\rangle\mapsto|x,Z\oplus f(x),w\rangle`$
with

```math
\begin{aligned}
T&=O(\sqrt{M_0s}+M_0s/B),\qquad G=O(M_0s),\\
D_T&=O(d(a)+M_0s/B^2).
\end{aligned}
```

Here $`G`$ counts elementary Cliffords. The indicator visits surround
all output batches, so their depth is paid a constant number of times.
Theorem 3 is the case $`a=n`$, $`s=1`$, $`B=\Theta(\sqrt N)`$.
Section 7 uses the full word bound.

## 7. From coherent lookup to complete frames

[The transfer theorem](research/depth/QUERY_DEPTH_FRAME_TRANSFER.md)
turns the word bound into a complete operator. Three details matter
for the simultaneous estimates.

**Group the upper tree.** Within each preserved prefix an
[early stage](research/depth/GLOBAL_BORROWED_PRECISION_STAGE.md)
applies a shorter frame conditioned on a zero suffix. Its action on
the other suffix sectors must be identity to the stated accuracy.
Only the active sector supplies the suffix zeros used internally.
At fixed precision the remaining height after a running stage falls
from $`m`$ to $`O(\log^3(m+2))`$. At most four stages reduce the
final subtree enough to use a [finite catalogue](research/depth/QUERY_DEPTH_FRAME_TRANSFER.md#4-the-paid-whole-terminal)
whose table contains $`O(N)`$ bits. The proof charges the catalogue
queries, native words, arrays and their actual inverses.

**Pay for the address layout.** Even a circuit that returns an address
exactly can move it temporarily. Interleaving such queries on a shared
address can give the wrong word. The compiler combines outputs into
one query or [packs the selected address](research/depth/PAIRED_PERMUTATION_ROUTING.md#5-selected-address-packing-for-completed-xor-queries)
before the call. The paired arrays reproduce the full permutation
on every selector value, including malformed metadata. This avoids
another logarithmic routing cost.

**Compose with the same clean flag.** For real frames the wide,
large-dimension construction spends at most $`\eta/512`$ on the
sign reduction, $`\eta/256`$ on the early stages and $`9\eta/256`$
on the terminal at target error $`\eta`$. The
[complex extension and small cases](research/depth/QUERY_DEPTH_FRAME_TRANSFER.md#5-complete-contract-all-widths-and-complex-phases)
include the literal phase diagonal. In the wide complex construction
the real frame and diagonal each receive half the error budget.
An [isometry comparison](docs/QBP_APPROXIMATION.md#2-the-actual-adjoint-has-the-same-error)
propagates earlier leakage through the later unitary. No reset is used.

With $`\eta=1/64`$ and sufficiently large $`b=\Theta(\sqrt N)`$
the resulting circuit has $`T=O(\sqrt N)`$, $`G=O(N)`$ and

```math
D_T=O(N/b^2+d(2n+10)+\log\log(n+4))=O(d(n)).
```

## 8. Simultaneously optimal gate counts

[Clifford resynthesis](research/depth/CLIFFORD_COUNT_AT_SQUARE_ROOT_WIDTH.md)
preserves the literal unitary, physical wires and T-count, with no
increase in T-depth. It gathers consecutive small T layers into a
common change of Pauli coordinates and handles large layers separately.
For $`q`$ physical wires and $`t`$ T gates the new Clifford count is

```math
G=O\!\left(\frac{q^2+qt}{\log_2(q+2)}\right).
```

Here $`q=\Theta(\sqrt N)`$ and $`t=O(\sqrt N)`$, so $`G+t=O(N/n)`$.
This finishes Theorem 2 and hence Theorem 1.

**Removing the helper.** The [fixed-precision reduction](docs/JOINT_RETURN_FRAMES.md)
uses trailing data bits as a clock. Adjacent clock positions cancel all
but one layer, and a sign reverses that layer off the zero suffix.
Only two such stages are needed before finishing the short remaining
tree directly. A borrowed modular register supplies the leaf phases.
Resynthesis applies to the resulting full circuit as well.

**Why both counts are sharp.** Fix borrowed inputs to zero. The
[Gosset–Kothari–Wu state lower bound](https://arxiv.org/abs/2411.04790)
applies after tracing out work, giving $`\Omega(\sqrt N)`$ T gates.
For total gates, project the joint circuit output onto zero work.
If the joint vector error is at most $`\eta`$, the squared overlap
of the normalized projection with the target is at least $`1-\eta^2`$.
Thus the [Haar covering argument](research/depth/CLIFFORD_COUNT_AT_SQUARE_ROOT_WIDTH.md#arbitrary-pure-state-preparation-at-fixed-accuracy)
still gives $`\Omega(N/n)`$ elementary gates with approximate return.
For real frames the [diagonal reduction](docs/FAULT_TOLERANT_COMPILER.md#101-the-real-frame-contains-arbitrary-diagonals)
and [independent signs](research/depth/CLIFFORD_COUNT_AT_SQUARE_ROOT_WIDTH.md#matching-lower-bound-and-implications)
give the respective bounds directly.

There is also a separate state-preparation circuit obtained by
resynthesizing the Gosset–Kothari–Wu circuit. It achieves both counts
and returns $`O(\sqrt N)`$ initialized ancillas exactly to zero. Its
proof gives no sublogarithmic T-depth guarantee.

## 9. Discussion

The [zero-clean frame construction](docs/ZERO_CLEAN_FRAMES.md) processes
the levels sequentially. With exact borrowed return, each of the first
three borrowed wires halves the spacing of attainable determinant phases.
Further wires can reduce the counts but cannot refine that spacing.
The fast circuit allows joint return error.

Can the T-depth be bounded by a constant with these simultaneous
resources? The question remains open for state preparation and for
complete frames. The [seven-layer lower bound](research/depth/REAL_PAIRED_LIFT_REJECTION.md)
concerns worst-case complete frames at error $`1/64`$, one initialized
ancilla, sufficiently large $`n`$ and arbitrary finite borrowed width.
It gives neither a growing bound nor a state-preparation lower bound.
The [resource frontier](docs/OPEN_PROBLEM.md) covers growing precision
and other workspace allocations.

## Supporting results and evidence

The [research catalogue](research/README.md) keeps the full technical
arguments for the additional resource regimes.

<a id="2-result-a-exact-schedules-cover-every-clean-budget"></a>

**A. Exact synthesis.** For every clean budget $`m\ge0`$,
the [exact compiler](docs/COMPILER_THEOREM.md) adapts Yuan–Zhang's
tools using a borrowed suffix bit, a clean flag or a routed tree cut.
With arbitrary single-qubit gates and CNOTs the size is $`\Theta(N)`$
and total depth is $`\Theta(n+N/(n+m))`$. The upper bounds hold for
every parameter tuple. The lower bounds hold in the worst case over
the Hopf-frame family, uniformly in the clean-workspace budget.

<a id="3-result-b-pay-fine-precision-once-with-sufficient-clean-work"></a>

**B. Sufficient clean work.** The [shared precision source](docs/FAULT_TOLERANT_COMPILER.md)
pays for fine precision once across all residual corrections. Its
construction returns dirty banks exactly.

<a id="4-result-c-operator-precision-and-conditional-suffix-work"></a>
<a id="4-result-c-the-optimal-one-clean-count-frontier"></a>

**C. One clean qubit.** The [growing sources](research/endpoint/GROWING_SOURCE_COMPILER.md#11-precision-uniform-one-clean-count)
and [conjugate-signal recovery](research/endpoint/CONJUGATE_SIGNAL_RECOVERY.md)
attain the optimal T-count at the specified banked widths. The
[conditional-suffix construction](docs/CONDITIONAL_SUFFIX_COMPILER.md)
and [multiplexor synthesis](docs/ONE_CLEAN_COMPILER.md#7-literal-diagonals-and-complete-one-target-multiplexors)
have separate workspace guarantees.

<a id="5-result-d-count-and-depth-on-the-same-circuit"></a>

**D. Variable precision.** The [uniform subtree bound](research/depth/UNIFORM_SUBTREE_DEPTH.md)
and [linear precision bound](research/depth/ALL_PRECISION_LINEAR_DEPTH.md)
track count and depth together with one clean flag. The
[two-clean baseline](docs/UNIFORM_PRECISION_DEPTH.md) retains its own
width thresholds.

<a id="6-operational-consequence-open-gaps-and-evidence"></a>
<a id="6-operational-consequence-endpoint-status-and-evidence"></a>

**Application.** In the [two-qubit example](docs/COMPILER_BOUNDARIES.md#2-two-qubit-global-state-column-counterexample)
two completions of the same state give different decoded gradients.
[Frame necessity](docs/FRAME_SAFE_COMPILATION.md) concerns the fixed
inverse-frame decoder at regular points. The
[gradient cost analysis](docs/QBP_CONSEQUENCE.md) and the
[changed-decoder supplement](supplements/state_based_qbp/README.md)
address distinct operational questions.

**Verification.** The [evidence map](docs/VERIFICATION.md) distinguishes
bounded circuit checks from the analytic arguments. The
[finite clock and routing replays](scripts/certificates/indicator_transfer/README.md)
test sensitive identities at small sizes. They do not prove universal
bounds or supply a scalable end-to-end circuit generator.
