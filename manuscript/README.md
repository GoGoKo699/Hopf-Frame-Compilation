# Sublogarithmic T-Depth for Quantum State Preparation and Hopf Frames

<a id="manuscript-guide"></a>

[Theorem statements](PUBLICATION_SCOPE.md) · [Nine-section walkthrough](../REVIEW.md) · [Proof sources](../docs/README.md#proof-chapters) · [Evidence](../docs/VERIFICATION.md)

<a id="the-argument-to-assemble"></a>

## Abstract

How many sequential rounds of non-Clifford gates suffice to prepare an
arbitrary quantum state while keeping both the T-count and the total gate
count optimal? We give a measurement-free Clifford+T construction that
prepares any complex $`n`$-qubit pure state to fixed error $`1/64`$ in
$`2^{O(\sqrt{\log\log(n+4)})}`$ T layers. For $`N=2^n`$, the same
circuit uses $`O(\sqrt N)`$ T gates and $`O(N/n)`$ elementary gates in
total, both optimal in the worst case. One initialized ancilla suffices
alongside $`O(\sqrt N)`$ borrowed qubits. The error includes the joint
return of all workspace. These guarantees extend to every column of a
prescribed real or phase-dressed complex Hopf frame in operator norm.
The construction uses an exact coherent table lookup that compares
relative clock readings and requires no initialized workspace.

## Paper order

The [three theorems](PUBLICATION_SCOPE.md#model-and-main-results) appear
in order of application. The proof first constructs the general word
query behind Theorem 3. That query supplies Theorem 2, which immediately
yields Theorem 1. Each section below links to the corresponding part of
the argument.

### 1. [Introduction](../REVIEW.md#1-introduction)

Begin with arbitrary state preparation. Explain why a bound on the number
of T gates leaves open how many rounds they require. Present the joint
depth and count result before introducing Hopf coordinates.

### 2. [Computational model and main results](../REVIEW.md#2-computational-model-and-main-results)

Define native T-depth, total gate count, certified classical inputs,
clean and borrowed registers, and the three error guarantees. State
[Theorem 1 for states](PUBLICATION_SCOPE.md#theorem-1),
[Theorem 2 for frames](PUBLICATION_SCOPE.md#theorem-2) and
[Theorem 3 for exact lookup](PUBLICATION_SCOPE.md#theorem-3).
Only lookup promises exact work return in these three statements.

### 3. [From state preparation to Hopf frames](../REVIEW.md#3-from-state-preparation-to-hopf-frames)

Derive the first column by splitting amplitude norms and applying leaf
phases. Deduce Theorem 1 from Theorem 2, including the external reference.
Use the zero root angle example to show how a trivial first column can
coexist with an arbitrary state in another column. Explain briefly why
the [fixed gradient decoder](../docs/FRAME_SAFE_COMPILATION.md) uses those columns.

### 4. [Overview of the construction](../REVIEW.md#4-overview-of-the-construction)

Identify the two depth costs. One must test long addresses in parallel
and avoid executing all the rotation layers in sequence. State the
[word-query interface](../research/depth/QUERY_DEPTH_FRAME_TRANSFER.md#1-a-precise-query-hypothesis-and-conditional-theorem)
that separates the two problems.

### 5. [Exact coherent lookup with borrowed workspace](../REVIEW.md#5-exact-coherent-lookup-with-borrowed-workspace)

Explain how odd clock labels give an invertible unit for counting
mismatches and how comparing displacements removes an unknown origin.
Establish the [direct sublogarithmic bound](../research/depth/SIGNED_CLOCK_ALIGNMENT.md)
before introducing recursion.

### 6. [Recursive depth reduction](../REVIEW.md#6-recursive-depth-reduction)

Prove that [routing by reversible shifts](../research/depth/SHIFTED_KEY_ROUTING.md)
uses strictly smaller recursive queries. Bound depth and volume separately.
Combine indicators in blocks and use bilinear cancellation to prove
Theorem 3 and the full word-query estimate needed in Section 7.

### 7. [From coherent lookup to complete frames](../REVIEW.md#7-from-coherent-lookup-to-complete-frames)

Apply the [frame transfer](../research/depth/QUERY_DEPTH_FRAME_TRANSFER.md).
Account for address routing, the final table, actual inverses and reuse
of the clean flag across the real frame and literal phase diagonal.
This yields the target T-depth and T-count with a preliminary linear
Clifford count.

### 8. [Simultaneously optimal gate counts](../REVIEW.md#8-simultaneously-optimal-gate-counts)

[Resynthesize the Clifford layers](../research/depth/CLIFFORD_COUNT_AT_SQUARE_ROOT_WIDTH.md)
on the same wires to reach the total gate bound. Prove the state and
frame lower bounds under their respective guarantees. This completes
Theorems 2 and 1. The separate exact-reset state construction uses
more initialized ancillas and carries only the count guarantees.

### 9. [Discussion](../REVIEW.md#9-discussion)

Ask whether the number of T rounds can be constant under the same
resource bounds. Separate the state and frame questions. The
[seven-layer lower bound](../research/depth/REAL_PAIRED_LIFT_REJECTION.md)
applies to complete frames with one clean qubit. Discuss the cost of
classical preprocessing, the role of fixed accuracy and the distinction
between T-depth and total circuit depth.

<a id="boundaries-and-stopping-point"></a>

## Appendices and separate material

| Placement | Content |
|---|---|
| Technical appendices | Detailed clock arithmetic, routing identities, induction constants, precision budgets and [finite verification](../docs/VERIFICATION.md) |
| Supporting Results A–D | [Exact synthesis](../docs/COMPILER_THEOREM.md) for every clean budget $`m\ge0`$ using the Yuan–Zhang toolkit, and [variable-precision count and depth tradeoffs](PUBLICATION_SCOPE.md#supporting-results) at their own workspace thresholds |
| Additional applications | [Multiplexors and literal diagonals](PUBLICATION_SCOPE.md#a-compiler-capability-beyond-hopf-frames), [fixed-decoder QBP](../docs/QBP_CONSEQUENCE.md) and [approximation bounds](../docs/QBP_APPROXIMATION.md) |
| Repository only | [Earlier approaches and their limitations](../research/ROUTE_DECISIONS.md), [research catalogue](../research/README.md) and the separate [changed-decoder supplement](../supplements/state_based_qbp/README.md) |

The [source map](../docs/SOURCE_MAP.md) records the imported results and
local contributions. The [publication scope](PUBLICATION_SCOPE.md) fixes
the hypotheses for each theorem. This guide and the walkthrough organize
the material for a paper. The full manuscript and external technical
review remain separate work.
