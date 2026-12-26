# Sublogarithmic T-Depth for Complete Hopf Frames

<a id="sublogarithmic-t-depth-for-quantum-state-preparation-and-hopf-frames"></a>

<a id="exact-and-fault-tolerant-compilation-of-hopf-differential-frames"></a>

**How few T rounds suffice to compile every column of a prescribed Hopf frame?**

A frame fixes a state and the directions used to read its gradient.
Even when the state is a single basis vector, another column can encode
an arbitrary quantum state. The circuit must implement both coherently.

At operator error $`1/64`$, every real or phase-dressed complex magnitude
frame admits a measurement-free Clifford+T circuit with sublogarithmic
T-depth, optimal worst-case T-count and optimal worst-case total elementary
gate count. Write $`N=2^n`$. The same circuit achieves all five bounds.

| Resource | Bound |
|---|---|
| Native T-depth | $`2^{O(\sqrt{\log\log(n+4)})}=(\log n)^{o(1)}`$ |
| T gates, including inverses | $`O(\sqrt N)`$ |
| Total elementary gates, including Cliffords | $`O(N/n)`$ |
| Initialized ancillas | [Zero](docs/JOINT_RETURN_FRAMES.md) |
| Borrowed qubits | $`O(\sqrt N)`$ |

T-depth counts parallel layers of T or inverse-T gates with arbitrary
Clifford circuits between them. Those Cliffords count toward total size.
Borrowed qubits may start entangled with a reference. Their return is
included in the operator error. The optimal T-depth remains open.

[Read the nine sections](REVIEW.md) · [Theorem statements](manuscript/PUBLICATION_SCOPE.md) · [Paper structure](manuscript/README.md) · [Proof map](docs/README.md) · [Verification](docs/VERIFICATION.md)

## Three main theorems

Theorem 2 is the main result. The theorem numbers follow the [original
statements](https://github.com/GoGoKo699/Hopf-Frame-Compilation/tree/v1.1.0).

<a id="target-and-resource-contract"></a>

### Theorem 2. Complete Hopf frames

State preparation fixes one column. A real Hopf frame also prescribes
the coordinate-frame columns used by the inverse-frame gradient decoder.
With $`\lambda(j)`$ the marker of tree node $`j`$, the complete operator satisfies

```math
 W_{\mathbb R}|0^n\rangle=|\psi\rangle,\qquad
 W_{\mathbb R}|\lambda(j)\rangle=|e_j\rangle .
```

<p align="center">
  <img src="assets/state-vs-frame.svg" width="900" alt="State preparation specifies one column. A Hopf frame specifies the state and every marker column." />
</p>

The distinction matters even for the simplest state. Set the root angle
and all left-subtree angles and phases to zero. The right subtree can
still prepare any $`(n-1)`$-qubit state $`|\phi\rangle`$ in the
phase-dressed family. Then

```math
 W|0^n\rangle=|0^n\rangle,\qquad
 W|10^{n-1}\rangle=|1\rangle|\phi\rangle .
```

The supplied parameters fix these columns even at a singular chart.
The gate-count comparison with state preparation is a worst-case statement.

The proof first compiles with one initialized helper, then removes it.
For every prescribed real frame or phase-dressed complex magnitude frame
$`W=D_{\rm ph}W_{\mathbb R}`$, the circuit $`V`$ obeys

```math
 \|VJ_1-J_1(W\otimes I_b)\|_{\rm op}\le 1/64 .
```

Here $`J_1`$ appends the clean zero qubit and $`b`$ counts borrowed qubits.
The guarantee covers every logical input and superposition, literal phases,
leakage and joint work return, including entanglement with a reference.
The [fixed-precision corollary](docs/JOINT_RETURN_FRAMES.md) uses trailing
data bits to remove the helper. Its guarantee on the full space is

```math
 \|\widehat W-W\otimes I_b\|_{\rm op}\lt 1/64.
```

Restricting either construction to $`|0^n\rangle`$ gives state preparation.

[Frame definition](docs/HOPF_INTERFACE.md) · [Full statement](manuscript/PUBLICATION_SCOPE.md#theorem-2) · [From queries to frames](research/depth/QUERY_DEPTH_FRAME_TRANSFER.md)

### Theorem 1. Quantum state preparation

**First-column corollary of Theorem 2.**

Every complex $`n`$-qubit pure state $`|\psi\rangle`$ can be prepared
from an all-zero system register. For every
joint state $`|\chi\rangle`$ of the borrowed register and an external
reference, the circuit with no initialized helper comes within vector
norm $`1/64`$ of

```math
 |\psi\rangle\,|\chi\rangle .
```

This single error bound includes the return of all workspace. To see
why the result holds for arbitrary amplitudes, split the state recursively
by its first bit. The norms of the two branches determine a real rotation
at each node. The phases of the leaves recover the complex amplitudes.
The resulting state is the first column of the frame in Theorem 2.

[State reduction and input assumptions](manuscript/PUBLICATION_SCOPE.md#theorem-1) · [Gate-count lower bounds](research/depth/CLIFFORD_COUNT_AT_SQUARE_ROOT_WIDTH.md#arbitrary-pure-state-preparation-at-fixed-accuracy)

For state preparation alone, [The Cost of Initialization in Quantum State
Preparation](https://github.com/GoGoKo699/Borrowed-Qubit-State-Preparation) gives a direct construction with no initialized helpers
and exact borrowed return. It treats every workspace budget and variable
precision. The two proofs share the [signed-clock lookup](docs/RELATED_WORK.md#shared-lookup-and-state-preparation).

### Theorem 3. Exact coherent lookup

For every Boolean function on $`n`$ bits, a circuit with **zero initialized
ancillas** implements

```math
 |x,y,w\rangle\longmapsto|x,y\oplus f(x),w\rangle
```

at the same T-depth order, with $`O(\sqrt N)`$ T gates and $`O(\sqrt N)`$
borrowed qubits. It returns the arbitrary workspace $`w`$ exactly,
including phases. This is the one-bit case of the [word lookup theorem](manuscript/PUBLICATION_SCOPE.md#theorem-3).
The frame compiler uses the general word version.

The key is to compare unknown clock readings. Each table row counts
mismatches with the address. Ratios between clock labels put all
contributions in common units. Comparing a counter before and after
the sum removes its unknown starting value. A match can thus be detected
exactly without initializing the counters.

[Clock alignment](research/depth/SIGNED_CLOCK_ALIGNMENT.md) · [Recursive depth reduction](research/depth/SHIFTED_KEY_ROUTING.md) · [Word queries](research/depth/PARALLEL_BILINEAR_WORD_QUERY.md)

## How the bounds fit together

The proof starts with exact lookup. [Paired routing](research/depth/PAIRED_PERMUTATION_ROUTING.md)
keeps the transfer to the complete frame below logarithmic T-depth.
[Clifford resynthesis](research/depth/CLIFFORD_COUNT_AT_SQUARE_ROOT_WIDTH.md#claim)
then reduces the elementary gate count without increasing T-depth or
changing the unitary. Finally, choosing the first column gives state preparation.

The circuit pays for source preparation, lookups and actual inverses.
There are no measurements, resets, postselection, QRAM or free precision
states. The classical preprocessing terminates for certified input data
and may be expensive. The bounds concern quantum circuits.

<a id="additional-resource-points-and-remaining-depth-gap"></a>
<a id="two-open-resource-gaps"></a>
<a id="linear-count-endpoint-and-remaining-depth-gap"></a>
<a id="endpoint-count-claim-and-remaining-depth-gap"></a>
<a id="two-clean-count-theorem-and-remaining-depth-gap"></a>
<a id="one-clean-count-frontier-and-remaining-depth-gap"></a>

<a id="what-if-no-helpers-start-at-zero"></a>

## What changes if borrowed qubits must return exactly?

The fast circuit above approximates the frame and the borrowed identity
jointly. Requiring the circuit to factor **exactly** as $`U\otimes I_b`$
leaves only the logical approximation error. With zero initialized helpers,
the determinant limits the phase we can implement. At error $`1/64`$ the
[sharp minimum](docs/ZERO_CLEAN_FRAMES.md) for the phase-dressed family is

| Logical qubits | 8 or more | 7 | 6 | 5 | 4 or fewer |
|---|---|---|---|---|---|
| Borrowed wires needed | 0 | 1 | 2 | 3 | Impossible |

At error $`2^{-L}`$ for integer $`L\ge6`$, the condition is
$`n+\min\{B,3\}\ge L+2`$ for a borrowed budget $`B`$. In this range
both families attain optimal worst-case counts of $`\Theta(NL/W)`$ T
gates and $`\Theta(NL/\log_2(W+2))`$ total gates with
$`W=\min\{n+B,\sqrt{NL}\}`$. The [layerwise compiler](docs/ZERO_CLEAN_FRAMES.md#deterministic-compilation)
takes $`O(NL)`$ input bits and $`N\,\mathrm{poly}(n)`$ classical bit
operations. It processes levels sequentially.

## Can the T-depth be constant?

The question is open for complete frames under the simultaneous bounds
of Theorem 2. It is also open for its state corollary. For sufficiently large $`n`$, some real
and phase-dressed frames require [at least seven T layers](research/depth/REAL_PAIRED_LIFT_REJECTION.md)
with at most one clean qubit at error $`1/64`$. This lower bound concerns the
complete operator. A first-column preparation may use a different completion.
See the [depth frontier](docs/OPEN_PROBLEM.md#current-status).

<a id="four-principal-results"></a>

## Supporting results and applications

The [supporting results](manuscript/PUBLICATION_SCOPE.md#supporting-results)
retain the original A–D labels and their separate resource assumptions.

| Result | Scope |
|---|---|
| [A. Exact synthesis](docs/COMPILER_THEOREM.md) | Optimal size and total depth for every clean budget $`m\ge0`$ using arbitrary one-qubit gates and CNOTs, with the Yuan–Zhang toolkit |
| [B. Sufficient clean work](docs/FAULT_TOLERANT_COMPILER.md) | Matching T-count as precision and width vary |
| [C. One clean qubit](research/endpoint/GROWING_SOURCE_COMPILER.md#11-precision-uniform-one-clean-count) | Precision-uniform T-count with explicit borrowed-space thresholds |
| [D. Count and depth](research/depth/UNIFORM_SUBTREE_DEPTH.md) | Simultaneous bounds at variable precision and the [earlier baseline](docs/UNIFORM_PRECISION_DEPTH.md) |

For A, the upper bounds hold for every parameter tuple and the matching
lower bounds hold in the worst case over the Hopf-frame family, uniformly
in the clean-workspace budget.

### Hopf-independent Clifford+T results

- [State preparation with exact ancilla reset](research/depth/CLIFFORD_COUNT_AT_SQUARE_ROOT_WIDTH.md#arbitrary-pure-state-preparation-at-fixed-accuracy)
  separately attains both optimal counts using $`O(\sqrt N)`$ initialized
  ancillas at fixed accuracy. It resynthesizes the circuit of
  [Gosset, Kothari and Wu](https://arxiv.org/pdf/2411.04790v3#page=7)
  and answers their simultaneous-count question. Theorem 1's depth guarantee
  uses the joint approximation contract above.
- [One-clean quantum multiplexors and arbitrary diagonals](docs/ONE_CLEAN_COMPILER.md#7-literal-diagonals-and-complete-one-target-multiplexors)
  attain matching T-count bounds at their [specified widths](manuscript/PUBLICATION_SCOPE.md#a-compiler-capability-beyond-hopf-frames).

### Operational consequence

The [two-qubit example](docs/COMPILER_BOUNDARIES.md#2-two-qubit-global-state-column-counterexample)
shows how changing the other columns changes the decoded gradient.
[Fixed-decoder QBP](docs/QBP_CONSEQUENCE.md) and its [error analysis](docs/QBP_APPROXIMATION.md)
use the actual compiled circuit and adjoint. The [state-based supplement](supplements/state_based_qbp/README.md)
changes the decoder and has a separate guarantee.

Here the compiler receives the angles. When an objective determines the
new angles and keeps them hidden, [Hopf Coherent Updates](https://github.com/GoGoKo699/Hopf-Coherent-Updates/blob/main/science/next-qbp.md)
asks how many objective calls the next gradient readout needs.

## Evidence and reproduction

The results are analytic. [Finite checks](docs/VERIFICATION.md) exercise
operator identities and resource accounting at small sizes. There is no
general elementary circuit emitter for the full asymptotic construction.

```bash
python -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python -m unittest tests.test_frames
python scripts/certificates/indicator_transfer/verify_signed_clock_alignment.py
python scripts/certificates/indicator_transfer/verify_shifted_key_routing.py
python scripts/certificates/native_depth_frontier/verify_clifford_frames.py
python validate.py --quiet
```

[Full verification procedure](scripts/README.md#research-validation) · [Lookup checks](scripts/certificates/indicator_transfer/README.md) · [Fault-tolerant fixtures](verification/fault_tolerant/README.md) · [Source map](docs/SOURCE_MAP.md) · [Related work](docs/RELATED_WORK.md)

The [research catalogue](research/README.md) preserves earlier constructions
and scoped limitations. [WORKSPACE](WORKSPACE.md) gives the audit order.
[llms.txt](llms.txt) indexes statements and proofs for retrieval.

Hopf geometry and gradient records originate in
[Hopf-ansatz](https://github.com/GoGoKo699/Hopf-ansatz) and
[Hopf-QBP](https://github.com/GoGoKo699/Hopf-QBP).
The project is currently under collaboration.
Contact Ruge Lin at [gogoko699@gmail.com](mailto:gogoko699@gmail.com).
[Citation metadata](CITATION.cff) · [MIT license](LICENSE)
