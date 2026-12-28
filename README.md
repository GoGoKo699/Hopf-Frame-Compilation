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
| Native T-depth | $`2^{O(1+\log^* n)}`$ |
| T gates, including inverses | $`O(\sqrt N)`$ |
| Total elementary gates, including Cliffords | $`O(N/n)`$ |
| Initialized ancillas | [Zero](research/depth/LOG_STAR_FRAMES.md) |
| Borrowed qubits | $`O(\sqrt N)`$ |

T-depth counts parallel layers of T or inverse-T gates with arbitrary
Clifford circuits between them. Those Cliffords count toward total size.
Borrowed qubits may start entangled with a reference. Their return is
included in the operator error. The optimal T-depth remains open.
Here $`\log^* n`$ counts binary logarithms to reach at most one.
The bound grows more slowly than any fixed iterated logarithm.

[Read the nine sections](REVIEW.md) · [Theorem statements](manuscript/PUBLICATION_SCOPE.md) · [Paper structure](manuscript/README.md) · [Proof map](docs/README.md) · [Verification](docs/VERIFICATION.md)

## Three main theorems

The numbering follows the [original statements](https://github.com/GoGoKo699/Hopf-Frame-Compilation/tree/v1.1.0).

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

Set the root angle and all left-subtree angles and phases to zero.
The right subtree can still encode any $`(n-1)`$-qubit state
$`|\phi\rangle`$ in the phase-dressed family.

```math
 W|0^n\rangle=|0^n\rangle,\qquad
 W|10^{n-1}\rangle=|1\rangle|\phi\rangle .
```

Even at this singular point, the [supplied parameters](docs/HOPF_INTERFACE.md)
fix the second output. For either a real frame or its phase-dressed
version $`W=D_{\rm ph}W_{\mathbb R}`$, the [fixed-precision construction](research/depth/LOG_STAR_FRAMES.md)
of [Theorem 2](manuscript/PUBLICATION_SCOPE.md#theorem-2) gives

```math
 \|\widehat W-W\otimes I_b\|_{\rm op}\lt 1/64.
```

This bound covers literal phases and every superposition of logical
inputs and borrowed work on $`b`$ qubits.

### Theorem 1. Quantum state preparation

**First-column corollary of Theorem 2.** Choose the rotations from
the branch norms of the desired complex state $`|\psi\rangle`$
and supply the leaf phases. On input $`|0^n\rangle|\chi\rangle`$,
the [same circuit](manuscript/PUBLICATION_SCOPE.md#theorem-1) comes
within vector norm $`1/64`$ of $`|\psi\rangle|\chi\rangle`$ for
every joint state $`|\chi\rangle`$ of borrowed work and a reference.

When the other columns are free, the [companion construction](https://github.com/GoGoKo699/Borrowed-Qubit-State-Preparation)
returns borrowed work **exactly** for every workspace budget, even as
precision varies. Both proofs use [signed clocks](docs/RELATED_WORK.md#shared-lookup-and-state-preparation).

### Theorem 3. Exact coherent lookup

For every Boolean function on $`n`$ bits, a circuit with **zero initialized
ancillas** implements

```math
 |x,y,w\rangle\longmapsto|x,y\oplus f(x),w\rangle
```

at T-depth $`2^{O(\sqrt{\log\log(n+4)})}`$, with $`O(\sqrt N)`$ T gates and $`O(\sqrt N)`$
borrowed qubits. It returns the arbitrary workspace $`w`$ exactly,
including phases. This is the one-bit case of the [word lookup theorem](manuscript/PUBLICATION_SCOPE.md#theorem-3).

[Signed clocks](research/depth/SIGNED_CLOCK_ALIGNMENT.md) count address
mismatches in common units by comparing unknown clock labels. The two
readings agree precisely on a match. The circuit then restores the
counter on every input.

## How the bounds fit together

The [exact lookup](research/depth/SHIFTED_KEY_ROUTING.md) supports
[frame synthesis](research/depth/QUERY_DEPTH_FRAME_TRANSFER.md) through
[variable-width word queries](research/depth/PARALLEL_BILINEAR_WORD_QUERY.md).

For the faster joint guarantee a [guarded count](research/depth/GUARDED_COUNT.md)
makes failures silent. Only the matching row can contribute to a given
output character. In [four passes](research/depth/LOG_STAR_FRAMES.md#four-pass)
the circuit tests that row in two bases. The overlap of the failure
subspaces controls the error on every input. Removing the helper at
each early stage keeps the long tables small enough for the count bounds.
[Clifford resynthesis](research/depth/CLIFFORD_COUNT_AT_SQUARE_ROOT_WIDTH.md#claim)
then reduces total size while preserving the unitary and T-depth bound.

The circuit pays for sources, lookups and actual inverses. It uses no
resets, postselection, QRAM or free precision states. Classical
preprocessing terminates for certified data and may be expensive.

<a id="additional-resource-points-and-remaining-depth-gap"></a>
<a id="two-open-resource-gaps"></a>
<a id="linear-count-endpoint-and-remaining-depth-gap"></a>
<a id="endpoint-count-claim-and-remaining-depth-gap"></a>
<a id="two-clean-count-theorem-and-remaining-depth-gap"></a>
<a id="one-clean-count-frontier-and-remaining-depth-gap"></a>

<a id="what-if-no-helpers-start-at-zero"></a>

## What changes if borrowed qubits must return exactly?

With zero initialized helpers, requiring $`\widehat W=U\otimes I_b`$
exactly limits the attainable determinant phases. To cover the entire
phase-dressed family at error $`1/64`$, the [sharp minimum](docs/ZERO_CLEAN_FRAMES.md) is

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

For **fixed** $`L`$, the [faster exact-return construction](research/depth/EXACT_WORK_TRANSFER.md)
uses a clock on logical wires. At $`w=\min\{n+B,\sqrt N\}`$ it gives

```math
 D_T=O_L\!\left(N/w^2+2^{C\sqrt{\log_2\log_2(n+4)}}\right).
```

It preserves the count orders and covers every real frame at any
budget. Only the logical unitary incurs approximation error.
Whether the faster joint depth also permits exact return remains open.

## Can the T-depth be constant?

The question is open for complete frames under the simultaneous bounds
of Theorem 2. It is also open for its state corollary. For sufficiently large $`n`$, some real
and phase-dressed frames require [at least seven T layers](research/depth/REAL_PAIRED_LIFT_REJECTION.md)
with at most one clean qubit at error $`1/64`$. This lower bound concerns the
complete operator. A first-column preparation may use a different completion.
See the [depth frontier](docs/OPEN_PROBLEM.md#current-status).

<a id="four-principal-results"></a>

## Supporting results and applications

[Results A–D](manuscript/PUBLICATION_SCOPE.md#supporting-results) use different gate sets or workspace budgets.

- **A.** The [exact compiler](docs/COMPILER_THEOREM.md) uses Yuan–Zhang's
  toolkit for every clean budget $`m\ge0`$. With arbitrary one-qubit gates
  and CNOTs, the size and depth upper bounds hold for every parameter tuple.
  Matching lower bounds hold in the worst case over the Hopf-frame family,
  uniformly in the clean-workspace budget.
- **B and C.** The optimal T-count at variable precision holds with
  [sufficient clean work](docs/FAULT_TOLERANT_COMPILER.md) or
  [one clean qubit](research/endpoint/GROWING_SOURCE_COMPILER.md#11-precision-uniform-one-clean-count)
  at the respective width thresholds.
- **D.** [Simultaneous count and depth](research/depth/UNIFORM_SUBTREE_DEPTH.md)
  at variable precision extend the [earlier bound](docs/UNIFORM_PRECISION_DEPTH.md).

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

Changing a marker column can [change the decoded gradient](docs/COMPILER_BOUNDARIES.md#2-two-qubit-global-state-column-counterexample).
[Fixed-decoder QBP](docs/QBP_CONSEQUENCE.md) uses the compiled circuit
and its [actual adjoint](docs/QBP_APPROXIMATION.md). The [state-based supplement](supplements/state_based_qbp/README.md)
changes the decoder. When the new angles are hidden, [Hopf Coherent Updates](https://github.com/GoGoKo699/Hopf-Coherent-Updates/blob/main/science/next-qbp.md)
counts objective calls for the next response.

## Evidence and reproduction

The results are analytic. [Finite checks](docs/VERIFICATION.md) exercise
operator identities and resource accounting at small sizes. There is no
general elementary circuit emitter for the full asymptotic construction.

```bash
python -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python validate.py --quick --quiet
python scripts/certificates/indicator_transfer/verify_signed_clock_alignment.py
python scripts/certificates/indicator_transfer/verify_shifted_key_routing.py
python scripts/certificates/native_depth_frontier/verify_clifford_frames.py
```

For the entire test collection run `python validate.py --jobs 4`.

[Full verification procedure](scripts/README.md#research-validation) · [Research catalogue](research/README.md) · [Audit order](WORKSPACE.md) · [Source map](docs/SOURCE_MAP.md) · [Retrieval index](llms.txt)

Hopf geometry and gradient records originate in
[Hopf-ansatz](https://github.com/GoGoKo699/Hopf-ansatz) and
[Hopf-QBP](https://github.com/GoGoKo699/Hopf-QBP).
The project is currently under collaboration.
Contact Ruge Lin at [gogoko699@gmail.com](mailto:gogoko699@gmail.com).
[Citation metadata](CITATION.cff) · [MIT license](LICENSE)
