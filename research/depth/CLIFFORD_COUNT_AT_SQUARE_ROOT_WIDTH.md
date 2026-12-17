# Exact Clifford interlayer resynthesis at square-root width

[General native construction](ALL_PRECISION_LINEAR_DEPTH.md) · [Depth frontier](../../docs/OPEN_PROBLEM.md)

## Claim

A q-wire coherent Clifford+T word with t T or T-dagger gates admits a replacement word for the same literal full-space unitary with at most the same physical T-depth, identical T-count and wire allocation, and

```math
 G=O\!\left(\frac{q^2+qt}{\log_2(q+2)}\right)
```

elementary H, S and CNOT gates. The hidden constant is absolute. There is no initialized workspace and no measurement in the replacement.

For either complete Hopf-frame family at fixed error 1/64, [the R96 construction](ALL_PRECISION_LINEAR_DEPTH.md) then gives simultaneously one clean bit, dirty width O(sqrt(N)), T-count O(sqrt(N)), Clifford count O(N/n), and native depth O(log n). For every fixed square-root width and T-count cap, a worst-case real frame, and hence a worst-case phase-dressed frame, requires Ω(N/n) elementary Clifford gates even with arbitrary native depth. Thus the Clifford-count order is sharp at this allocation. Applying the same resynthesis to the [signed-clock construction](SHIFTED_KEY_ROUTING.md#5-final-normalization) preserves its sublogarithmic upper bound.

## Rectangular binary elimination

Let q be the number of physical wires and let B be a q by k binary matrix of full column rank k. A CNOT row-operation word sends B to the first k coordinate columns using O(q + qk/log(q+2)) gates. For q above a fixed constant, use blocks of up to u=floor(log₂(q)/2) columns. With earlier pivot rows left in place, all remaining rows are zero in earlier pivot columns. Within the current block eliminate duplicate nonzero u-bit row patterns by XORing one representative into each other row of that pattern. This costs at most q CNOTs. At most 2^u−1 nonzero patterns remain. Pivot, swap and eliminate below the current block using O(u 2^u + u) row operations. All unfinished columns remain available in those same rows. The assumed rank guarantees pivots. Across blocks the cost is O(q ceil(k/u)); the reduced matrix consists of an invertible k by k upper triangular part and zero remaining rows. An ordinary optimal-order linear reversible synthesis on those k wires removes the top part in O(k²/log(k+2)) further CNOTs. This is O(qk/log(q+2)), by monotonicity of x/log₂(x+2). The case k=0 needs no gates, and bounded q can use elementary elimination.

The same bound applies to a cross-bank shear from k controls to at most q targets. In each column block, group target rows by the same nonzero coefficient pattern. For each group with representative r, add the old representative target to the other targets, add the at-most-u control parity into r, then repeat the first additions. The unknown old value cancels. Each block takes at most 2q+u2^u CNOTs, no extra wire and no initialized input.

The full-rank linear reversible theorem being used is Patel, Markov and Hayes, [Efficient Synthesis of Linear Reversible Circuits](https://arxiv.org/abs/quant-ph/0302002). For a full arbitrary Clifford use Aaronson and Gottesman, [Improved Simulation of Stabilizer Circuits](https://arxiv.org/abs/quant-ph/0406196), Corollary 9.

## One large band

Absorb all interlayers forward as a terminal Clifford and chronological bands of T rotations about transported signed Pauli axes. Each band's axes form an independent commuting signed list. To implement a list of k such axes on q wires, work with its symplectic X and Z column blocks.

1. Choose a basis of the generator span in classical preprocessing so that the first r generators have independent X columns and the others have X column zero. Concentrate the first r X columns on the first r wires using rectangular elimination. The CNOT frame acts on Z by the inverse transpose. Isotropy forces the pure-Z columns to vanish on these first r wires.
2. Use a second CNOT frame on the tail, acting by its inverse transpose on Z, to concentrate the pure-Z coordinates on the next k−r wires. The X block stays fixed.
3. For the r generators with X columns equal to the first r units, cancel their Z components by a symmetric diagonal Clifford shear. The first r by r part is symmetric from isotropy, so it is a Clifford restricted to r wires and costs O(r²/log(r+2)). Cross terms from the first r wires to the tail are a CZ rectangle. Hadamards on the tail turn them into the paid cross-bank CNOT shear. Choose the tail by tail part zero. Pure-Z generators are unaffected by this shear.
4. Hadamards on the first r wires put the entire original list in the first k Z coordinates. Use a k-wire reversible linear map on these coordinates to name every original listed axis, and at most k signed X corrections to remove any signs. The mathematical generator basis change in step 1 was never performed on data. The resulting Clifford sends the original signed axes individually to Z_1 through Z_k.

The total for the change of basis and actual inverse is O(q + qk/log(q+2)). Apply each T or T-dagger on its distinct physical site between them. Literal phases match, since this is equality by conjugation of the one-qubit T operator, including its scalar.

## Many small bands

Set u_*=max(1,floor(q/log₂(q+2))). A band with more than u_* axes costs O(qk/log(q+2)) by the preceding argument. On every interval between such bands, greedily pack consecutive whole bands into blocks with at most u_* total axes. Adjacent blocks in one interval whose boundary was made by the greedy cutoff have total size greater than u_*, so the number of small blocks is O(1+t/u_*), including the large-band separators.

For a block with k total transported axis occurrences, there is one common CNOT frame on all q wires in which all of its axes live on at most min(q,2k) wires. This statement does not require axes from different chronological bands to commute. Use rectangular elimination to concentrate the span of all X columns on r≤k coordinates. Now concentrate the span of the resulting Z tails on at most k additional wires, by the inverse transpose of a tail-only CNOT frame. No X component changes in the second step. The frame and its actual inverse cost O(q + qk/log(q+2)). In its small active register, each band of k_j axes can be put onto distinct Z sites by ordinary partial isotropic elimination in O(k k_j) gates. One way to obtain the latter bound is to reduce one generator at a time: use local H and S to make its Pauli support Z-only, use fan-in CNOTs to move that parity to its pivot, and clear the formerly processed Z entries of the remaining generators by classical basis operations. All remaining axes commute with the pivot so have zero X there. At the end use an invertible k_j-wire CNOT map to restore their individual labels and X corrections for their signs. Inverse each frame around the associated physical T band. The cost inside the block is O(k²)≤O(u_* k), and summing gives O(qt/log(q+2)). Adding all shared-frame overheads gives O(q+qt/log(q+2)). The terminal Clifford adds O(q²/log(q+2)).

To preserve the exact phase of the terminal Clifford, compare an exact native Clifford representative with the same signed Pauli automorphism. Their quotient is a scalar γI. Any H/S/CNOT amplitude with h Hadamards is (a+ib)/2^(h/2) for integers a,b, by the computational path expansion. Unit modulus yields a²+b²=2^h, so for h≥2 both integers are even and one can reduce recursively to h=0 or 1. Thus γ is an eighth root of unity. A known correcting power of (HS)^3=exp(iπ/4)I on one existing wire costs at most 42 elementary Cliffords. This also shows why projective synthesis in the cited theorem creates no T-depth or literal-phase defect.

## Matching lower bound and implications

For any binary string of length N/2, set the deepest rotation in each independent two-row block to either zero or π and all prior rotations to identity. This is an exact real sign frame with a literal ±I on each block. Two different strings give operators at distance two, so a single initialized implementation with error 1/64 cannot serve both. Phase-dressed frames include them.

Pad circuits at smaller allocations to q_max=n+1+ceil(K sqrt(N)) to count all accepted widths at once. For fixed K, each elementary Clifford or T/T-dagger gate has O(q_max²) possible labels including its ordered physical sites, and a bounded alphabet of types. Therefore circuits with at most G Clifford and t T gates number at most 2^{O((G+t+1)log(q_max+2))}. Covering the 2^(N/2) sign frames requires G+t=Ω(N/n). For any fixed C_T, its cap C_T sqrt(N) is little-o(N/n), proving G=Ω(N/n) for some target, even with no depth cap. This is information about the elementary gate record only. It forces no sequential T layers. Independently, a count lower of Ω(sqrt(N)) allows Θ(sqrt(N)) T gates in one physical layer at this width and gives only a constant-order depth bound.

The resynthesis means that at the stated width and T cap, the requirement of a fixed C_G N does not further restrict which targets can be realized at any given physical T-depth, for sufficiently large n. Any circuit obtained without charging Cliffords has an exact replacement costing O_{K,C_T}(N/n). This isolates the mathematical depth question from elementary Clifford synthesis while strengthening its simultaneous ledger.

## Arbitrary pure-state preparation at fixed accuracy

Let $`N=2^n`$ and fix vector-norm error $`0\lt\eta\le 1/64`$ independent of n. Every complex n-qubit pure state admits a measurement-free Clifford+T preparation using $`O_\eta(\sqrt N)`$ T gates and $`O_\eta(N/n)`$ total elementary gates in the same circuit. It starts from all zeros, uses $`O_\eta(\sqrt N)`$ initialized ancillas and returns them exactly to zero. This answers the simultaneous-count question in the Discussion of [Gosset, Kothari and Wu (GKW), *Quantum state preparation with optimal T-count*](https://arxiv.org/pdf/2411.04790v3#page=7).

GKW Theorem 1.1 supplies a circuit on $`q=n+a`$ wires with $`a,t=O_\eta(\sqrt N)`$. Its output is exactly $`|\widetilde\psi\rangle|0^a\rangle`$ with $`\|\widetilde\psi-\psi\|_2\le\eta`$. Pad to $`q=\Theta_\eta(\sqrt N)`$ if needed. The [interlayer resynthesis above](#claim) implements the identical unitary with the same t and $`O((q^2+qt)/\log(q+2))=O_\eta(N/n)`$ elementary Clifford gates. Adding t preserves the total order.

Both orders are worst-case optimal. GKW Theorem 4.1 gives the T-count lower bound. For total gates, any s-gate word touches at most $`2s`$ ancillas. Relabel them by first use, so at most $`2^{O((s+1)\log(n+s+2))}`$ words of length at most s remain over the fixed elementary alphabet. Each pure output covers at most $`\eta^{2(N-1)}`$ of Haar measure. Indeed, vector error at most $`\eta`$ implies squared overlap at least $`1-\eta^2`$, whose Haar tail is $`(\eta^2)^{N-1}`$. Covering all states forces $`s=\Omega(N/n)`$, even with arbitrary initialized workspace.

## Reproduction

From the repository root, run:

```bash
OPENBLAS_NUM_THREADS=1 python -B scripts/certificates/native_depth_frontier/verify_clifford_frames.py
```

The [certificate](../../scripts/certificates/native_depth_frontier/verify_clifford_frames.py) checks rectangular shears, exact signed-axis localization, complete small words and their actual inverses, and the literal scalar correction. The asymptotic gate count follows from the blocking argument.
