# High-precision rotations with exact return of a linear clean bank

The exact dyadic source of R99 can approximate a one-qubit rotation to operator error $`2^{-L}`$, returning $`O(L+1)`$ initialized bits exactly and acting on two arbitrary auxiliary qubits on which the ideal is identity. Rebatching its clean comparator and all-zero trees reduces native T-depth to $`O(1+(\log(L+2))^{2/3})`$ with polynomial T and elementary Clifford counts. The zero-clean promotion of this source still has a separate exact selection cost.

An independent native construction below exactly cubes leakage from an initialized code by using an order-six Clifford on one arbitrary auxiliary. It preserves the intended code polar up to quadratic drift and supplies no nonnative scalar phase.

## 1. R99's exact dyadic rotation source

On the signal and two arbitrary wires take five mutually anticommuting Hermitian Paulis $`P_1,\ldots,P_5`$, with $`P_1=Z`$ on the signal. The first five Jordan–Wigner Majorana Paulis on three wires, conjugated by H on the first, are one choice. Put $`J_i=iP_i`$. For real coefficients $`v=(v_0,\ldots,v_5)`$, the matrix

```math
   M(v)=v_0I+\sum_{j=1}^5 v_jJ_j
```

satisfies $`M(v)^\dagger M(v)=\|v\|_2^2I`$. The coefficients $`\bar v=(\cos(\theta/2),-\sin(\theta/2),0,\ldots,0)`$ give $`R_z(\theta)\otimes I_4`$.

Choose $`m=2L+c_0`$ at a fixed absolute margin. Approximate the first two components of $`2^m\bar v`$ by signed integers $`a_0,a_1`$ of magnitude no greater than the true magnitudes and within $`O(1)`$. Certified lower bounds on magnitudes followed by downward rounding suffice even at ties. The deficit $`2^{2m}-a_0^2-a_1^2`$ is nonnegative and $`O(2^m)`$. Use Lagrange's four-square theorem to write it as $`\sum_{j=2}^5 a_j^2`$. Then $`U'=M(2^{-m}a)`$ is exactly unitary and

```math
    \|U'-R_z(\theta)\otimes I_4\|=\|2^{-m}a-\bar v\|_2\le C2^{-m/2}\le 2^{-L}.
```

This includes the return of both arbitrary auxiliary wires. This is the known [dyadic construction of R99](PROGRAMMED_ROTATION_DEPTH.md#1-an-exact-invariant-clean-source-with-a-short-program).

The sum $`\sum_j|a_j|\le\sqrt2\,2^m+O(2^{m/2})\lt 2^{m+1}`$ is even because $`\sum_j a_j^2=2^{2m}`$. Thus $`U'/2`$ is the uniform average of $`2^{m+1}`$ terms from $`\{\pm I,\pm J_1,\ldots,\pm J_5\}`$. Use $`|a_j|`$ copies of the designated sign and fill the residual with equal numbers of $`+I,-I`$. Place each of the constantly many choices in a contiguous interval of a uniform binary label A.

Use Hadamards on A, controlled selection of the interval's signed Pauli, and Hadamards on A. Compute the constantly many interval threshold flags exactly and reverse them after selection. Selection needs only controlled Paulis and fixed literal fourth-root phases. On A zero this word $`W`$ has accepted block $`B=U'/2`$. Writing $`R_0=I-2|0^{m+1}\rangle\langle0^{m+1}|`$, oblivious amplification $`W R_0 W^\dagger R_0 W`$ has accepted block $`4BB^\dagger B-3B=-U'`$. That block is already unitary and therefore no amplitude leaks. An exact native $`XZXZ=-I`$ removes the fixed minus sign. This is the exact instance of [Vasconcelos Proposition 2](https://arxiv.org/html/2609.34659v1#S3). All temporary comparison and reflection cells are exactly returned. The actual reverse has the corresponding full initialized-isometry guarantee.

## 2. Rebatched tree schedule at linear initialization

With a fixed threshold, an interval state is two bits $`(E,B)`$ indicating equality and strict less than. Concatenate intervals by

```math
       (E_1,B_1),(E_2,B_2)\ \longmapsto\
       (E_1E_2,\ B_1\oplus E_1B_2).
```

Compute each state into fresh zeros by a constant-depth bounded-arity Toffoli word, retaining input states. An all-zero tree uses only the first coordinate after inverting its input bits. Each b-input merge has bounded-arity width $`O(b+1)`$ and depth $`O(\log(b+2))`$.

Let $`u=\max(2,\log_2(m+2))`$, $`b=\lceil 2^{u^{1/3}}\rceil`$ and $`b_0=\lceil 2^{C u^{2/3}}\rceil`$, for a sufficiently large absolute C. First compute bottom intervals of length at most $`b_0`$ in parallel. Use the ordinary trees, copy their interval states, and reverse their temporaries. This costs $`O(m+1)`$ clean cells and depth $`O(\log(b_0+2))`$. If $`b_0\gt m`$ the one bottom interval suffices, with depth at most $`O(u^{2/3})`$.

For each upper round, merge groups of at most b intervals by independently flattening the ordinary exact merge circuits with [Folkertsma–Speelman Theorem 1.1](https://arxiv.org/abs/2612.02413). Their exact returned word takes constant native T-depth and $`W(b)\le {\rm poly}(b+1)2^{O((\log(b+2))^2)}`$ clean cells per group. The fixed C ensures $`W(b)\le b_0`$. There are at most $`\lceil m/b_0\rceil`$ groups in any upper round. Hence their total prepared work is $`O(m+b_0)=O(m)`$ in this case $`b_0\le m`$. Retained interval states are a geometric series and also cost $`O(m)`$; exactly returned scratch can be reused between rounds. The number of rounds is $`O(1+(\log(m+2))/\log b)=O(u^{2/3})`$. Copy the final answer and reverse these circuits by actual inverses. All group T targets are disjoint. Count fanouts by their elementary CNOTs, and safely allow $`O(W(b)^2)`$ elementary Cliffords per group. This gives polynomial counts and the stated depth for the constant number of coherent comparisons and zero reflections inside R99.

Their clean implementation is exact up to a common phase. The product of
its emitted circuit and the original word's actual adjoint returns the
joint input vacuum up to that same scalar. This product is used only to
identify the scalar. Its vacuum matrix entry lies in the native ring, so
its unit-modulus phase is an [eighth root of unity](CLEAN_AWARE_DEPTH_OBSTRUCTION.md#42-exact-dirty-return-and-the-explicit-zero-clean-floor).
A suitable power of the literal Clifford scalar $`(HS)^3=e^{i\pi/4}I`$
restores the phase without depth or workspace overhead in the T ledger.

These threshold and zero-test substitutions are exact. The requested precision affects only the dyadic coefficient and $`m=O(L)`$. Bounded-many exact-code rotations about fixed Pauli axes implement other determinant-one one-qubit unitaries, with error adding on the two arbitrary auxiliaries. A separately prescribed nonnative global scalar is a different contract.

## 3. Exact cubing of leakage, preserving the code polar

Let P be a source's initialized-code projector and $`V`$ the actual native word. Add one arbitrary aux wire r, on which the initial $`V`$ is identity. Use the native order-six Clifford

```math
       C=\omega H S,\qquad \omega=e^{i\pi/4}.
```

Its trace and determinant both equal one, so $`C^2-C+I=0`$. The native scalar $`\omega I`$ is $`T X T X`$. Form

```math
       R=P\otimes I_r+(I-P)\otimes C,\qquad
       V_{\rm new}=V R V^\dagger R V .
```

Here r can start in any state and can be entangled with other wires. Both words commute with C on r. In the eigenfiber $`c\in\{e^{i\pi/3},e^{-i\pi/3}\}`$, $`R=c\,{\rm diag}(c^{-1},1)`$ relative to the code and its complement. Use the cosine–sine decomposition of $`V`$; its block-diagonal endpoints commute with R and cancel in the middle of the expression. A principal plane has core

```math
           \begin{pmatrix}a&-s\\s&a\end{pmatrix},
           \qquad a=\sqrt{1-s^2}.
```

Direct multiplication, using $`c^2-c+1=0`$, gives first column $`(a(1+cs^2),c s^3)^{\mathsf T}`$. Excess complement dimensions contribute no leakage. Thus if $`\lambda=\|(I-P)VP\|\lt 1`$, the new code leakage is exactly $`\lambda^3`$. The principal block's polar drifts by at most $`2\lambda^2`$, since $`|(1+c s^2)/|1+c s^2|-1|\le2s^2`$. This estimate is uniform over the two eigenfibers and hence valid for arbitrary r.

Iterate j times using the same r and R. The leakage is $`\lambda^{3^j}`$; the total polar drift is bounded by $`2\sum_{t\lt j}\lambda^{2\cdot3^t}`$. If the initial complete code error is $`\epsilon`$, the final code polar is still $`O(\epsilon)`$ from the intended code operation while leakage has become $`\epsilon^{3^j}`$ or less. An exact comparison extension, chosen as the two diagonal block polars, differs in full norm by $`O(\lambda^{3^j})`$ and has this same principal polar. There is no synthesized $`\pi/3`$ phase, and the code scalar has no auxiliary-dependent factor at zero leakage.

For $`P=[A=0^k]`$, compute a clean predicate flag by the rebatched exact zero tree, apply the constant-size controlled C on r when the flag is zero, then reverse the predicate. A controlled H is controlled Z conjugated by an unconditional native $`\pi/4`$ Pauli-axis rotation; controlled S is the three-parity native phase word; controlled $`\omega`$ is T on the flag. Every scratch bit returns on arbitrary A and r if it was initialized. Treat that scratch as part of one common clean code throughout the recursion. If initialized scratch is unavailable, the retained dirty conjunction costs $`O(\log(k+2))`$ native depth. For $`\lambda\le2^{-L}`$, $`k=O(L)`$, and any fixed desired larger leakage exponent $`C_1 L`$, only a constant $`3^j`$ actual source visits are required. This matters for promotion proofs that sum exponentially many off-code perturbations while comparing only the selected active code's logical operation.

## 4. Remaining resource barrier and replay

[Existing dirty promotion](DIRTY_PROMOTION_OF_CLEAN_QUERIES.md) of a rotation with $`\Theta(L)`$ initialized source bits still uses exact conjunctions of length $`\Theta(L)`$ and returns their arbitrary keys at $`O(\log L)`$ native depth. The rebatched tree uses supplied clean cells and does not accelerate these dirty key tests. No general one-clean frame bound is changed.

Run the [finite replay](../../scripts/certificates/sparse_frames/verify_exact_return_linear_clean.py) from the repository root.

```bash
OPENBLAS_NUM_THREADS=1 python -B scripts/certificates/sparse_frames/verify_exact_return_linear_clean.py
```

The replay checks 720 dyadic unitaries and their exact LCU/OAA normalization, plus 480 leakage-cubing recurrences with random block-diagonal endpoints. The analytic proofs do not depend on these tests.
