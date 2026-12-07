# Native depth of a basis-preserving joint dirty-key lookup

A selected payload swap already includes the full select predicate in one output-bit transition. A phase-only selected center includes the same predicate in its relative phase. The arguments below apply directly to these combined operators, even if they are resynthesized without separately computing a flag. They give a logarithmic depth barrier for a schedule that maps a returned computational basis to another such basis after every physical T layer. Arbitrary dirty width and arbitrary Clifford coordinate charts at the boundaries are allowed. A separate result rules out exact zero-key coverage by at most k fixed computational affine charts for k-bit keys.

## The operator that must be implemented

The exact priority predicate in the geometric source promotion is

```math
 a_i=[A_i=0^k],\qquad j=\bigoplus_i i a_i,\qquad v_i=[j=i]a_i.
```

Here the A_i are arbitrary dirty k-bit key words. At most one v_i is one on every key tuple. Let S be the complete swap of the primary payload into this selected slot when it exists. It is identity otherwise. Its physical implementation may move keys and dirty work during execution. For a fixed literal Pauli-axis angle $`\phi`$, let $`C`$ be the joint selected center that applies $`e^{i\phi B}`$ to the selected slot payload, where B is its specified Hermitian Pauli, and is identity on no-hit tuples. R100 uses the swap, source, center, source inverse and swap inverse in a conjugation to implement a selected payload operation. R104 repeats the selected mechanism in an additional dirty-key frame to close the uncovered sectors. The constructions appear in the [geometric chunk schedule](GEOMETRIC_CHUNK_DEPTH.md) and the [exact key cover](EXACT_KEY_COVER_PRECISION.md).

Fix every key except A_i to one specified nonzero word. Then v_i is exactly $`[A_i=0^k]`$, even when i is the zero index. On this restriction take one primary payload bit zero and its partner in slot i one. The corresponding output bit of S is $`[A_i=0^k]`$. For C, take a +1 payload eigenvector of B in the native Clifford chart diagonalizing that fixed Pauli. Its relative phase is $`\exp(i\phi[A_i=0^k])`$. These restrictions follow by testing the guarantee on individual arbitrary basis columns. The circuit still has its original initialization budget. The same restrictions apply to a joint reversible XOR swap or selected diagonal phase batch that exposes the nominated coordinate. They do not apply after an exact multi-chart repair has eliminated the predicate from the final operator.

## One native layer and a returned basis

Let J append any number of zero bits. A returned basis in a fixed Clifford chart F is the set of rays $`FJ|x\rangle`$ for all computational labels x. Intermediate basis charts may differ from one boundary to the next. Consider a native one-T-layer segment in its input and output charts, so its actual word U is a Clifford, one physical layer of T/T† gates, and a Clifford. Suppose

```math
 UJ|x\rangle=\lambda\,\omega^{g(x)} J|P(x)\rangle,
 \qquad \omega=e^{i\pi/4}.
```

The phases relative to one origin indeed lie in $`\mu_8`$, as shown below. The coordinate functions of P have binary degree at most two. The multilinear exponent g over $`\mathbb Z/8`$ also satisfies a sharper weighted constraint:

| Coefficient of a degree-j monomial | When it must vanish |
|---|---|
| mod 2 | j > 1 |
| mod 4 | j > 3 |
| mod 8 | j > 5 |

To prove the label claim, conjugate each logical output $`Z_a`$ by U. The result is a Clifford because a physical T band sends any Pauli to a Clifford under conjugation. That Clifford preserves the occupied code and is diagonal on its whole basis with eigenvalue $`(-1)^{P_a(x)}`$. A physical Clifford preserving this code induces a Clifford on its logical qubits by preserving the stabilizer group and its normalizer. The phase sign of a diagonal Clifford has binary degree at most two. This can also be seen by conjugating one input X, which makes each first difference an affine sign.

For the phase claim use $`U X_a U^\dagger`$ instead. On the code it maps $`P(x)`$ to $`P(x+e_a)`$, with phase $`\omega^{g(x+e_a)-g(x)}`$. It is a monomial Clifford there. Its literal phase in the argument y=P(x) has form $`\omega^{c+2\ell(y)+4q(y)}`$, with $`\ell`$ integer linear modulo four and q of binary degree at most two. Indeed conjugation by the actual native caps makes $`U X_a U^\dagger`$ a literal Clifford. Any nonzero computational matrix entry of an elementary H/S/CNOT word has form $`(a+ib)/2^{h/2}`$ with integers a,b and fixed H count h. Unit modulus leaves an eighth root by repeatedly dividing the integer equation $`a^2+b^2=2^h`$ by four when h≥2. Its induced code phase therefore also has the literal eighth-root form. Ratios across each edge of the input Boolean cube imply the asserted relative phase lattice. The common phase $`\lambda`$ remains explicit.

Substituting the quadratic coordinates of P, the mod-4 integer lift of a binary polynomial of degree two has integer degree at most four. This follows by expanding XOR as a sum with coefficients $`(-2)^{j-1}`$ on terms involving j summands. Consequently the first difference of g has mod-2 degree zero, mod-4 degree at most two, and mod-8 degree at most four. Evaluate each first difference at $`x_a=0`$. In the unique integer multilinear interpolation on the Boolean cube, this reads exactly the coefficients of g involving that variable. This proves all three coefficient restrictions.

There is a stable variant of the basis hypothesis. If each stage's output is at vector distance strictly less than $`2\sin(\pi/16)`$ from its intended basis ray on every code input, then the actual stage already maps that code basis to exactly those output rays. In fact the probability of the intended column exceeds $`(1+1/\sqrt 2)/2`$, hence each targeted output Z bit has signed expectation strictly exceeding $`1/\sqrt 2`$. Its pullback is Clifford. A computational diagonal entry of a Clifford has modulus zero or $`2^{-t/2}`$ for integer t by the flat support of stabilizer columns. Thus the magnitude is one and the measured bit is exact. This applies to each output coordinate including the clean coordinates. At every stage in this radius the label action is exact.

## Compose the actual stages and price the joint lookup

For d≥1 such chronological stages, the final Boolean label has degree at most $`2^d`$. Let G be the final phase exponent relative to one input column. Its degree modulo two, four and eight is at most

```math
  2^{d-1},\qquad 3\,2^{d-1},\qquad 5\,2^{d-1},
```

respectively. To check this, after j−1 stages the binary label degree is at most $`D=2^{j-1}`$. The one-stage exponent contributes a sum of degree-one terms with arbitrary coefficients, degree-at-most-three terms with even coefficients, and degree-at-most-five terms with coefficients divisible by four. For the modulo-eight calculation, the first terms use the integer lift of an input bit to degree at most 3D. The even terms use the lift modulo four, where only one pairwise carry may survive over all factors after multiplying by two, giving degree at most 4D. The terms with coefficients divisible by four need only the binary lift, giving degree at most 5D. Modulo four only the first two groups survive and give at most 3D. Modulo two only the first survives and gives at most D. Sum the stage exponents on the actual intermediate labels and keep their constant phases.

The zero-key predicate has degree exactly k. Thus approximating the complete selected swap with operator error less than $`\sqrt2`$ forces $`2^d\ge k`$ in this schedule class, because a wrong deterministic output label is orthogonal to the target column. For the phase-only center and operator error below $`\sin(\pi/8)`$, the relative phase of any two correctly labeled columns is rounded exactly on the eighth-root lattice, since its distance from the target ratio is at most twice the operator error. For $`\phi=\pm\pi/4`$, the low phase bit gives $`2^{d-1}\ge k`$. A selected $`\pm\pi/2`$ center gives $`3\,2^{d-1}\ge k`$, and the literal selected sign gives $`5\,2^{d-1}\ge k`$. A common literal circuit phase cancels in the two-column comparison. For the precision source with k=Θ(L), the same $`Ω(\log L)`$ depth lower bounds apply to a resynthesis of the selected word within this basis-transition class. The [finite-accuracy zero-test](EXPANDER_ZERO_REFLECTION.md) uses nonmonomial intermediate states and lies outside this class.

## Exact no-hit inputs for several fixed affine key charts

Let r computational affine changes of coordinates be fixed on one arbitrary bank of w bits. Each chart uses h disjoint k-bit keys in those new coordinates. Add spectators if necessary. If r≤k, every such family leaves a common no-zero input. Quantitatively the fraction of basis inputs for which no chart has a zero key is at least

```math
 \left(1-2^{-\lfloor k/r\rfloor}\right)^{rh}.
```

For each key block let $`L_{i,j}`$ be the span of its k linear check vectors in the original coordinates, omitting the affine constants for now. Within one chart these spaces are independent because the affine map is invertible. Put $`t=\lfloor k/r\rfloor`$. Select t independent representatives from every block, independent also across charts. The binary subspace transversal criterion applies to the list with t copies of each block. Any sublist involving $`b_i`$ blocks from chart i has span dimension at least $`k\max_i b_i \ge t\sum_i b_i`$, at least the number of listed copies. For a self-contained proof of the criterion, induct on the list length. If a nonempty proper sublist is tight, select its representatives, then quotient by its span and apply induction to the rest. The quotient dimension inequalities follow by adjoining that tight sublist to each remaining sublist. If none is tight, pick a nonzero vector from the last subspace and quotient by its line. Each remaining proper sublist loses at most one dimension and had slack at least one. This proves the selection.

The resulting rt h affine test bits are jointly independent and uniform on a uniformly counted input, regardless of their sign offsets. In every represented block the event that at least one of its t selected tests differs from its zero-key value guarantees that the whole key is nonzero. The product probability gives the bound. This remains an operator obstruction to exact coverage, since every basis input counted above is fixed by all ideal selected recoveries while no recovered payload operation was applied. The number of available dirty slots can be arbitrarily large. The result concerns computational affine charts sharing one computational basis. Noncommuting Clifford charts and nonlinear coherent tilings require different arguments.

## Remaining constructive step

For the existing fast many-clean precision rotation, the external key length is Θ(L). Its selected swap, selected center, and the actual inverse therefore carry a uniform exact or exponentially accurate predicate on k arbitrary bits. All layers in a basis-preserving rewrite fall under the degree test. A suitable next mechanism can use genuinely nonmonomial intermediate work within the selective operation or compile the full two-chart recovery with its no-hit sectors removed. The affine calculation explains why adding a constant number of computational linear remappings of the same bank does not supply exact coverage. A joint spectral comparison whose completed operator has an input-independent label and phase is outside these restrictions.

## Reproduction

Run `OPENBLAS_NUM_THREADS=1 python -B scripts/certificates/returned_sign_profiles/verify_dirty_key_joint.py` from the repository root. The replay compares one-band phase and permutation data on finite fixtures, composes randomized basis-transition stages, and tests the affine no-hit count. The lower bounds are the all-size arguments above.
