# Approximate dirty return limits fresh directions in every native bank

Absorb the Clifford walls into one final Clifford $C$. Let $L_j$ be the span of the independent commuting transported axes of actual native bank $j$. Let $S_j$ be the sum of the spans of every other bank. There are $n$ logical qubits, $b$ arbitrary dirty qubits and $k$ initialized clean qubits. Suppose the complete initialized-isometry operator error is at most $1/64$.

The [three-layer distribution theorem](THREE_BULK_BANK_RETURN.md) uses this estimate as its last cross-pairing bound.

For each bank form $S$ by enlarging $S_j$ with the two clean stabilizer direction spaces, in the input chart and the output chart pulled back through $C$. This costs at most $2k$ dimensions. Let $H$ be any full-rank check matrix for the preimage of $L_j\cap S$ in the actual bank-axis coordinates. Write $c_i$ for its columns. Then

```math
g_j=\dim\mathrm{span}\{c_i c_i^{\mathsf T}\}_i\le n+k.
```

In particular

```math
\dim(L_j/(L_j\cap S_j))\le n+3k.
```

Both statements allow arbitrary depth, arbitrary dirty width, arbitrary Clifford walls and every assignment of actual ±T orientations. A bank in the span of all the other banks makes the condition vacuous. Wide echoes and several transverse full banks can have this property, leaving the unrestricted asymptotic depth gap open.

## 1. Exact Walsh norm inside the allowed axis cosets

Fix a bank j and use its independent physical axis coordinates, r in all. A Pauli label has an r-bit activity vector δ given by its symplectic pairings against these axes. The Pauli conjugation transfer of the bank breaks into orbits formed by adding any subset of active axes. An orbit has 2^|δ| labels, and the transfer on it is the normalized Walsh transform up to diagonal row and column signs. This follows by tensoring the X,Y-plane π/4 rotations in the native chart. The activity vector is constant in each orbit.

An S-coset cuts an orbit into an empty set or a translate of T=ker(H restricted to δ), considered inside the activated coordinate space F₂^δ. A block from one source S-coset to one destination S-coset, when both are nonempty, has rows and columns indexed by T. Translations affect only row and column signs. After removing those signs its entries are 2^(−|δ|/2)(−1)^(x·y). Its product against its transpose has entries

    2^(dim(T)−|δ|) [x+x' in T∩T^⊥].

It is an array of all-ones blocks of size 2^dim(T∩T^⊥). Thus the restricted transfer has exact operator norm

    2^(−λ(δ)/2),   λ(δ)=rank(H diag(δ) H^T).

Indeed the row span of H restricted to δ is T^⊥. Pulling its dot pairing back to the row generator space preserves rank, so λ equals dim(T^⊥)−dim(T∩T^⊥). This also checks the exponent obtained from the matrix of all-ones blocks. No path absolute sums are used.

## 2. The dirty family has a sharp joint activity bound

For each dirty Pauli P, with identity on the logical qubits, put A_P=2^(k/2) JPJ†. These are unit orthonormal vectors in physical normalized Hilbert–Schmidt norm. For any unitary U on the physical system, evolve this entire family to U A_P U†. Choose any r independent commuting Pauli axes, not necessarily axes of U. The squared mass of its Pauli-vector decomposition on a specified activity pattern δ, averaged over all 4^b dirty P, obeys

    average_P ||Proj_δ(Ad_U A_P)||_(2,τ)^2 ≤ min(1,2^(n+k−r)).
    (1)

To prove this, write Q_w for the product of the commuting axes selected by w∈F₂^r, choosing literal Hermitian representatives. The activity projector on the operator Hilbert space is the Fourier sum 2^(−r) Σ_w (−1)^(δ·w) Ad_(Q_w). Define F_w=J† U† Q_w UJ. The normalizations give

    ⟨Ad_U A_P, Ad_(Q_w) Ad_U A_P⟩ = τ_(n+b)(P F_w P F_w†).

Averaging this over P is a full dirty Pauli twirl on F_w. Its value is the nonnegative squared normalized Frobenius norm of the logical operator obtained by normalized partial trace of F_w over the dirty qubits. Thus the mass for any δ is at most the mass at zero, where the Fourier signs are all positive.

Let Π_x be the joint eigenprojector of the commuting physical axes for x∈F₂^r, and set M_x=tr_dirty^norm(J† U† Π_x UJ). These are positive logical effects, sum to I, and each has ordinary logical trace at most 2^(n+k−r), since Π_x has physical rank 2^(n+b+k−r). The normalized partial traces of F_w are exactly the Fourier transforms of M_x. Parseval gives the activity-zero mass as Σ_x τ_n(M_x²). This is bounded by max_x ||M_x|| ≤min(1,2^(n+k−r)), proving (1). The bound is stronger than ambient dimension counting on the physical operator Hilbert space, which would lose 4^(n+k) rather than 2^(n+k) against uniformity of the activity patterns.

## 3. Enforce all dirty probe overlaps through this bank

If V meets initialized-isometry error ε, every A_P has ideal output A_P. The actual and ideal conjugated operators differ by at most 2ε in normalized Hilbert–Schmidt norm, by expanding the two isometry factors and normalizing their common rank. Their real overlap is at least c=1−2ε².

Transport A_P to the input face of j using the actual prefix and to the output face using the actual inverse suffix including C†. Call these unit vectors u_P and v_P. Each u_P is supported in one affine S-coset because the clean-projector Pauli labels form a k-dimensional linear set, and all paths from other banks can only add labels in their own spans. The same holds for v_P, with the other clean projector pulled back through C. By return ⟨v_P,Ad_(R_j)u_P⟩≥c for every P.

Let G be the activity patterns with λ(δ)=0. This is a binary linear subspace, since it is the kernel of the map δ↦Σ_i δ_i c_i c_i^T. It has 2^(r−g_j) patterns. The bank preserves every activity orbit, and by Section 1 the restricted norm is at most 1 on G and at most a=1/√2 outside G. If x_P and y_P are the squared masses of u_P and v_P on G, then

    c ≤ sqrt(x_P y_P)+a sqrt((1−x_P)(1−y_P))
      ≤ a+(1−a)(x_P+y_P)/2.

The first step includes a Cauchy–Schwarz sum over disjoint orbits. By (1) the mean of each mass is at most min(1,2^(n+k−g_j)). Hence

    c ≤ a+(1−a) min(1,2^(n+k−g_j)).

If g_j>n+k, this would require ε≥sqrt((1−1/√2)/4), approximately 0.270598, so it excludes the claimed regime. It also proves for each P that the mass outside G on either face is at most 4ε²/(1−1/√2). Finally the diagonal of c_i c_i^T is c_i, so g_j≥rank(H). Removing the two clean spans can increase the quotient dimension by at most 2k. This proves both bounds.

There are two useful scope refinements. Any logical spectators on which the prescribed W acts as identity can be included in the arbitrary returned subsystem, reducing n in the estimate to the number of active logical bits. Also, one can enlarge S by the logical Pauli spans at both ends and then run the same proof over the full initialized logical-and-dirty Pauli basis. The input probe is then P and the paired output is W P W†. Both supports still lie in one S-coset after including the logical spans, since W acts trivially on the dirty factor. The average activity mass is invariant under an orthonormal change of basis of initialized operators, so (1) applies to the W-conjugated output basis as well. In (1) the logical partial trace is now a scalar, and the result strengthens to g_j≤k in this larger quotient. In particular at zero clean there is no novelty outside the other banks and the two logical Pauli spans.

## 4. The two-bank and fixed-prefix consequences

A two-bank circuit has S_j equal to its other bank's span. Thus exact or approximate dirty return at error 1/64 forces the span intersection to have codimension at most n+3k in either bank. This excludes arbitrarily wide transverse two-bank words even at fixed approximate error. It uses the same two physical banks without an artificial width or independent-layout assumption.

For two choices of final bank from a shared arbitrary fixed prefix, both of which approximately return dirty inputs, the relative word has exactly those two physical T bands and initialized error at most 2ε. Its terminal Clifford may be arbitrary. The same threshold applies here, so both axis spans again differ by at most n+3k directions. This comparison concerns the relative pair of final banks, regardless of the number of layers in the shared prefix.

## Reproduction

From the repository root run [the focused replay](../../scripts/certificates/three_bank_return/verify_all_bank_novelty.py).

```bash
OPENBLAS_NUM_THREADS=1 python -B scripts/certificates/three_bank_return/verify_all_bank_novelty.py
```

The replay checks constrained Walsh singular values, quadratic-feature dimensions and joint activity from arbitrary evolved dirty Pauli probes. The all-size statements follow from the exact operator norm and positive logical-effect argument above.
