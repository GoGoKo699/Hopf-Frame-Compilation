# Hard complete frames need square-root T-count outside every three layers

At initialized-isometry error $1/64$, for every fixed square-root T-count cap and all sufficiently large $n$, there are real complete Hopf frames for which every implementation must use $\Omega(\sqrt N)$ T gates outside every choice of three actual physical T layers. The same hard targets belong to the phase-dressed family with trivial row phases. The constant depends on the T cap. Dirty width, elementary Clifford count, and the remaining T-depth are unrestricted in this lower bound. A fixed number of layers can accommodate this count in the square-root width model.

For any prescribed returned logical unitary on $n$ qubits, with $k$ clean bits and $\varepsilon=1/64$, let $s$ count the T occurrences outside three specified physical layers. Write $a$ for half the rank of the symplectic pairing on the total transported axis span. Then

```math
\begin{aligned}
a &\le 4n+6k+5s+3\Delta,\\
\Delta
&=\left\lfloor
\frac{k\ln 2+2s\ln\gamma-\ln(1-2\varepsilon^2)}{-2\ln c}
\right\rfloor,\\
c&=\cos(\pi/8),\qquad \gamma=\cos(\pi/8)+\sin(\pi/8).
\end{aligned}
```

With one clean input and only three layers this gives $a\le4n+18$. The bound allows arbitrary relative axis charts, terminal Clifford support and empty selected layers.

## 1. Trace comparison across the middle actual band

Absorb the Clifford walls into one final Clifford C. Write the physical word as

    V=C A₃ R₃ A₂ R₂ A₁ R₁ A₀,

where R_i are the three chosen physical bands in chronological order and A_i consist of all remaining T rotations. Denote their axis spans by L_i. Let P be a dirty Pauli commuting with every transported axis in A₀, a linear restriction of codimension at most s. Then K₁=R₁ P R₁† is a Hermitian Clifford, and A₀ cancels in the full conjugation of P.

On the initialized output code, VPV† differs from P in operator norm by at most 2ε by using the actual inverse against the ideal returned isometry. Therefore the real, normalized occupied trace of P† VPV† is at least 1−2ε². Expand the occupied projector as the 2^k clean Pauli terms, remembering the normalization of the code rank. This trace is exactly

    Σ_z τ(Q_z A₃ R₃ A₂ R₂ A₁ K₁ A₁† R₂† A₂† R₃† A₃†),
    Q_z=C† Z_clean^z P† C.

Expand the thin rotations in A₁,A₂,A₃ and their adjoints as two Pauli terms. The sum of coefficient magnitudes is at most γ^(2s), with the literal global roots included. On each branch move R₃† and R₃ together by cyclicity around the product of Pauli factors and Q_z which they enclose. Because a native band sends any Pauli to a Clifford under conjugation, the whole enclosed result is a Clifford. The A₂ branch factors remain Paulis. Factors from A₁ to the two sides of K₁ give a Clifford K' with the same binary symplectic map as K₁. Thus each remaining branch is the normalized overlap of a Clifford with R₂ K' R₂†, up to its known scalar. The only still non-Clifford factors in this trace are the two actual copies of R₂.

Let r=dim L₂ and δ(P)=dim((L₂+S_{K₁}L₂)/L₂). Moving K' across the inverse copy gives 2r actual ordered Pauli turns with axis rank r+δ(P). The [chronological dual stabilizer-overlap bound](#chronological-overlap) gives absolute normalized overlap with any Clifford at most c^(2δ(P)): a word of t rotations and binary axis nullity κ has stabilizer Choi overlap at most c^(t−2κ). Here κ=r−δ(P). Applying it to every thin branch and every clean projector term gives

    1−2ε² ≤ 2^k γ^(2s)c^(2δ(P)),

so δ(P)≤Δ for every retained dirty P. The thin expansion is used only at its explicit exponential coefficient cost. Its logarithm enters the bound linearly as O(s). No uncontrolled unsigned native path expansion is involved.

## 2. The outside-to-middle cross ranks are small

Let a_i be the actual independent axes of R₁ and let b_i=⟨a_i,·⟩ restricted to L₂. For δ_i(P)=⟨a_i,P⟩, the symplectic part of the Hermitian Clifford K₁ satisfies

    (S_{K₁}−I)v = Σ_i δ_i(P)⟨a_i,v⟩a_i.

This follows from the commuting quarter-turn symplectic transvections triggered by an anticommuting first-bank axis. The map from L₂ into the ambient space modulo L₂ has rank δ(P). Further compose it with pairing against L₂. This is well defined on the quotient since L₂ is isotropic, and yields the symmetric matrix

    Σ_i δ_i(P) b_i b_i^T

of rank at most Δ.

Let g₁₂=rank⟨L₁,L₂⟩ and choose g₁₂ independent b_i. Before the A₀ commuting restriction, the image of the dirty Pauli space under first-bank activation has codimension at most n+k. Indeed the orthogonal complement of the symplectic dirty space is a nondegenerate symplectic space of dimension 2(n+k), and its intersection with isotropic L₁ has dimension at most n+k. The A₀ requirement costs at most s further dimensions. In this activation code set all coordinates except the chosen g₁₂ to zero. The remaining linear code has dimension at least g₁₂−n−k−s. Choose an information set for that code, and take a word equal to one on its information set. In a basis in which the selected b_i are distinct coordinate vectors, the displayed symmetric matrix has rank equal to the word's full weight, hence at least g₁₂−n−k−s. Thus g₁₂≤n+k+s+Δ. Apply the same argument to the actual inverse, which has the same initialized accuracy against W†, to get g₂₃≤n+k+s+Δ.

## 3. Close the outer pairing and count hard frames

The [all-bank novelty bound](ALL_BANK_NOVELTY_RETURN.md) makes L₁ lie inside the sum of all other native spans, modulo at most n+3k dimensions. Pairing that sum with L₃ kills the part in L₃ itself, charges at most g₂₃ for L₂, and costs at most s for all thin spans. Therefore g₁₃≤n+3k+g₂₃+s. On the sum of the three selected spaces the symplectic half-rank is at most g₁₂+g₂₃+g₁₃, by summing off-diagonal block ranks. Adding all thin axes increases the half-rank by at most s. The resulting bound is exactly the stated 4n+6k+5s+3Δ.

For completeness, a width-free packing requires a=Ω(√N) for a worst-case returned real target at T-count t≤C_T√N. Project the transported span onto the dirty Pauli space. Its half-rank is at most a+n+k, by removing the contribution of the 2(n+k) physical logical-and-clean coordinates to its restricted pairing. A dirty-only Clifford arranges this projection on at most a+n+k active dirty wires and commuting Z radical directions. The target is identity on all dirties, so fix the radical and all other idle dirty bits to zero and take the corresponding external slice. Every original Pauli rotation now has a label on at most q'=a+2(n+k) wires. Preserve its orientation, chronology and any scalar caused by a reduced identity axis.

The fixed idle input-output slice of the terminal Clifford is a contractive stabilizer matrix on q' wires. Its normalized Choi state is a stabilizer state times a dyadic half-power, by stabilizer projection of the idle output and input, including the normalized Choi scale. Its nonzero singular values are all the same dyadic half-power by the stabilizer Schmidt form. The near-isometric action on the original occupied code requires a nonzero singular value at least 1−ε, so this common value is one. In particular its literal compressed Choi tensor can be described in O(q'^2) bits, including its phase. For this packing argument no extra clean register or physically depth-preserving reduced word is claimed.

The actual ordered list of at most t reduced Pauli rotations needs O(t q') bits. Together with the terminal stabilizer slice this gives descriptions of length O(t q'+q'^2). Their initialized action is within ε of the target after taking the fixed idle slice. Two distinct deepest-level literal sign frames from the 2^(N/2) choices have operator distance two. After padding active dirty labels for counting, any such finite description can cover only one target. Therefore for each fixed C_T, a worst-case real target forces a≥c(C_T)√N. The inequality above now requires s=Ω(√N) outside every chosen three bands of such a target. The same instance works for phase-dressed frames. The physical layers each have Θ(√N) available slots at the original allocation, so the count does not force more than a constant number of layers.

### Four-layer identity with full dirty pairing

On $b$ dirty wires let $A$ be the layer of Z-axis T rotations and $B$ the layer of X-axis T rotations, implemented with Hadamard walls. The chronological word $A$, $B$, $B^\dagger$, $A^\dagger$ returns every input exactly. Its four transported axis spans are the Z, X, X and Z spaces in that order, and have total symplectic half-rank $b$. This identity excludes an extension of the raw rank estimate from any three chosen layers to any four.

<a id="chronological-overlap"></a>

## Chronological Clifford overlap

For a word of $t$ Pauli turns of angle $\pm\pi/8$ with axis rank
$\rho$, put $\kappa=t-\rho$. Its normalized trace overlap with any
Clifford has absolute value at most $c^{\rho-\kappa}$, where
$c=\cos(\pi/8)$. The statement allows dependent axes and arbitrary
chronology. Absorbed Clifford caps and unit scalars do not change the
bound.

Write $A_i$ for the signed Hermitian axes and $\Phi$ for their binary
label map. In the normalized Pauli coefficient chart of the Choi
state, the word is obtained from the product of $t$ states
$c|0\rangle-i\sigma_i\sin(\pi/8)|1\rangle$, where $\sigma_i=\pm1$,
by multiplying each branch $x$ by the scalar of the ordered Pauli
product $A(x)=A_t^{x_t}\cdots A_1^{x_1}$ and sending $|x\rangle$
to $|\Phi x\rangle$. Use the canonical $X^uZ^v$ representative for
each binary Pauli label. The scalar is a weighted quadratic
Clifford phase $D(x)$, by the Pauli multiplication law.

Let $H=\ker\Phi$ and $L_{ij}=[A_i,A_j]$ for $i>j$, with all other
entries zero. For $h\in H$, the scalar $\gamma_h=A(h)$ satisfies
$D(x+h)/D(x)=\gamma_h(-1)^{x^{\mathsf T} Lh}$, since
$(L+L^{\mathsf T})h=0$. The fiber map $|x\rangle\mapsto|\Phi x\rangle$
has squared Gram operator $\sum_{h\in H}X^h$. Consequently, before
the branch phase $D$ the Choi construction is the projection onto
the common plus space of
$F_h=D^\dagger X^hD=\overline{\gamma_h}X^h Z^{Lh}$.
The projection success is exactly $2^{-\kappa}$, because the initial
product expands the actual unitary and its normalized Choi norm is one.

Choose right-to-left independent columns of $\Phi$. Each other
coordinate $i$ has a relation $h_i$ with unique dependent coordinate
$i$ and with all remaining nonzero coordinates in the strictly
later independent columns. Its check is $X_i\otimes P_i$, with
$P_i$ a signed Pauli on the future coordinates. No other dependent
coordinate has an X label in $P_i$. The usual controlled-Pauli
Clifford on $i$ turns the check into $X_i$. Its plus projection and
decoding give an induced turn
$\exp(-i\sigma_i\pi P_i/8)$ on the remaining product with scalar
$2^{-1/2}$. Before decoding, the projection gives the vector below.

```math
\tfrac12 (|0\rangle I+|1\rangle P_i)
(cI-i\sigma_i\sin(\pi/8)P_i)|\psi\rangle.
```

All later checks commute with the induced Pauli, as they commute
with $F_{h_i}$ and have identity at $i$. If the induced axis has
$Z_j^\beta Q$ at a later dependent coordinate $j$, this commutation
gives $\beta=[Q,P_j]$. The controlled-Pauli decoding at $j$ then
cancels the Z label at $j$ and leaves the induced axis a Pauli on
the uneliminated coordinates. Iterating gives $\kappa$ analytic
Pauli turns on the $\rho$ surviving magic factors. Their projection
scalars cancel the exact normalization of the Choi vector above.
The final isometric identification of the decoded coordinates with
the Pauli-label chart is Clifford. In the fiber with dependent
representative zero, the phase $D$ on the independent labels is
quadratic and the label map is injective and linear. Known stabilizer
factors supply unused Choi coordinates.

Each surviving factor is a Clifford translate of
$|h\rangle=c|0\rangle+\sin(\pi/8)|1\rangle$. A stabilizer ket is flat
on an affine support of dimension $a$. Choose $a$ coordinates that
project its support bijectively onto all strings of length $a$.
Dropping weights on the remaining coordinates only increases the
absolute overlap bound with the magic product. This gives
$2^{-a/2}c^\rho(1+\tan(\pi/8))^a=c^\rho$.
Any extra stabilizer factors can be projected onto their known
computational values first, producing a possibly subnormalized
stabilizer ket. Finally each inverse analytic turn is a sum of
two Cliffords with coefficient magnitude sum $1/c$:
```math
\exp(\pm i\pi P/8)=\frac{I+\exp(\pm i\pi P/4)}{2c}.
```
Moving the $\kappa$ analytic turns onto the Clifford comparison
state and expanding this identity gives the claimed
$c^\rho c^{-\kappa}$ bound. This is a trace argument and supplies
no free physical magic states or extra initialized work.

## Reproduction

From the repository root run [the focused replay](../../scripts/certificates/three_bank_return/verify_three_bulk_banks.py).

```bash
OPENBLAS_NUM_THREADS=1 python -B scripts/certificates/three_bank_return/verify_three_bulk_banks.py
```

The finite test validates 576 Clifford-trace comparisons, 288 physical-to-quotient Gram rank evaluations and 32 coherent thin-branch expansions. The width-free packing and span inequalities are analytic.
