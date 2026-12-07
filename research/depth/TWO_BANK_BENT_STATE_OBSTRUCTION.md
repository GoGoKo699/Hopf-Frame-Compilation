# Bent states obstruct a cubic-fiber argument for two rich T layers

There are two actual native T layers on an analytic product-stabilizer input and one affine Pauli probe bit whose nontrivial signed expectation is exactly one. In the chart of the first layer, the data state has a weighted cubic exponent and the dressed probe's Fourier image contains all data directions. Every subspace of those Fourier directions on which the third tensor vanishes has codimension proportional to the number of data qubits. The construction can also be chosen so the intermediate state stays at vector distance greater than 1/64 from any Clifford-encoded product of H-magic, CCZ-magic and stabilizer cells with a sublinear exceptional register. This rules out inferring a small cubic fiber or a product of these cells directly from a significant probe. The analytical product-stabilizer input uses initialized private masks. The example tests a proposed inference in the [two-wide-layer record route](HOPF_RETURN_CONDITIONED_RECORD.md#consequence-for-the-two-wide-layer-problem). The physical one-clean returned setting continues to require a separate argument.

## A pair of native layers with expectation one

Write all dot products and Boolean polynomials over the binary field. On r bits u let q be any vector of r homogeneous quadratics, and define the involution π(u,v) = (u,v+q(u)) on 2r bits. On 4r data bits x=(x₀,t) and y=(u,v), define

```math
\psi_q=2^{-2r}\sum_{x,y}(-1)^{x\cdot\pi(y)}|x,y\rangle.
```

The uniform Fourier transform on the x and y registers sends the given coefficient at output (a,b) to $`2^{-2r}(-1)^{b\cdot\pi^{-1}(a)}`$ by summing x first. Since π is involutory, the operator $`S=\mathrm{SWAP}_{xy}H^{\otimes4r}`$ fixes $`\psi_q`$ exactly. The sign is literal.

Use one extra qubit m in the flat magic state $`|T\rangle=T|+\rangle`$. The Hermitian Clifford $`K_m=T X T^\dagger=(X+Y)/\sqrt2`$ fixes it. The state $`\psi=\psi_q\otimes|T\rangle`$ is flat in all 4r+1 computational coordinates, has a weighted-cubic phase, and is fixed by the Hermitian Clifford $`C=S\otimes K_m`$. Additional product zero factors are understood wherever needed below. The Fourier block of C sends Z checks on x to X shifts on y and conversely. Its image is the full 4r-dimensional data space L, independently of q, with no Fourier shift on m or on the zero factors.

The state is prepared by one independent-axis T layer after a Clifford acting on a product-stabilizer state. That Clifford prepares the uniform plus states on x,y,m and the bilinear sign $`(-1)^{x\cdot y}`$ by CZs. Write each quadratic $`q_j(u)=\sum_i u_i\ell_{ji}(u)`$ using linear parities $`\ell_{ji}`$. The remaining sign is a product of at most r² parity monomials $`(-1)^{t_j u_i\ell_{ji}(u)}`$. Use the integer identity

```math
4abc=a+b+c-(a\oplus b)-(a\oplus c)-(b\oplus c)+(a\oplus b\oplus c)
```

for each. Each of its at most seven literal T or T-dagger parities gets one distinct zero mask, so a rotation on a parity l is emitted on axis $`Z_{\mathrm{mask}}Z(l)`$. This leaves the mask unchanged and has the intended data action at the initialized mask value. The axes are independent because their mask columns are distinct. Include the T on m in the same bank. A Clifford parity frame and its inverse implement the bank in one physical layer with O(r²) T gates and work and O(r³) elementary Cliffords by direct CNOT loading. The output masks are exactly zero in this analytic model.

To express C as a one-bank dressed Pauli, use binary symplectic coordinates with pairing [ , ]. The unsigned action of S is I+Δ. On data $`\Delta z=\sum_j(u_j[z,v_j]+v_j[z,u_j])`$, where now the *axis labels* are $`u_j=X_{x_j}+Z_{y_j}`$ and $`v_j=X_{y_j}+Z_{x_j}`$ for j from 1 to 2r. They are independent and mutually commute, including within each pair. The contribution of $`K_m`$ is $`w[z,w]`$ with $`w=Z_m`$. For any pair u,v and an independent singleton w, the contribution $`u[z,v]+v[z,u]+w[z,w]`$ equals $`\sum_i b_i[z,b_i]`$ for the independent commuting labels

```math
 b_1=u+w,\qquad b_2=v+w,\qquad b_3=u+v+w.
```

Proceed across the data pairs by reusing the current third label as the next singleton. This gives 4r+1 independent mutually commuting axes for which the product of their symplectic transvections is the unsigned tableau of C. Pick a Pauli P anticommuting with all of them, which is possible by independence and nondegeneracy. For the commuting rotations R on these axes, $`R^\dagger P R`$ is a Hermitian Clifford with the same unsigned tableau as C. Their quotient is a scalar times a Pauli Q. Since both are involutions, the tableau fixes Q's symplectic label, which is equivalent to its commuting with all the axes, by their independence. Therefore Q commutes with R. Combine the Pauli and scalar into P to obtain an actual signed Pauli $`P'`$ with $`C=R^\dagger P'R`$ exactly. A Clifford basis frame emits R in a single native layer. For the one-bit probe family $`I,P'`$ after R, the signed moment is exactly one at both parameters. One may add exact returned-zero tests on all mask bits without changing it.

## A linear codimension is necessary for the cubic fiber

The weighted-cubic third tensor on L is four times the binary polarized third derivative of $`f(t,u)=\sum_j t_jq_j(u)`$, modulo eight. The bilinear sign and the extra T do not contribute on L. Let A_j be the homogeneous quadratic polar matrix of $`q_j`$ on u. Choose the q_j so that

1. $`\mathrm{rank}(\sum_j a_jA_j)\ge r/4`$ for every nonzero a.
2. The matrix B_b with j-th row $`(A_jb)^\mathsf T`$ has rank at least r/4 for every nonzero b.

These conditions hold with probability tending to one when the A_j are independent uniform alternating r by r matrices. For the first, every fixed nonzero combination is uniform. A specified k-dimensional kernel subspace imposes $`k(r-k)+\binom k2`$ independent binary entries, by a change of basis. There are at most $`4\cdot2^{k(r-k)}`$ such subspaces. Rank below r/4 therefore has probability at most $`4\cdot2^{-\binom{\lfloor3r/4\rfloor}2}`$, before union over a. For the second, for fixed b≠0 each A_jb is uniform on $`b^\perp`$, by surjectivity in a basis with first vector b. The r rows are independent. The probability that they lie in some h-dimensional subspace for h=⌊r/4⌋ is at most $`4\cdot2^{-(r-h)(r-1-h)}`$, by the same subspace count. Union over b proves the claim.

If F⊂L has codimension k<r, it intersects the r-dimensional t coordinate space in a nonzero a. Contract the binary third tensor with a. The resulting alternating form has rank at least r/4, by condition 1. Restricting each of its two remaining arguments to F reduces its rank by at most k, so vanishing on F³ requires k≥r/8. This also holds if k≥r. Thus constant overlap one for this single probe is compatible with linear cubic-fiber codimension. For an explicit sparse alternative, take r independent cubic terms $`t_j u_{j,1}u_{j,2}`$ with disjoint variables, using a shear π on two coordinates u per t. A t direction in F of weight at least r−k is obtained from an information set. Its contraction has rank 2(r−k), so k≥r/2 in that version. The dense version matters for excluding a simple product-cell change of chart.

## Removing the quadratic sign leaves no large active Pauli expectations

The inverse of the fixed CZ block sends the state to a product of uniform spectator stabilizers, the magic qubit m and the 2r-qubit phase state of f. For a Pauli with X shift (a,b) on (t,u), its expectation on this active phase state is, up to the Pauli sign convention, a Walsh coefficient of the Boolean derivative of f along (a,b). For b=0≠a the quadratic polar is $`\sum_j a_jA_j`$. For b≠0 it contains the cross block B_b between t and u, independent of a. Consequently every nonzero X shift has polar rank at least r/4. A bounded-quadratic Walsh coefficient is either zero or has magnitude $`2^{-\mathrm{rank}/2}`$, as follows by squaring the average and summing each shift character. Nonzero pure Z Paulis also have zero expectation on a flat state. The maximum magnitude of a nonidentity active Pauli expectation is thus at most $`2^{-r/8}`$.

Let S₀ be the stabilizer-label span on the known spectator factors, of dimension equal to the total width minus (2r+1). For sufficiently large r so $`2^{-r/8}\lt 1/10`$, all target Pauli expectation magnitudes above 1/5 are on the span of S₀ and the two Pauli labels of m. All magnitudes above $`1/\sqrt2`$ are on S₀ itself. These statements are invariant under restoring the known Clifford.

Suppose a Clifford-encoded product of H-magic cells, CCZ-magic cells, stabilizer factors, and an arbitrary e-qubit state on a separate register were within vector norm 1/64 of ψ. Pauli expectations differ by at most 1/32. All fixed stabilizer labels of that product must therefore lie in S₀ after the Clifford. The labels with local H and CCZ magic expectation at least 1/2 span their complete local Pauli spaces. For H they include its two positive Bloch directions. For CCZ they include all $`(a,b)`$ with a nonzero X shift a and $`a\cdot b=0`$, from the rank-two cubic derivative. They span the three X directions and all three Z directions, taking a shift on a distinct coordinate to form each Z label as a difference. Their encoded counterparts lie in the span of S₀ and the two m labels, because their target magnitudes exceed 1/5. The entire encoded finite-magic label span injects modulo S₀. Indeed a nontrivial product of finite-magic labels has magnitude at most $`1/\sqrt2`$ on the proposed product, incompatible with the target magnitude one on S₀. It follows that the finite-magic part contains at most one qubit. The fixed stabilizer rank is at most dim S₀, so the arbitrary exceptional register must contain at least 2r qubits. This rules out even approximate compensated matching to an H/CCZ product with small exceptional width. It does not rule out other templates or a compact signed record for the finished, physically returned circuit class.

The analytic width and T counts are O(r²), and the second layer's Clifford basis changes cost O(r²) on its supported data and magic. Taking r proportional to $`N^{1/4}`$ makes the analytic widths and T counts compatible with square-root order and the elementary Clifford count O(N). This sizing does not remove the initialized private masks in the analytic preparation. In particular it gives no one-clean physical synthesis claim.

## A stabilizer-test consequence when there are no stabilizer spectators

There is a limited converse using the whole returned probe family. Let a q-qubit pure state have all nonidentity Pauli expectation magnitudes at most λ. Suppose an actual native T layer of r₂ axes followed by any Clifford places that state in a stabilizer code with k independent Pauli checks and joint success at least 1−δ. If $`c=1-2\delta>\lambda`$ and k>0, then

```math
 k\le r_2+1-\left\lceil2\log_2(c/\lambda)\right\rceil.
```

Pull the checks back through the Clifford. All products of the k generators have expectation magnitude at least c after the T layer. For a nonidentity check with a anticommuting axes, its conjugate is a flat sum of 2ᵃ nonidentity Pauli terms, with total absolute mass 2^(a/2). No term can be the identity since its projection on the identity is exactly zero by trace invariance and independence of the axis list. Hence $`c\le2^{a/2}\lambda`$. The activation map on the check space is linear with trivial kernel and minimum nonzero Hamming weight at least $`\lceil2\log_2(c/\lambda)\rceil`$. Puncturing any one fewer coordinates is injective. Counting the remaining strings gives the inequality.

For the 2r-qubit dense active cubic alone, this requires Ω(r) live qubits after any one actual T layer and stabilizer tests of joint success at least one half plus a fixed positive margin. The conclusion needs the stated Pauli bound on the whole state. In the two-layer bent construction the retained zero masks supply a large stabilizer subgroup. Its presence permits the inverse of the actual first layer to restore all the initial stabilizers exactly. Connecting this code argument to physical one-clean provenance requires tracking those spectator stabilizers and the actual product-magic tests.

## Reproduction

Run `OPENBLAS_NUM_THREADS=1 python -B scripts/certificates/returned_sign_profiles/verify_bent_state_obstruction.py` from the repository root. The finite checks compare the literal Walsh bent identity, check the native transvection tableaus and support, and verify the derivative rank and Walsh identities for fixed small examples. The existence and codimension claims are analytic.
