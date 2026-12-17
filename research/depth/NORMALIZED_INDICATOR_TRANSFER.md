# A returned source with a read-only address

Let E be a native word on p address bits and an arbitrary m=2^p output bank, with operator error ε from the literal jointly returned XOR $`|x,Y\rangle\mapsto |x,Y+e_x\rangle`$. E may move the address, output and dirty work internally. The four-corner construction accesses the real address only as a CNOT control. It has error at most 4ε, at most four E or actual-inverse appearances, additive constant T depth outside them, and additional T-count, dirty width and elementary Clifford count O((p+1)^2 m). The sharpening below gives a zero-clean word at any fixed error when the original source uses any fixed number of initialized bits at error ε≤1/64. The source itself remains a conditional input to the transfer.

## Four corners of a convolution

Use the binary group algebra of F2^p with multiplication $`e_a e_b=e_{a+b}`$. Put two arbitrary private banks A,B in that algebra and let z be an arbitrary private p-bit register. Let C be the fixed reversible shear $`Y\gets Y+AB`$ on the actual output bank. Its coordinates are standard bilinear convolution. With Hadamards on the Y targets, use the m² cubic sign monomials on A,B,Y. Their exact native CCZ phases can all be emitted with separate returned dirty phase masks and the operands solely as Clifford controls there, so C costs constant physical T-depth and O(m²) T gates, dirty masks and Clifford gates. All scalar phases in the sign implementation are literal. For a batch of bounded-degree sign monomials with shared controls, allocate one private dirty mask per operand of each monomial. For a degree-j term, evaluate the local j-bit sign on those masks at each of the $`2^j`$ corners of independently XORing or not XORing the corresponding operands into them. Summing the corner exponents modulo two cancels every term containing an unknown mask value, leaving the intended product of operands. Use CNOTs between the corners and restore the masks. Within a corner the actual local signs have disjoint T sites. This same bounded-degree batch handles the extra controls in the fixed-clean filter.

Let V run the original E on private z and A. Let W insert the real address into z by a CNOT bank, apply E to z and B, and undo the CNOT bank. Ideally V adds e_z to A and W adds e_(x+z) to B. In chronological order apply

    C, V, C, W, C, V†, C, W†.

The total convolution applied to Y is the sum of $`AB`$, $`(A+e_z)B`$, $`(A+e_z)(B+e_{x+z})`$, and $`A(B+e_{x+z})`$. All previous-value terms cancel, leaving $`e_z e_{x+z}=e_x`$. The same identity returns both banks, z, and every actual helper in the ideal word. It applies to every basis column and hence arbitrary dirty or entangled states. All accesses to the public x are the indicated Clifford controls. The comparison only uses z at completed ideal call boundaries. Four operator comparisons with the actual inverse bound the entire error by 4ε. When E uses an initialized qubit, these are isometry comparisons on its initialized code. Every ideal prefix preserves that code, and the actual inverse has the same isometry error because the ideal XOR is a returned unitary on the code.

A two-visit compute-copy-uncompute adapter handles an essential source whose ideal endpoint may also consume the address. The only ideal label required after E is the arbitrary private bank $`A+e_x`$. All other quantum outputs can vary arbitrarily with x,A and the work, under a uniform initialized-isometry comparison. CNOT-copy the original A into the true output Y, apply E, CNOT-copy the resulting A into Y, and apply the actual inverse. This gives the literal returned indicator at error $`2\epsilon`$ with O(m) added Cliffords. The ideal inverse is compared on the ideal output range even after the second copy, since copying a visible label only entangles the external Y and the comparator holds with arbitrary references. Applying four corners to the repaired indicator costs up to eight original source visits and gives error $`8\epsilon`$. At source error 1/64 this is at most 1/8, for which the one-clean filter still has separated sectors. The fixed-k compensation likewise works with $`2\delta\le1/4`$ and diagonal drift at most $`1/15`$. Exact essential sources are repaired exactly.

### Ranked convolution reduces the arithmetic volume to $`O((p+1)^2 2^p)`$

The direct all-pairs arithmetic can be replaced at the same fixed physical T-depth. Set $`q_i=1+e_i`$, where $`e_i`$ uses the i-th binary basis index, and write $`q_R=\prod_{i\in R}q_i`$. The group-to-$`q_R`$ basis change takes each coefficient $`a_R`$ to the XOR of all group coefficients with indices containing R. Its zeta butterfly uses $`p2^{p-1}`$ CNOTs and its inverse is the same binary zeta map. Products become $`q_Rq_T=q_{R\cup T}`$ for disjoint R,T, and zero otherwise.

Let $`Z(a)_{i,S}=\sum_{R\subseteq S, |R|=i}a_R`$. At each S multiply the rank-coordinate polynomials and truncate through rank p. Write $`D_{k,S}=\sum_{i+j=k}Z(a)_{i,S}Z(b)_{j,S}`$. The output coefficient of $`q_S`$ is $`\sum_{T\subseteq S}D_{|S|,T}`$. Indeed the coefficient of $`a_Rb_U`$ vanishes modulo two unless $`R\cup U=S`$, and the rank sum then forces disjointness. There are only $`O((p+1)^2 m)`$ bilinear monomials in the D table.

Use arbitrary dirty rank banks $`A_*,B_*,D_*`$. XORing $`Z(a)`$ into $`A_*`$ costs $`O((p+1)^2 m)`$ CNOTs by inverse butterfly on each rank bank, one rank-matched copy per original coefficient, and a forward butterfly. Likewise for B. A fixed native CCZ batch updates $`D_*`$ by the rankwise product of its current $`A_*,B_*`$. Visit this batch at four corners of the two linear additions and undo both additions. The unknown rank bank values cancel, leaving just D in $`D_*`$. Denote the resulting exact returned toggle by U. For extraction let L XOR the desired ranked inverse zeta output from $`D_*`$ into Y. To emit L, apply a butterfly on each rank of $`D_*`$, copy the matching rank for each S, and undo the butterfly. The chronological word $`L,U,L,U^\dagger`$ adds exactly the desired convolution to Y and restores $`D_*`$, including its original unknown value. Return the original group basis by actual inverse Clifford butterflies. All T gates are in eight fixed residue-stage CCZ batches per convolution, with separate masks for simultaneous monomials. They never require an initialized register. The refined count bounds hold for all three gate/width budgets and the improvement is in the discovery volume, with no additional asymptotic sequential-depth claim.

## A returned masked unit suffices

Use the same algebra in its squarefree basis, with
$`R_p=\mathbb F_2[t_1,\ldots,t_p]/(t_1^2,\ldots,t_p^2)`$ and
$`t_S=\prod_{i\in S}t_i`$. For an augmentation vector
$`v=\sum_{S\ne\varnothing}v_St_S`$, define the HRT unit
$`u(v)=1+F(v)=\prod_{S\ne\varnothing}(1+t_S)^{v_S}`$.
Each factor squares to one, so $`u(v+v')=u(v)u(v')`$ and
$`u(v)^2=1`$. Write the public program as $`s(x)=\sum_i x_it_i`$.

Suppose two native words $`E_s,E_0`$ add respectively
$`u(m(w)+s(x))`$ and $`u(m(w))`$ into an arbitrary coefficient bank,
with ideal return of the address, clean inputs and all work. Here $`w`$
denotes arbitrary borrowed basis labels and $`m(w)`$ is an augmentation
vector independent of the old coefficient bank. Both words must use the
same mask function on the same input work and fit the same fixed clean
allocation. The zero program must be an actual callable word on that
allocation, for example by specializing a circuit's external program
controls. Allow initialized-isometry error $`\epsilon\le1/256`$ per word.

Use independent dirty banks A and B. In the four-corner word above let V
be $`E_s`$ acting on A and W be $`E_0`$ acting on B, both using the same work
$`w`$. The unchanged corners with C add the ring product into Y. Thus the
net update of Y in the squarefree basis is

```math
u(m(w)+s(x))u(m(w))=u(s(x))=\prod_{i:x_i=1}(1+t_i).
```

The ideal word returns A, B and all source work. Since
$`1+t_i=e_{\{i\}}`$ in the group basis, the displayed product
is exactly $`e_x`$. Place the fixed zeta basis change and its inverse
around the word on Y. This produces the complete indicator on an
arbitrary bank. The column identity holds coherently, including arbitrary
dirty inputs entangled with references.

Let J append the fixed clean inputs, U be an actual source word and Q its
ideal returned action. The identity
$`U^\dagger J-JQ^\dagger=U^\dagger(JQ-UJ)Q^\dagger`$ gives the same error for
the actual adjoint. Hybrid over the four visits gives $`4\epsilon\le1/64`$
on the whole initialized input code. If each word instead has a uniform
initialized-isometry comparison to a consuming action with the correct
visible updated bank, use the compute-copy-uncompute adapter separately
for each program. This uses eight visits and suffices at
$`\epsilon\le1/512`$, with the same mask function of the original work.

The algebra adds constant native T-depth and
$`O((p+1)^2 2^p)`$ arithmetic volume in T-count, width and Cliffords by
ranked convolution. A fixed singly exponential discovery envelope for
the source therefore suffices. With a fixed number of clean inputs, the
normalization below and the [fixed-stage frame transfer](ITERATED_QUERY_FRAME_TRANSFER.md#4-approximate-read-only-indicator-premise-at-square-root-dirty-width)
give full-frame $`o(\log n)`$ depth from source depth $`o(\log p)`$ at the
stated fixed source tolerance. The exact constant-depth case gives
$`O(\log^* n)`$ via the iterated transfer. The
[Clifford resynthesis](CLIFFORD_COUNT_AT_SQUARE_ROOT_WIDTH.md) supplies
the simultaneous $`O(N/n)`$ elementary Clifford budget at square-root
width and T-count. The native masked source is the remaining premise.

### Bilinear recovery and a test for asymmetric masks

The two returned words can instead add binary vectors $`a(x,w),b(x,w)`$
of any specified lengths to separate arbitrary banks. Each shift must
be independent of both old banks. Both words use the same initial work,
and the ideal returned actions fix x and w. For a fixed binary linear
map L, use the four corners with

```math
 C_L:\quad Y\gets Y+L(A\otimes B).
```

The old-bank terms cancel, leaving $`L(a\otimes b)`$. Each nonzero
entry of L costs one cubic sign term after Hadamards on Y. The
[dirty phase batches](DIRTY_CUBIC_PHASE_COMPILER.md#1-a-complete-diagonal-compiler)
therefore give constant extra T-depth and linear cost in the number of
entries plus the bank lengths. The error is at most
$`2(\epsilon_a+\epsilon_b)`$, or twice that for two consuming words
repaired separately as above. A consuming word must expose the correct
updated bank on its whole ideal output, including every branch with
nonzero amplitude. Its other outputs may be arbitrary. Two individually
specified shifts do not follow from a pair of correlated measurement
outcomes.

There is an exact test for the existence of L. Put $`h(x,w)=a(x,w)\otimes b(x,w)`$
and form the binary subspace

```math
 D=\mathrm{span}\{h(x,w)+h(x,0):x,w\}.
```

The $`2^p`$ vectors $`h(x,0)+D`$ must be independent in the quotient.
Necessity follows since L kills D and sends those representatives to
distinct standard basis vectors. For sufficiency extend that assignment
from their span to a basis of the quotient and compose with the quotient
map. All tests are finite for specified computable shifts. Enumerating
work labels can be expensive and gives no efficient preprocessing claim.

### When one masked output already suffices

Consider a successful bilinear pair in the squarefree rings above, with
possibly different numbers of generators. Suppose the two shifts are

```math
 a(x,w)=u(m_1(w)+P x),\qquad b(x,w)=u(m_2(w)+Q x),
```

with fixed binary linear P and Q. Neither mask need be surjective or
linear. **One of the two physical words already suffices on at least
half the address bits.** This is a statement about the scaling of this
construction, independent of whether ordinary multiplication decodes
the original pair.

At zero work, remove the two constant units by invertible linear
multiplications in the two factors. Put $`r_i=1+u(P e_i)`$ and
$`s_i=1+u(Q e_i)`$ for the coordinate vectors $`e_i`$. Independence
implies the sum of all address columns is nonzero. Factoring this sum
in the tensor product ring gives

```math
 0\ne\prod_{i=1}^p (r_i\otimes1+1\otimes s_i+r_i\otimes s_i).
```

Some expanded term survives. Thus two index sets covering the address
have nonzero products of the corresponding r and s elements. One has
size at least $`p/2`$. Take any k indices from that set, say I on the
first side. Every $`r_i^2=0`$. The products over all subsets of I are
independent. In a nontrivial relation multiply by the product on the
complement in I of an inclusion-minimal supported subset. Only that
subset survives, contradicting the nonzero full product. A triangular
subset expansion now gives independence of the $`2^k`$ units
$`u(P\iota x)`$, where $`\iota`$ inserts k bits at I.

Use the first physical word at an arbitrary private address z and at
$`z+\iota x`$ by surrounding the latter call with CNOTs. Ring
multiplication of the two shifts gives $`u(P\iota x)`$ on **every**
z and w. Compose multiplication with the fixed linear left inverse
just proved and use it as the bilinear map in the four corners.
This takes four visits with the same $`1/256`$ threshold, or eight
at $`1/512`$ for a consuming word. It never initializes z or assumes
that the physical address can be specialized to zero. Taking $`p=2k`$
retains sublogarithmic depth and the [allowed source costs](POLYNOMIAL_OVERHEAD_INDICATOR_FUSION.md#parallel-block-fusion).
A split into disjoint halves, with each bank a group-basis unit on
its own half and zero masks, attains the half-size guarantee.

[Exact finite replay](../../scripts/certificates/indicator_transfer/verify_bilinear_recovery.py)
checks the quotient and the restricted single-bank construction.
The [coherent feedback test](COHERENT_FEEDBACK_SOURCES.md#cubic-graph-feedback)
also covers a joint readout without two separately visible shifts.

## Optional constant-error sharpening with an arbitrary dirty signal qubit

Let E' be the above read-only-address implementation at error ε'≤1/16. Use a private indicator bank A rather than the user's bank. With user bank Y temporarily in its Fourier basis, put $`B_Y=(-1)^{A\cdot Y}`$ and $`F=(E\prime)^\dagger B_Y E\prime B_Y`$. On a fixed x,Y sector the actual F is a unitary on private work and its full operator error from $`(-1)^{Y_x} I`$ is at most 2ε'. The external x and Y remain read-only, even if E' changes its own indicator bank internally. A control c of F is exact with the same unconditionally applied E' and actual inverse and the two controlled B_Y phases. Each controlled B_Y is a fixed chronological batch of dirty-mask CCZs. The source and its actual inverse run unconditionally.

On an eigenvector of F of eigenphase θ, the exact c-controlled F acts on the single arbitrary dirty signal c as $`D_\theta=\mathrm{diag}(1,\exp(i\theta))`$. If the desired sector sign is positive, $`\cos\theta`$ is at least $`1-2(\epsilon\prime)^2`$; if negative it is at most $`-1+2(\epsilon\prime)^2`$. Choose a fixed real polynomial approaching zero on the first interval and π on the second, at a fixed absolute angle error γ. For example use π times a sufficiently high fixed odd-majority Bernstein polynomial in $`(1-\cos\theta)/2`$. Expand it as a finite cosine polynomial $`c_0+\sum_{j\ge1}c_j\cos(j\theta)`$.

For each j, conjugation of X on the signal by $`D_\theta^j`$ and $`D_\theta^{-j}`$ gives two Hermitian axes whose sum equals $`2\cos(j\theta)X`$. Alternate the corresponding small fixed rotations by the Lie product formula to approximate $`\exp(i c_j\cos(j\theta)X)`$ uniformly in θ. Fix the number of alternations and the literal single-qubit rotation tolerances to give total additional error at most γ. These are constants determined by the requested fixed sharpening and the fixed separated bands. Each alternation uses an explicitly bounded number of actual controlled source or inverse calls, fixed rotations and Clifford gates. Multiply the terms and $`\exp(i c_0 X)`$. At the two ideal angles the signal unitary is respectively I and −I, so the estimate applies on arbitrary dirty c. It is a uniform eigenphase calculation and uses no preparation, postselection or stored eigenbasis. The resulting implementation has at most 2γ operator error from the literal selected sign on the entire work. Conjugating on the user bank by Hadamards gives the desired complete indicator. The output still uses x only as an unchanged Clifford control.

For exact E the four-corner normalization has no sharpening cost and is already exact. For a general source at ε≤1/64, the four-corner word has ε'≤1/16, so the optional sharpening gives any fixed good starting error for the precision-uniform amplifier. Its constants are independent of p and subsequent growing precision. This also works with larger fixed ε whenever the two cosine bands stay disjoint after the fixed error losses.

## Removing a fixed number of initialized bits

Fix k independently of the indicator arity p. Suppose a returned complete indicator on an arbitrary $`2^p`$-bit bank is supplied at initialized-isometry error at most 1/64 with k initially clean bits. Its actual native circuit may move its address internally and at its approximate endpoint. For any fixed output tolerance, there is a zero-clean read-only-address source for the same indicator, with depth $`O_{k,\eta}(d+1)`$, source counts multiplied by a fixed factor, and additional arithmetic volume $`O_{k,\eta}((p+1)^2 2^p)`$ when using ranked convolution. This generalizes the one-clean statement without treating k as a growing parameter. Both computational bank and all work can start arbitrarily entangled with references.

Use four-corner normalization first, with initialized error δ≤1/16 for a returned source or δ≤1/8 after the two-visit adapter. Let P be the all-zero projector on the original k clean bits, B the Clifford phase echo $`(-1)^{A\cdot Y}`$ on private indicator bank A and public Fourier bank Y, $`B_0=I+P(B-I)`$, and $`L=(E\prime)^\dagger B_0 E\prime B_0`$. On every computational public block $`x,Y`$ the desired sign is $`s=(-1)^{Y_x}`$. The P and complementary blocks of L satisfy

```math
\|L_{PP}-sI\|\le2\delta,\qquad \|L_{QQ}-I\|\le 2\delta^2,\qquad
\|\mathrm{off}_{P}(L)\|\le2\delta.
```

The occupied bound is the initialized inverse comparison and hybrid. The complement bound follows from the entering block X of E', whose squared norm equals the squared norm of the leaving block by unitarity and because the occupied diagonal block is square. In detail the complementary diagonal of L equals $`I+X^\dagger(B-I)X`$; its off-diagonal terms have one such factor and are at most $`2\delta`$. No assumption on E' acting ideally on the complement is used.

Introduce one arbitrary dirty spectator with the exact unitary $`G=e^{i\pi/4}HS`$. Thus $`I-G+G^2=0`$ and $`\|I-G\|=1`$. For a current L whose blocks commute with G, define conjugates by $`P\otimes I+(I-P)\otimes G^j`$, writing them as L_j for j=0,1,2. Replace L by $`L_2 L_1^\dagger L_0`$. Its off-diagonal part has norm at most the square of the previous off-diagonal norm, and the diagonal drift is bounded by the same square. Indeed the exact identity

```math
L_2 L_1^\dagger L_0-(L_2-L_1+L_0)=(L_2-L_1)L_1^\dagger(L_0-L_1).
```

has each of its two outer factors of norm at most $`\|\mathrm{off}_P(L)\|`$, and the linear combination is the diagonal part by the equation for G. Diagonal and off-diagonal truncations are both contractions, as half the sum or difference of conjugation by $`2P-I`$. All new blocks still commute with G, so the same spectator works in every iteration.

After r iterations, the off-diagonal norm η' is at most $`(2\delta)^{2^r}`$. The accumulated drift is at most $`(2\delta)^2/(1-(2\delta)^2)`$. This is at most 1/63 for a returned source and at most 1/15 after the consuming-source adapter. The block-diagonal product U of the two polar factors of the current diagonal blocks is within $`\eta\prime+(\eta\prime)^2`$ of the current L. This follows from unitarity, since a diagonal block has all singular values at least $`\sqrt{1-(\eta\prime)^2}`$. On P, U has eigenphases near s, and on its complement near +1, with a uniform fixed gap between the positive and negative cosine bands.

Fix the target selected-sign tolerance η first. Use the finite dirty-signal spectral approximation from the preceding section with an eigenphase band gap chosen uniformly for the preceding polar factors. It has a fixed number M of controlled-word invocations determined by η and the gap. Choose r to make $`M(\eta\prime+(\eta\prime)^2)`$ smaller than the required hybrid tolerance. Run the spectral approximation on the actual controlled compensated L, using the controlled U only for comparison. The full spectral output is then η-close to $`I+P(s-1)`$ with the dirty signal restored. The native control of L uses both B₀ phases controlled by the new signal, with E' and its actual inverse unconditional. The control of every compensated word follows by unconditional conjugation. Every B₀ control or G selection now has k plus a fixed number of deterministic computational controls, which is a fixed native returned phase/controlled-Clifford cost. Original address and public Fourier-bank accesses remain gatewise read-only.

Conjugate the selected-sign source by the X shift for each of the $`2^k`$ old code-bit sectors and multiply the resulting words. The ideal sectors are disjoint and tile, so the product equals $`sI`$ exactly on all old code bits. With η a sufficiently small fixed fraction of the desired final tolerance divided by $`2^k`$, telescoping controls the actual product uniformly. Hadamards on the true output bank give the literal returned XOR. In the exact input case L is already the exact selected sign and the compensation and sharpening can be skipped entirely.

The word length, compensation depth and final serial sector loop all depend on the fixed k and chosen tolerance. The next section addresses growing k with a different promotion.

[`verify_fixed_clean_compensation.py`](../../scripts/certificates/indicator_transfer/verify_fixed_clean_compensation.py) numerically checks 48 seeded coherent selective echoes with one, two, and three clean bits, unitaries arbitrary on the unused block, either desired sign, and a unitary perturbation mixing the blocks. It verifies the compensation and polar-comparison inequalities for three rounds. The all-size argument uses the exact block identities above.

## Sources with a growing initialized count

The same normalization handles any k initialized bits in a returned complete source. Each native visit uses the same clean bank and the four-corner word preserves its clean code exactly whenever the original E does. It makes the source eligible for the pinned [shifted sector votes](PARALLEL_CLEAN_PROMOTION.md#8-clean-source-promotion-by-shifted-sector-votes), Section 8, without any original address-sharing hypothesis. In particular, suppose a moving source on p input bits uses k(p) = p^{o(1)} initialized bits, has T and dirty width at most $`2^p\mathrm{poly}(p)`$ and elementary Clifford count at most $`4^p\mathrm{poly}(p)`$, and has native depth o(log p). If its clean code is exactly invariant, the original source only needs a sufficiently small fixed initialized error. With leakage, it must instead supply initialized error $`c_\tau 2^{-k(p)}`$ for a sufficiently small fixed coefficient and retain the stated source bounds at that tolerance. Four corners enlarge the error by a fixed factor. Ranked arithmetic preserves the polynomial-overhead discovery envelope, so shifted sector votes add $`O_\tau(\log(k+2))=o(\log p)`$ depth and the known exact suffix pays their $`2^{O_\tau(k+1)}`$ resource multiplier. This yields a zero-clean sublogarithmic indicator and, conditionally, both sublogarithmic complete frame compilers.

## Precision and frame transfer

The [parallel amplifier](INDICATOR_PRECISION_AMPLIFICATION.md) takes the resulting read-only source to any specified precision with polynomial volume in the inverse tolerance. The [iterated transfer](ITERATED_QUERY_FRAME_TRANSFER.md) pays its actual inverses, precision overhead and native query positions. The [indicator count and sketch bounds](INDICATOR_PAULI_NULLITY.md#initialized-sources) cover the same full returned interface and some weaker source promises. Replays of the [four-corner identity](../../scripts/certificates/indicator_transfer/verify_four_call_read_only_indicator.py), the [ranked arithmetic](../../scripts/certificates/indicator_transfer/verify_ranked_read_only_convolution.py) and the [essential source adapter](../../scripts/certificates/indicator_transfer/verify_indicator_gauge_and_fixed_clean.py) accompany the proof.
