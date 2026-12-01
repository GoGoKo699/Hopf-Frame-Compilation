# An address-preserving zero test from elementary matrices

Let a tested register have $`n\ge1`$ computational bits. For each fixed requested $`\tau>0`$ there is a uniform zero-clean Clifford+T circuit applying $`u\gets u+[x=0]`$ with full operator error at most $`\tau`$, including every arbitrary dirty input and its return. Every physical gate leaves every tested computational bit unchanged, and no T gate targets that register. With a straightforward field basis its T-count, elementary Clifford count and dirty width are $`O_\tau(n^3)`$, and its native T-depth is $`O_\tau(1)`$. Thus several such tests can use overlapping sets of tested bits and distinct private wires in the same native layers. An XOR into another test's read-only inputs is outside this parallel schedule.

## A uniformly expanding family that acts identically at zero

Write $`R=\mathbb F_2[t]`$, $`E_{ij}(v)=1+v e_{ij}`$ for $`i\ne j`$, and $`G=\mathrm{SL}_3(R)`$. Since $`R`$ is Euclidean, $`G=\mathrm{EL}_3(R)`$. It has Kazhdan property (T). One sufficient general result is [Ershov and Jaikin-Zapirain, Property (T) for noncommutative universal lattices](https://arxiv.org/abs/0809.4095). Let $`H=\mathrm{SL}_3(\mathbb F_2)`$, and let $`\Gamma`$ be the kernel of evaluation at zero. The finite ordered multiset
```math
 S=\{h E_{ij}(t) h^{-1}:\ h\in H,\ i\ne j\}
```
has 1008 terms, including repeats, each an involution. It generates $`\Gamma`$ as a group. Indeed $`H`$ and the $`E_{ij}(t)`$ generate $`G`$ by $`[E_{ij}(a),E_{jk}(b)]=E_{ik}(ab)`$ for distinct indices and addition in each root group. Move all constant $`H`$ letters in a word to its right end by conjugation. Their product is the evaluation at zero and is identity on the kernel. The index is 168, so $`\Gamma`$ has (T) and the generating multiset has a positive Kazhdan constant $`\kappa`$. Equivalently, induce an invariant-free $`\Gamma`$ representation up to $`G`$ and put a common almost-invariant vector in each of the 168 coset spaces. The constant generators permute the spaces and $`E_{ij}(t)`$ act there by elements of $`S`$. This transfers a positive ambient Kazhdan bound.

Use a prime $`h>n`$ with $`h=O(n+1)`$ and construct $`F=\mathbb F_{2^h}`$ by finite search. Linearly embed the input into a complementary space to $`\mathrm{span}_{\mathbb F_2}\{1\}`$ in $`F`$; denote its value by $`a`$. For every nonzero input $`a\notin\mathbb F_2`$, hence $`\mathbb F_2[a]=F`$ by primeness of the extension degree. The evaluations $`t\mapsto a`$ map $`\Gamma`$ onto $`\mathrm{SL}_3(F)`$: every $`c\in F`$ equals $`a f(a)`$ for a polynomial $`f`$, so the full elementary group lifts via $`E_{ij}(t f(t))\in\Gamma`$. At $`a=0`$ every element evaluates to identity.

Let $`\Gamma`$ act by computational permutations on three $`h`$-wire words $`w\in F^3`$. For a nonzero input the image group has just two orbits, zero and all nonzero vectors, by elementary transitivity. Its full invariant space is the span of $`|0^{3h}\rangle`$ and $`|+^{3h}\rangle`$. Reserve two distinct bits in these words, preparing the first as $`|1\rangle`$ and the second as $`|-\rangle`$. For every other workspace state the resulting subspace is orthogonal to the two invariant vectors. These two bits are later charged as clean and promoted along with the walk selector.

Pad $`S`$ with identity branches to $`2^k`$, with $`k=11`$ so $`2^k\ge 2|S|`$. The lazy uniform average $`A_a`$ is Hermitian with spectrum in $`[0,1]`$. On the orthogonal complement of the invariants, $`\|A_a\|\le1-\kappa^2/2^{k+1}`$ when restricted to that complement. Indeed some generator moves each unit vector there by at least $`\kappa`$, and the Dirichlet form of $`1-A_a`$ is the sum of squared generator displacements divided by $`2^{k+1}`$. At input zero the whole operator is identity. The two-bit prepared subspace need not be invariant under the walk. Orthogonality to the invariant subspace before the walk is enough for the norm bound.

## Literal circuit, return and parallel sharing

On $`k`$ clean selector bits, let $`S_0=H^{\otimes k}\mathrm{SELECT} H^{\otimes k}`$. Compression on selector zero is $`A_a`$. Insert the fixed-point selector phase and use the actual adjoints in the repository's cubing recurrence. After $`j`$ stages the clean selector block is $`A_a^N`$, $`N=3^j`$. Choose $`j`$ so the complement contraction gives the desired fixed tolerance, and synthesize the finitely many selector phase rotations to a sufficiently small full-operator error. At $`a=0`$ the walk is identity and the selector rotations cancel with their actual inverses. Apply $`S_j^\dagger [u\gets u+[\mathrm{sel}=0]] S_j`$ after preparing the two field bits and undo their preparation. For the ideal selector phases the error on a nonzero address and arbitrary remaining field state is at most $`2(1-\kappa^2/2^{k+1})^N`$ on this initialized code. Literal rotation approximation adds at most twice the accumulated forward error. The statement holds coherently since the tested input is block diagonal in every step. The error controls both the selectors and the two field bits and all other returns. [Existing fixed-point calculation, including phase synthesis and the actual controlled XOR](EXPANDER_ZERO_REFLECTION.md)

Each generator costs fixed Clifford field-word changes of coordinates $`h_0,h_0^{-1}`$ followed or preceded as appropriate by the shear $`w_i\gets w_i+a w_j`$. For the conditional generator one may execute the $`h_0^{-1}`$ and $`h_0`$ frames unconditionally bracketing the *selected* shear, since the two cancel on its other branches. In a polynomial basis field multiplication has at most $`O(h^3)`$ coordinate monomials of the form $`x_l w_{j,b}`$ contributing to some target bit $`w_{i,c}`$; pick the input embedding as consecutive basis coordinates excluding the constant basis element so $`a`$ uses original bits directly. Apply Hadamards to word $`w_i`$, realizing the selected shear as a diagonal sum of signed Boolean monomials, each with the same fixed $`k`$ selector literals in addition to $`x_l,w_{j,b},w_{i,c}`$. Here all operands can be shared controls. For clarity, such a phase is a $`d`$-input controlled sign with $`d=k+3`$ fixed. A returned dirty multi-controlled toggle for any constant number of controls is available with T only on private wires, via the read-only-conjunction word. To keep *all* principal operands as controls including the phase target, borrow private $`z`$ and toggle it by the conjunction of a fixed subset; evaluate the phase involving $`z`$ and the remaining controls before and after the toggle, then undo both as in the standard commuting dirty echo. Recursing down to CZ multiplies the count by a fixed constant; equivalently split off one control $`b`$ and difference $`CZ(z,b)`$ before and after toggling $`z`$ by the product of all other controls. Physical Clifford operations affecting shared data are only use as controls (a diagonal CZ with a dirty target can be synthesized by H on the private target and a shared-control CNOT). Give one returned dirty ladder and phase mask per monomial. All such words then align their fixed number of T layers, serializing their Clifford controls. Negative selector literals are handled once around a selected branch. There are constantly many branches. The field word and its conjugating basis frames are private to an instance. Thus each complete SELECT costs $`O(h^3)`$ gates and dirty wires at constant native T-depth and literally preserves the shared address at gate boundaries. [Returned controls with private phase work](../../docs/DIRTY_SUM_COMPRESSION.md#read-only-affine-controls-with-private-phase-work)

Use the existing bounded-clean promotion on the $`k+2=13`$ initialized bits for this complete XOR query. Its sector-selective echoes, toggles of the 13 borrowed bits, and controlled bilinear phase act on private work and the query output, and its only calls on $`x`$ are the native source and its inverse. Set the input source tolerance to a sufficiently small fixed multiple of $`\tau`$ per the promotion bound. The $`2^{13}`$ sector visits are constant for all input sizes. This gives the stated zero-clean result, full return and sharing. Classical generation need not know an optimized numerical Kazhdan constant. For each size the finite field permutation graphs can be enumerated and their gap lower bounded within a constant factor by certified finite eigencalculations; property (T) bounds the resulting required number of filter calls uniformly. [Clean-source promotion](DIRTY_PROMOTION_OF_CLEAN_QUERIES.md)

For $`r`$ private output instances in parallel, the per-instance error $`\delta`$ implies at most $`r\delta`$ joint full error by telescoping, allowing shared read-only inputs. This bound alone needs $`\delta=O(\tau/r)`$ to certify the entire product. The constant-depth fixed-tolerance theorem gives no such uniform precision improvement.

<a id="linear-rank-field-select"></a>

### Linear T-count from binary multiplication rank

The field shear also admits a schedule with $`O(h)`$ T gates and
private dirty wires, $`O(h^2)`$ elementary Cliffords and constant
native T-depth. [F57](../../docs/reference/SOURCE_CATALOGUE.md) gives
the uniform rank bound for binary field multiplication. In any fixed
binary basis it yields a decomposition

```math
a w=\sum_{j=1}^{O(h)} d_j\,\ell_j(a) m_j(w),
```

with field constants $`d_j`$ and binary linear forms $`\ell_j,m_j`$.
One can find a decomposition by finite search and check it on pairs
of basis vectors. After Hadamards on the field output word, term j is
a phase on the three parities $`\ell_j(a),m_j(w),d_j\cdot z`$ and
the fixed number of selector literals. Use the same private phase
word as above. For any affine parity control substitute its shared
Clifford controls into the private mask, charging at most $`O(h)`$
Cliffords per term. The number of T gates and dirty masks per term
is constant. These masks remain disjoint across terms and the
shared input is read-only at every gate. Each of the constant number
of field basis frames costs at most $`O(h^2)`$ elementary CNOTs
by binary elimination. The SELECT schedule and its actual reverse
therefore have the claimed simultaneous bounds. At fixed tolerance
the same substitution gives $`T,b_{\rm dirty}=O_\tau(n)`$ and
$`G=O_\tau(n^2)`$ for the returned zero test above. The rank improvement
leaves the rowwise accumulation and joint-projector rank bounds intact.

## Sparse occupied lookup

Take a $`p`$-bit address and $`m=2^p`$ rows. Suppose the unknown occupied word has weight at most $`K`$, allowing arbitrary coherent superpositions over all such words and entanglement with a reference. Give row $`v`$ a private dirty target $`t_v`$ and an approximate complete comparator $`U_v`$ for $`s=v`$. For the row use
```math
 U_v^\dagger CZ(Y_v,t_v) U_v CZ(Y_v,t_v).
```
At $`Y_v=0`$ the complete row is identity exactly, even if its comparator has error. At $`Y_v=1`$ the row has error at most $`2\delta`$ from the required sign. All comparators are read-only on the same $`s`$; different row offsets are incorporated as affine constants inside the private shear. All output words $`Y`$ are preserved. Thus the full error on the whole promised subspace is at most $`2K\delta`$, including arbitrary dirty return. Taking $`\delta=\tau/(2\max(1,K))`$ yields **constant native depth at each fixed $`K,\tau`$**, independently of the address length and the positions of the occupied sites. It costs $`O_{K,\tau}(m p^3)`$ gates and dirty wires. This is a nontrivial occupied-bank phase on unknown data. Applying Hadamards would change the promise to its Fourier image, so it gives no all-input indicator.

There is also a growing-sparsity bound. Write $`L'=1+\log_2(2\max(1,K)/\tau)`$ for $`0\lt \tau\lt 1`$. The fixed gap needs $`O(L')`$ visits, and the fixed-dimensional selector phase in each visit costs $`O(L')`$ T-depth at the necessary accuracy. The number of promoted clean bits is fixed across precisions. Hence the same parallel word gives $`D_T=O((L')^2)`$, $`T,G=O(m(p^3 L'+(L')^2))`$, and $`O(mp^3)`$ dirty wires. This uses the [uniform single-qubit rotation and precision accounting](EXPANDER_ZERO_REFLECTION.md#8-uniform-precision-and-complete-indicator-scope) with a different constant-size selector. For fixed $`\tau`$, $`\log(K+2)=o(\sqrt{\log(p+2)})`$ suffices for sublogarithmic depth on the promised input. On a general dense bank, per-test error $`\delta`$ alone only gives a row sum of order $`m\delta`$.

For the literal independent clean-row reflection before any promotion, the loss on dense occupations is genuine even with exact fixed-point rotations. The lazy walk above has 1040 identity terms against 1008 involutions, so $`A_a\succeq I/64`$ at every parameter. On a false row, the overlap of the initial clean code with the returned state of the selective sign word on any unit product input $`\psi`$ is $`1-2\|A_a^N\psi\|^2`$. If a uniform error below one is claimed on all occupations, using a single active false row already forces this real overlap to be positive. It is at most $`1-2\cdot64^{-2N}`$. For $`Y`$ all ones, a fixed address and a product of private inputs, the one selected row is exact and the $`m-1`$ false-row overlaps multiply. To keep the literal signed overlap at least $`1-\tau^2/2`$ one needs $`(1-2\cdot64^{-2N})^{m-1}\ge 1-\tau^2/2`$, so $`N=\Omega(\log m)`$ at fixed $`\tau\lt 1`$. This applies to the stated independent walk and its clean-code reflection. Joint filtering, different walks and recompiled promotions require their own analysis.

<a id="sparse-code-preprocessing"></a>

### Reversible preprocessing cannot make an arbitrary bank sparse

The sparse promise above cannot be obtained on the entire input code
by adding dirty wires and applying a clever unitary. This limitation
is a sharp dimension statement, independent of the gate model.

Let Q physical qubits have k initialized inputs, with embedding
$`J:\mathbb C^{2^{Q-k}}\to\mathbb C^{2^Q}`$. All other inputs,
including the address and any extra work, are arbitrary. On $`q\ge1`$ designated
occupation wires let $`P_K`$ select Hamming weight at most K, tensored
with identity on every other wire. Define

```math
B(q,K)=\sum_{j=0}^K\binom qj,
\qquad 0\le K\le q.
```

There exists a unitary U with uniform leakage
$`\|(I-P_K)UJ\|_{\rm op}\lt1`$ if and only if

```math
B(q,K)\ge 2^{q-k}.
```

Indeed $`\mathrm{rank}\,P_K=2^{Q-q}B(q,K)`$. If this is smaller
than the initialized code dimension $`2^{Q-k}`$, the map $`P_KUJ`$
has a unit kernel vector. Its leakage is exactly one, contradicting
the strict bound. Conversely, when the rank condition holds, map an
orthonormal basis of the initialized code into $`\mathrm{im}\,P_K`$
and extend to a unitary; its leakage is exactly zero. This converse
asserts abstract existence, with no native synthesis or efficiency claim.
In particular, allowing small nonzero uniform leakage gives no slack
in the dimension requirement.

Dirty padding multiplies both dimensions equally. Address motion,
intermediate garbage, external references and a fixed unitary change
of occupation basis do not evade the conclusion. With zero clean
inputs it forces $`K=q`$. With one clean input, binomial symmetry
gives the exact threshold $`K\ge\lfloor q/2\rfloor`$: for even q,
the lower half excluding the middle term has dimension strictly less
than half the full bank, whereas for odd q the lower half through
$`(q-1)/2`$ has exactly half the dimension.

More generally, for $`K\le q/2`$ the binomial bound
$`B(q,K)\le2^{qH_2(K/q)}`$ gives

```math
k\ge q\,[1-H_2(K/q)].
```

Here $`H_2`$ is binary entropy. The binomial bound follows by weighting
the sum with success probability $`K/q`$; each term through K has
weight at least $`2^{-qH_2(K/q)}`$. Endpoint $`K=0`$ is immediate.
Thus $`K=o(q)`$ requires at least $`q-o(q)`$ clean inputs. For the
indicator bank $`q=2^p`$ and fixed K, already
$`\log_2 B(2^p,K)=O_K(p)`$ requires $`k\ge2^p-O_K(p)`$.
The growing-sparsity regime above also has $`K=o(q)`$. It cannot
be upgraded to a bounded-clean complete source by whole-code
sparsification. A joint source that never enters this occupation
promise is outside the statement.

## A single joint projector and its limitation

For $`m=2^p`$ rows and selector $`s`$, there is nevertheless a joint constant-accuracy projection filter whose contraction is independent of $`m`$. Choose a prime $`h=\Theta(p+1)`$ large enough that $`(hm^2+2m)2^{-h}\lt 1`$. Search for a binary linear map $`B:\mathbb F_2^p\to F`$ such that all nonzero $`B(v)`$ avoid $`\mathbb F_2`$ and lie in distinct Frobenius orbits. A random binary linear map works with positive probability: the images of two distinct nonzero words are independent uniform field elements, so the union over all ordered pairs and all $`h`$ Frobenius powers costs at most $`hm^2/2^h`$. Include the $`2m/2^h`$ cost of small-field hits. One can equivalently embed first in a linear subspace avoiding 1 and choose an ordinary binary basis for its coordinates. For general $`B`$ implement each address-dependent coefficient as the appropriate XOR of the original address bits inline in the shear monomials, with still polynomial overhead.

Apply each generator in the single SELECT word on every row $`v`$ at parameter $`B(s+v)`$. One row is trivial. All the other parameters have distinct irreducible minimal polynomials coprime to $`t`$. Chinese remaindering $`t f(t)`$ lifts each elementary matrix at one nontrivial row while specializing to zero increment on all other rows. Thus the image is the full product of independent $`\mathrm{SL}_3(F)`$ factors. Each row may also be conditioned on its own read-only occupation bit via the same fixed-degree shear. In a fixed occupation sector the image is again the product over the surviving nontrivial factors. Let $`J_v`$ denote the local fixed-vector projector (identity when its occupation gate is off). They commute and depend on $`Y`$ but not $`s`$. The global invariant projector on arbitrary occupied rows and work is
```math
 P_s=\prod_{v\ne s}J_v .
```
By the same *single* Kazhdan gap its complement contracts uniformly independent of the number of active rows. On the joint invariant space each SELECT branch acts as identity, and the selector rotations in the actual fixed-point word cancel there. The orthogonal complement is invariant throughout, with zero-selector amplitude bounded by the contraction above. Thus the clean-code circuit approximates the full projector-controlled XOR on a private target, acting as $`X`$ on the range of $`P_s`$ and identity on its complement. To apply bounded-clean promotion, diagonalize the commuting $`J_v`$ within each occupation sector for the proof. In this basis the target is a Boolean XOR, and all sector controls and bilinear echoes in the promotion act only on the clean helper or private output bits. No physical change of work basis is needed. For the resulting zero-clean query $`Q`$, the echo $`Q^\dagger Z_u Q Z_u`$ gives the reflection $`I-2P_s`$ within twice the query error. No extra field-preparation bits are required here since both the invariant and orthogonal signals are desired. At fixed tolerance the complexity is $`O(m\,\mathrm{poly}(p))`$ native gates and dirty width and constant native depth. Its reach differs from the parallel per-instance error statement.

The joint filter changes only a thin subspace when a row is removed. Writing $`P_*=\prod_vJ_v`$ gives $`P_s-P_*=(I-J_s)\prod_{v\ne s}J_v`$. These difference projectors are pairwise orthogonal, so their ranks sum to at most the full workspace dimension. In coherent address direct sum the normalized rank of $`R_s-R_*`$ is at most $`1/m`$, where $`R_s=I-2P_s`$. For any word with $`q`$ such reflected calls replace each by its corresponding address-independent complete $`R_*`$. The normalized rank of the difference is at most $`q/m`$ by telescoping, even with arbitrary unitary interlayers, and the normalized Hilbert–Schmidt distance is at most $`2\sqrt{q/m}`$. Compression on $`k'`$ clean bits adds a factor $`2^{k'/2}`$. If the erased word has a fixed normalized Hilbert–Schmidt gap from the desired occupation measurement, a bounded number of these ideal projectors cannot close it. Individually approximated calls also contribute their explicitly accumulated full errors. The estimate includes dependence of the $`J_v`$ on occupied words and is independent of their ranks. It controls this product-projector readout and quantitatively explains why a common gap for the joint walk alone does not improve the frame scaling.

This rank argument uses commuting fixed-space projectors, not tensor-product coordinates. In any fixed unitary representation of a product of independent finite groups, averaging each factor gives such commuting projectors. Changing only that representation retains the same bound when selecting s still removes exactly its factor. A coupled group image or a changed address-dependent representation requires a new analysis.

<a id="one-band-walk-table-capacity"></a>

## One-band generators in a near-unit fixed-point comparison

Let $`x\in\mathbb F_2^a`$ be the computational address. Let $`U_j`$ be
literal native words with at most one physical T band each, arbitrary
Clifford interlayers, and exact completed address preservation. Write
$`U_j(x)`$ for the work fiber. Let J encode a fixed stabilizer code on
the work, including any arbitrary inputs. Use address-independent convex
weights $`p_j`$ and assume $`0\preceq A_x=\sum_jp_jU_j(x)\preceq I`$.
For instance, include each inverse with equal weight and give identity
weight at least one half. The code, weights and words can depend on the
table. There is no bound on the number of branches, their widths, or a
positive branch weight from below.

Suppose every accepted x satisfies $`\|A_x^h Jv\|^2\ge1-\epsilon`$ on all
unit inputs v, and every rejected x satisfies $`\|A_x^h Jv\|^2\le1-\rho`$
on all of them, where $`h\ge1`$. Define

```math
\Delta=\frac{\rho}{4h}-8\epsilon,\qquad
D=\sum_{j=0}^{\min(4,a)}\binom aj,\qquad
s=\left\lceil\frac{8(a\ln2+\ln4)}{\Delta^2}\right\rceil.
```

If $`\Delta\gt0`$, at most $`(s+2)2^{sD^2}`$ accepted-address sets are
possible. In particular, fixed comparison parameters give a polynomial
number of record bits in a and cannot program arbitrary Boolean tables.
The bound concerns this near-unit fixed-point comparison. It does not
cover other acceptance thresholds or arbitrary multi-band generators.

### Literal branch fixity

Write one branch as $`U=C E`$ after pulling its Clifford walls left.
The axes of E are independent. Because $`UZ_i U^\dagger=Z_i`$ on each
address bit, $`EZ_iE^\dagger`$ is Pauli. An active axis would yield two
distinct Pauli terms, with no collisions among the independent axes.
Thus all E axes commute with each address $`Z_i`$, and C preserves the
address. A fixed work Clifford F makes the commuting work parts of the
E axes Z-type. In this frame E is a diagonal $`\omega^{p(x,y)}`$ with
$`\omega=e^{i\pi/4}`$ and p a sum of signed affine parity bits of address
and work coordinates. This uses the literal T/T-dagger eigenphases,
including axes supported only on the address.

Take the normalized stabilizer Choi vector $`|J\rangle`$. Pointwise
fixity on the code is equality between the phase-decorated
$`(F\otimes I)|J\rangle`$ and $`(FC(x)^\dagger\otimes I)|J\rangle`$.
By the [read-only Clifford form](READ_ONLY_TWO_LAYER_RIGIDITY.md#1-address-preserving-clifford-interlayers),
these have flat affine supports with fixed direction spaces and offsets
affine in x. Write their supports as $`b_i(x)+L_i u_i`$, with fixed
injective coordinate maps $`L_i`$. For equal directions, support
equality is an affine condition on x. Choose a fixed linear left
inverse for each $`L_i`$ on its image, extended to the whole space.
On the common support this expresses both $`u_i`$ as affine functions
of x and the left support coordinates. Ordinary stabilizer phases
there have mod-four affine sums and quadratic signs. The affine Pauli
shifts and the address Clifford scalar retain these degrees, with
their literal phases. The relative phase modulo eight therefore has
binary digit degrees at most $`1,2,4`$. Indeed the digits of a sum of
affine bits are the elementary symmetric polynomials of orders
$`1,2,4`$, while adding four times a quadratic sign changes only the
last digit. Equality of every digit at each fixed support coordinate
is a set of equations of degree at most four in x. If the direction
spaces differ the literal-fix set is empty.

On unequal supports the overlap has modulus at most $`1/\sqrt2`$,
by their flat magnitudes and the index of their intersection. On
equal supports, if the relative phase is nontrivial, its lowest
nonzero digit is one on at least $`1/2,1/4,1/16`$ of the support,
respectively, by Boolean minimum weight. The real losses there are
at least $`1-1/\sqrt2,1,2`$, respectively. In either case the loss in the
real normalized Choi overlap is at least $`1/8`$. This gap and the
degree-four equations apply to each branch separately, even when the
word moves the address between its physical boundaries.

### Convex sampling and the full-code gap

Let $`\alpha(x)=\sum_jp_j[U_j(x)J\ne J]`$. With $`\tau_J`$ the
normalized trace over the code inputs, the branch gap gives

```math
\alpha(x)/8\le \tau_J(J^\dagger(I-A_x)J)\le 2\alpha(x).
```

Because $`0\preceq A_x\preceq I`$, one has
$`I-A_x\preceq I-A_x^{2h}\preceq 2h(I-A_x)`$. Tracing the norm
premises therefore gives $`\alpha(x)\le8\epsilon`$ on accepted x
and $`\alpha(x)\ge\rho/(4h)`$ on rejected x. The argument also holds
when the two premises are imposed only on the normalized mean
squared acceptance on the code.

Sample s branch indices from the weights. Hoeffding and a union
bound over $`2^a`$ addresses give a sample whose mean fixity indicators
estimate their true means to within $`\Delta/4`$ simultaneously.
The classifier is a threshold on that sample. All equations for one
literal-fix set belong to the D-dimensional Boolean polynomial space
of degree at most four. Keeping a padded basis of their span uses
$`D^2`$ bits. This gives a joint record of $`sD^2`$ bits, with at most
$`s+2`$ threshold choices. For exactly accepted branches of positive
weight, the simultaneous fixity equations can instead be combined
into one common zero locus. The sampling and the Choi vectors are
proof objects, with no physical preparation or sampling granted to
the comparison circuit.

<a id="low-nullity-walk-table-capacity"></a>

## A width-free bound from linear trace compression

The positive comparison can also use an address-moving operator
$`A=\sum_jp_j U_j`$, with fixed convex weights and $`0\preceq A\preceq I`$
on the joint address and work space. Let $`J_x=|x\rangle\otimes J`$,
with k clean work inputs in the fixed stabilizer code J. Compare
the squared norms of $`A^h J_xv`$ with the same acceptance and rejection
thresholds as above. Put $`\delta=\rho/(2h)-\epsilon\gt0`$.
Each U may have its own chronological cut. Suppose the sum of its
two half-axis nullities at that cut is at most e. With
$`m=a+k`$ and $`s=e+m+1+\log_2(8/\delta)`$, the logarithm of the
number of possible accepted tables is at most

```math
O\!\left(\frac{a+1}{\delta^2}(m+s^2+1)^2\log(m+s+2)\right).
```

No work-width bound or address-preservation premise is needed.
In particular, a cut separating two physical T bands has zero
nullity, since each band has independent axes. At fixed k and
comparison gap the description is polynomial in a, so such
mixtures cannot cover arbitrary tables at any work width.

To see this, use $`I-A\preceq I-A^{2h}\preceq2h(I-A)`$ to separate
the mean branch responses $`\mathrm{Re}\,\tau_J(J_x^\dagger U_jJ_x)`$
at thresholds $`1-\epsilon`$ and $`1-\rho/(2h)`$. In a fixed
stabilizer frame for J, the normalized response is a sum of $`2^m`$
linear Pauli traces, using the expansion of the address and clean
projector. Each multiplier is the sign of the appropriate address
character. Apply the [linear trace net](AXIS_TRAJECTORY_BIAS.md#linear-trace-cut-dependence)
at coefficient accuracy $`2^{-m}\delta/8`$, giving pointwise
accuracy $`\delta/8`$ for the whole response. Sample
$`O((a+1)/\delta^2)`$ branches, using bounded real responses and a
union bound over all addresses, so their mean is within
$`\delta/4`$ of the true mean everywhere. Record the net entry for
each sampled branch. The resulting mean classifies every address
by the shared midpoint. This uses the linear trace net on the
physical words and does not require their sampled mixture to be
a native circuit.

At fixed k and gap, choose $`e_0=c\,2^{a/4}/\sqrt{a+1}`$ for a
sufficiently small constant c. The record bound excludes this
cap for typical tables. The conclusion still holds if branches
outside the cap have total weight at most $`\delta/8`$: replace them
by identity and the mean at any address changes by at most
$`\delta/4`$. Apply the same net and sampling to these modified
means at the remaining gap. A typical table therefore needs
positive weight on branches with large nullity at every cut.

<a id="two-band-walk-table-capacity"></a>

## A tagged decoder for two relative phase charts

A different bound applies to a relative representation with two
work charts and a fixed interior, even with dependent phases for
which the half-nullity net may be large. Use a work code of rank
$`2^{w-k}`$ and the same gap delta. Suppose each branch admits the
relative trace form below with degree-three modulo-eight phases
and affine index shifts. Supporting every prescribed table requires

```math
w+(a+1)^3=\Omega(2^{-k}\delta^2 2^a).
```

The bound applies to arbitrary fixed interior unitaries and convex
branch mixtures. The relative form is automatic for a completed
address-preserving two-band word, where the prior width-free bound
is stronger. The tagged argument also applies to more general
diagonal phase programs with the stated chart form.

### A returned address gives the two-band relative trace

At the midpoint write $`U=C_2^\dagger E_2^\dagger E_1 C_1`$, with each
E a transported independent-axis native band. For every address Z
character $`Z(z)`$, its two actual midpoint images agree:

```math
E_1P_1(z)E_1^\dagger=E_2P_2(z)E_2^\dagger,
\qquad P_i(z)=C_i Z(z)C_i^\dagger.
```

The [one-band support calculation](TWO_LAYER_DIAGONAL_RIGIDITY.md#1-model-and-full-space-diagonal-theorem)
identifies the span of the activated axes on either side as the
direction of that image's affine Pauli support. Sum these spans over
all z. They give one common isotropic span L of the active axes,
which commutes with both lists. Inactive axes need not commute across
lists. Their own-address commutation and their commutation with the
active factors imply that $`W=E_{2,\mathrm{act}}^\dagger E_{1,\mathrm{act}}`$
sends $`P_1(z)`$ to $`P_2(z)`$ literally.

In a fixed diagonal Clifford chart for L, W has a weighted-cubic
exponent $`p(u,v)`$ modulo eight. The shifts of its eigenbits induced
by the $`P_1(z)`$ span at most a directions. Choose binary coordinates
u along those shifts and v along a complement. Since the transported
images remain Pauli, each u-coordinate difference of p equals a
constant plus four times a binary linear form. Evaluate the difference
with the chosen u coordinate zero. Comparison of the unique
multilinear coefficients shows that the cubic terms containing that
coordinate vanish and the quadratic terms containing it have
coefficients divisible by four. Vary the chosen u coordinate with
all other variables zero to see that its linear coefficient is even.
Thus $`p(u,v)-p(0,v)`$ is the exponent
of a literal diagonal Clifford F. The residual $`W'=\omega^{p(0,v)}`$
commutes with every $`P_1(z)`$, so F sends those Paulis to $`P_2(z)`$.

In each original active phase replace its signed parity by its value
at u zero. This preserves its literal scalar as part of the restricted
parity phase. Keep every inactive phase unchanged. The projected
active word gives W', and each projected list remains commuting.
The projected active axes commute with all $`P_1(z)`$.
The second inactive list does also, since it commutes with W and all
$`P_2(z)`$. Pull $`C_1`$ to the left of both projected words to get
$`U=C B_2^\dagger B_1`$, with $`C=C_2^\dagger F C_1`$ an address-
preserving Clifford and each $`B_i`$ a commuting phase word in the
input frame. The projected lists need not be independent native
bands. This is an analytical decomposition of the actual word.

Each projected axis has only a Z part on the address, and the work
parts in each list commute. Choose a fixed work Clifford $`K_i`$
making them all Z-type. Then $`B_i(x)=K_i^\dagger D_i(x)K_i`$ with
diagonal $`D_i(x)`$. In the original address and each work chart, its
phase exponent modulo eight is a sum of signed affine parities,
hence has degree at most three after any binary affine substitution.
The same holds
for each relative diagonal $`R_i(x)=D_i(x)D_i(0)^\dagger`$, without
needing to encode its axis list.

Write $`C(x)=\lambda(x)P(x)C(0)`$ by the read-only Clifford form.
Set

```math
\begin{aligned}
K_0&=C(0)K_2^\dagger,&
M&=D_2(0)^\dagger K_2K_1^\dagger D_1(0),\\
S_x&=\lambda(x)(K_0^\dagger P(x)K_0)R_2(x)^\dagger,&
Q&=K_1JJ^\dagger K_0.
\end{aligned}
```

The variable Pauli in $`S_x`$ shifts its computational index by
a binary vector linear in x. Its Pauli phase and the literal Clifford
scalar can be included in the degree-three exponent modulo eight.
Direct multiplication gives
$`U(x)=K_0S_x M R_1(x)K_1`$. For $`r=\mathrm{rank}(J)`$ the branch
response is therefore

```math
\mu_U(x)=\tau_J(J^\dagger U(x)J)=r^{-1}\mathrm{Tr}(M R_1(x)Q S_x).
```

<a id="tagged-relative-comparison"></a>

### Tagging basis values keeps the relative comparison short

On the first chart, embed each work basis label y as
$`|y,t_1(y)\rangle`$, where its tag contains the modulo-eight
coefficients of the phase of $`R_1(x)`$ as a polynomial in x at
that y. A decoder can apply $`R_1(x)`$ from this tag alone.

On the second chart, write a basis label as $`(v,t)`$, where v
spans the image of the index shifts of $`S_x`$ and t is a complementary
coordinate. In this fixed linear chart write

```math
S_x|v,t\rangle=\omega^{q(x,v,t)}|v+Ax,t\rangle,
\qquad A\in\mathbb F_2^{s\times a},\quad s=\dim v\le a.
```

Embed the chart into $`|v,t,t_2(t)\rangle`$. Its tag contains the
phase coefficients in the at most 2a binary variables x and v,
at the given t. There are $`O((a+1)^3)`$ bits in either tag.
The transpose moves v by Ax and uses phase $`q(x,v+Ax,t)`$.
The tag is unchanged by the shift, so this decoder is unitary
also when tag registers have arbitrary computational values.
It needs only s and the matrix A as classical descriptions.

Write $`d_w=2^w`$ and use normalized-dimension Choi notation
$`|L\rangle=(I\otimes L)d_w^{-1/2}\sum_j|j,j\rangle`$.
The vectors $`|M^\dagger\rangle`$ and $`\sqrt{d_w/r}|Q\rangle`$
are unit vectors, since Q is a rank-r partial isometry. Apply the
same two basis embeddings to both vectors and encode their
superposition with one distinguishing qubit. In the first register
use the chart of $`S_x`$, and in the second that of $`R_1(x)`$.
The decoded off-diagonal measurement acts as
$`S_x^{\mathsf T}\otimes R_1(x)`$ between these embedded vectors.
It has norm one and expectation $`2^{-k/2}\mathrm{Re}\mu_U(x)`$ by the
trace formula. The embeddings are isometries, so adding the tags
changes neither this normalization nor the overlap.

Store one mixed state whose component j, with weight $`p_j`$,
contains its shift descriptor and tagged state in
$`2w+O((a+1)^3)`$ qubits. A measurement conditioned on the descriptor
gives expectation
$`2^{-k/2}\mathrm{Re}\sum_jp_j\mu_{U_j}(x)`$ without storing a
list of branches or weights. The positive-walk inequalities from the
previous section separate the unscaled mean at $`1-\epsilon`$ and
$`1-\rho/(2h)`$. Subtract the scaled midpoint and divide by two to
retain norm at most one. This gives correct signed guessing bias
$`\Omega(2^{-k/2}\delta)`$ at every address. The
[quantum random-access bound](../../docs/reference/SOURCE_CATALOGUE.md)
counts the descriptor bits as orthogonal states and lower-bounds
the encoding size by $`\Omega(2^{-k}\delta^2 2^a)`$. This proves the
claim. The encoding and decoder are analytical, without supplied
program states or free measurements in the native comparison.

<a id="third-comparison-chart"></a>

### A third chart costs the absolute column spread of one link

Consider the same fixed-point comparison when each branch response
has a three-chart trace representation

```math
\mu_U(x)=r^{-1}\mathrm{Tr}\!\left(
M_1R_1(x)M_2R_2(x)Q S_x\right).
```

Here the fixed links $`M_1,M_2`$ are unitary, Q is a rank-r partial
isometry, both relative diagonals have degree-three phase tags as
above, and $`S_x`$ has the same tagged monomial form. For $`D=2^w`$
define the intermediate spread

```math
u_k=\sum_j|(M_2)_{jk}|,\qquad
\mathcal L=D^{-1}\sum_k u_k^2.
```

Suppose the spread of every branch is at most a common cap L. In
the two-vector decoder, use a third register for the intermediate
index. Put $`p_{jk}=|(M_2)_{jk}|/u_k`$. For $`p_{jk}\ne0`$ give one
unnormalized vector the coefficient
$`\overline{(M_1)_{ij}(M_2)_{jk}}/\sqrt{p_{jk}}`$ at $`(i,j,k)`$, and
the other the coefficient $`\sqrt{p_{jk}} Q_{k\ell}`$ at $`(\ell,j,k)`$.
Zero entries contribute nothing. Their squared norms are
$`D\mathcal L`$ and r. The first follows by summing over the unit
columns of $`M_1`$, and the second by $`\sum_j p_{jk}=1`$.
Normalize using $`\sqrt{DL}`$ and $`\sqrt r`$ respectively, padding
the first on an orthogonal flag to restore its norm.

The tagged off-diagonal observable applies
$`S_x^{\mathsf T}\otimes R_1(x)\otimes R_2(x)`$ on the common
unpadded sector. Its overlap sums the three-chart trace with the
same literal phases. The resulting expectation is
$`2^{-k/2}\mathrm{Re}\mu_U(x)/\sqrt L`$. Encode the mixture of
branches as before. At gap delta this gives

```math
w+(a+1)^3=\Omega(2^{-k}\delta^2 2^a/L).
```

For a Clifford $`M_2`$ with binary Hadamard rank $`h_2`$ in the
tagged coordinate charts, every column has $`2^{h_2}`$ equal-magnitude
entries, giving $`\mathcal L=2^{h_2}`$. The estimate excludes square-root
width at fixed clean count and gap if $`h_2\le(1/2-c)a`$ for a fixed
positive c. It also applies to a non-Clifford link with the same
spread bound.

A different small parameter is the number of distinct phase tags
of $`R_1`$. If there are at most L tags, write
$`R_1(x)=\sum_\xi r_\xi(x)\Pi_\xi`$ in their fixed sectors. Use
$`M_1\Pi_\xi M_2`$ in the first vector and repeat Q once per tag in
the second. The sum of the first squared Frobenius norms is D and
the second is at most rL. The same decoded expectation follows
with the tag in place of j, again paying $`2^{-k/2}/\sqrt L`$.
These are criteria on a relative trace representation of a branch.
The physical middle-band orbits below still need a uniform spread
or tag-count estimate in such a representation.

<a id="three-band-middle-axis-pairs"></a>

### Three-band middle axes have singleton or pair orbits

The two-band argument has a structural extension before the readout
estimate. Write an exactly address-preserving three-band branch in
a common frame as $`C_3^\dagger E_3E_2E_1C_1`$, with independent
axis spans $`B_1,B_2,B_3`$. The address characters at the two cuts
around the middle band are Clifford involutions
$`K_z=E_1C_1Z(z)C_1^\dagger E_1^\dagger`$ and
$`L_z=E_3^\dagger C_3 Z(z) C_3^\dagger E_3`$, for address
label z. They satisfy $`E_2K_zE_2^\dagger=L_z`$.

The [one-band axis matching theorem](ONE_BAND_AXIS_MATCHING.md)
therefore makes each $`K_z`$ a signed permutation of the individual
middle axes. The [middle-orbit calculation](THREE_LAYER_NATIVE_STRUCTURE.md#3-middle-band-orbits-are-singletons-or-pairs)
uses the transported address subgroup by itself. The symplectic action
is affine in z, since the transvection corrections from the isotropic
first-band axes add without cross terms. Each middle axis therefore
has an affine orbit of basis vectors, necessarily a singleton or a
pair. The $`L_z`$ action has the same permutation, since the relative
diagonal Clifford fixes the labels in $`B_2`$.

For a swapped pair $`b,b'`$, the transvection identity gives
$`b+b'\in B_1`$. Applying the same argument to $`L_z`$ gives
$`b+b'\in B_3`$. Thus the pair parity label is in all three
spans and commutes with every rotation. In a fixed parity
sector the two signed middle T rotations of this pair multiply
to a Clifford rotation or a scalar, by substituting the fixed
relation between their eigenvalues. The pair parities are
sector coordinates of the actual word. They can share logical
address information, and projection can create dependent
axes in the exterior bands. These two effects still need a
relative description estimate before this gives a three-band
table-width bound.

The [field equality fixtures](../../tests/test_read_only_field_equality.py) enumerate finite parameter orbits, independent CRT lifts and projector rank profiles. The uniform spectral-gap, physical error and sparse-code dimension bounds use the analytical arguments above.
