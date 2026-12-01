# Clifford-seed copy obstructions from orbit structure and native depth

<a id="clifford-seed-copying-needs-noncommuting-symplectic-dynamics"></a>

[Encoded copy contract](ENCODED_DIRTY_COPY_INTERFACE.md) ·
[Clifford query rank](CLIFFORD_ORBIT_QUERY_RANK.md) ·
[Exact finite Clifford pilot](FIELD_COPY_CLIFFORD_PILOT.md)

A noncommuting Clifford seed orbit can admit a complete physical copy;
the linked four-address pilot supplies one. But noncommutation only by
Pauli factors cannot persist as a successful all-size field construction.
For seven or more address bits, a projectively involutive seed with commuting
symplectic orbit actions has copy error at least one sixty-fourth. The copy may
be an arbitrary unitary, with unrestricted depth and arbitrary helpers.

There is a separate native-depth restriction: for nine or more address
bits, **every Clifford seed**, of any projective order, has copy error at
least $`\sin(\pi/8)`$ when the copy has commuting absorbed Pauli axes.
The axes may be dependent and occupy any number of physical T bands.
The proof uses the copy's Pauli subgroup and a literal phase-degree bound.

The Clifford-seed case with noncommuting copy axes and the non-Clifford
seed case remain open under these tests. R96 and the general depth gap
retain their stated scopes.

## 1. Hypotheses and uniform error floor

Let $`x\in\mathbb F_2^p`$. On the full arbitrary carrier and every
helper, let Q be a literal additive Clifford representation:

```math
Q_xQ_y=Q_{x+y},\qquad Q_0=I.
```

Assume its binary symplectic matrix $`F(x)`$ has entrywise Boolean
degree at most d, where $`d\ge1`$. The one-query field shear has d equal
to one, including identity helper blocks. Let R be a fixed Clifford
whose projective order divides two; a Hermitian Clifford involution
is the principal case. Set

```math
R_x=Q_xRQ_x^\dagger,\qquad A(x)=S(R_x).
```

Suppose all matrices $`A(x)`$ commute. Equivalently, each actual
operator commutator of two orbit elements is a Pauli up to scalar.
It need not be a scalar, and the $`R_x`$ need not commute even
projectively. This is strictly broader than the commuting projective
orbit in the linked query-rank theorem.

For an arbitrary physical output bank Y of $`2^p`$ qubits and an
arbitrary fixed unitary C on carrier, outputs and helpers, define

```math
\eta=\max_x\|C(R_x\otimes I_Y)C^\dagger
                    -R_x\otimes X_{Y_x}\|.
```

**Theorem.** Under the stated hypotheses,

```math
p\ge5d+2\quad\Longrightarrow\quad
\eta\ge2^{-5d-1}.
```

In particular one field shear has

```math
p\ge7\quad\Longrightarrow\quad\eta\ge1/64.        \qquad(1)
```

The complete indicator echo has exactly this copy defect, as proved
in the encoded-copy interface. Completing the actual-adjoint echo
therefore does not remove (1). No sharpness of these constants is claimed.

## 2. A large address cube has a Pauli product

Because Q is an additive representation over a binary group,
$`F(x)^{-1}=F(x)`$. Hence

```math
A(x)=F(x)S(R)F(x),\qquad \deg A\le2d.
```

Projective order two makes every $`A(x)`$ involutive. Apply the
[commuting square-zero factorization](CLIFFORD_ORBIT_QUERY_RANK.md#multiplicative-degree-rank)
to these commuting involutions. It gives fixed commuting involutions
$`H_T`$ such that

```math
A(x)=\prod_{|T|\le4d}H_T^{x^T}.                     \qquad(2)
```

The factorization takes place in the ambient binary matrix group;
the individual factors need not be symplectic. Only the identity
for the original symplectic values is used here. In particular the
product of $`A(x)`$ over any affine cube of dimension $`4d+1`$ is I:
each degree-at-most-$`4d`$ Boolean coefficient sums to zero on that cube.
Substitution of affine coordinates cannot increase Boolean degree.

Choose independent directions $`a_1,\ldots,a_{4d+1}`$ and put
$`U=\langle a_1,\ldots,a_{4d+1}\rangle`$. Fix an order on U and define

```math
W_y=\prod_{u\in U}^{\rm fixed\ order}R_{y+u}.
```

Equation (2) makes $`S(W_y)=I`$. The kernel of the Clifford
symplectic action is the Pauli group including scalar phases, so
each $`W_y`$ is a Pauli up to scalar. No Hermiticity of this ordered
word is assumed. Exact covariance also gives

```math
W_y=Q_yW_0Q_y^\dagger.                              \qquad(3)
```

If v is the binary Pauli label of $`W_0`$, the label of $`W_y`$ is
$`F(y)v`$, of degree at most d. This step does not discard a Pauli
correction or assume that phases have low address degree.

## 3. A second cube gives a scalar relation with nonzero copy parity

Choose another $`d+1`$ independent directions, independent also of U,
and let V be their span. Use any fixed order on V. The Pauli label of

```math
\Omega=\prod_{y\in V}^{\rm fixed\ order}W_y
```

is the binary sum of $`F(y)v`$ over V, which vanishes by its degree
bound. Thus $`\Omega=\lambda I`$ for a scalar of modulus one.
Its literal phase need not be computed and need not be one.

Expanded as a word in the $`R_x`$, this product has length

```math
\ell=2^{4d+1}2^{d+1}=2^{5d+2}.
```

The direct-sum condition $`U\cap V=\{0\}`$ makes all its address
labels distinct. It contains every point of $`U+V`$ exactly once.
Its occurrence parity is therefore nonzero: the desired copied word
has the physical output factor

```math
X_{U+V}=\prod_{x\in U+V}X_{Y_x}\ne I.
```

Multiplying the approximate copy identities in exactly the same order
costs at most $`\ell\eta`$ by unitary telescoping. The actual product
is $`\lambda I`$, while the requested product is
$`\lambda I\otimes X_{U+V}`$. Their operator distance is two, since
the nonidentity output X word has a negative-one eigenspace. Hence
$`2\le\ell\eta`$, proving the theorem.

For a field shear this is a word of 128 distinct orbit elements:
four translated five-dimensional cubes. Arbitrary identity helpers
do not alter the symplectic degree, the scalar relation or the output
parity. The proof includes every carrier, output and reference input.

## 4. Perturbations and what a scalable construction must change

Let an actual seed be within epsilon of a seed covered by the theorem,
and let every actual query be within delta of the exact Q above, in
complete operator norm. Each actual orbit element is within
$`\epsilon+2\delta`$ of its reference. For any same copy C the two
copy defects consequently differ by at most
$`2\epsilon+4\delta`$. In the field case,

```math
\widetilde\eta+2\epsilon+4\delta\ge1/64
\qquad(p\ge7).                                      \qquad(4)
```

This is a distance-to-class statement. It does not infer a nearby
commuting symplectic orbit from small commutators, nor exclude
arbitrary non-Clifford seeds.

The four-address Clifford pilot has nonscalar central Pauli
commutators, and therefore lies inside the theorem's seed class.
It demonstrates a genuine finite copy mechanism, while (1) prevents
an all-size extension retaining that structure. A Clifford-seed route
at growing address size and arbitrarily small fixed error must allow
noncommuting symplectic actions, or change the query family beyond the
bounded-degree hypothesis. A non-Clifford seed is another possibility.
Each alternative still needs a paid complete copy; crossing this screen
alone is not a construction or an improved frame-depth theorem.
Section 5 further excludes a one-band copy for every Clifford seed at
large address size, even when its symplectic dynamics do not commute.

The [exact fixtures](../../tests/test_clifford_seed_copy_structure.py)
check the necessary degree inflation in (2), literal scalar phases of
translated Pauli words, and a sparse full-operator 128-address cube
relation on a field-shear orbit. Finite checks support the identities;
Sections 1--3 supply the all-size result.

<a id="arbitrary-clifford-seed-one-band-copy"></a>
<a id="one-band-clifford-seed"></a>

<a id="commuting-axis-clifford-seed-copy"></a>

## 5. Every Clifford seed fails with commuting copy axes

Let $`p`$ be the number of address bits, $`m=2^p`$, and let $`Q_x`$ be the literal CNOT field shear with identity on any additional arbitrary carrier wires. Let $`R`$ be any Clifford on the complete carrier A, and set $`R_x=Q_xRQ_x^\dagger`$. No order or Hermiticity assumption on $`R`$ is needed. The physical output bank Y has one qubit for each address. Consider an address-independent copy on A and Y of the form

```math
C=F D G,\qquad D|z\rangle=\omega^{\phi(z)}|z\rangle,\qquad
\omega=e^{i\pi/4},\qquad
\phi(z)=c+\sum_{j}\epsilon_j\ell_j(z)\pmod 8.
```

Here $`F,G`$ are arbitrary fixed Cliffords which may mix the carrier, output and every dirty helper, each $`\ell_j`$ is a binary linear parity, and each coefficient is an integer. A fixed scalar multiplying D has no effect. Define the complete error

```math
\eta=\max_x\|C(R_x\otimes I_Y)C^\dagger-R_x\otimes X_{Y_x}\|_{\rm op}.
```

**Theorem.** For $`p\ge9`$, $`\eta\ge\sin(\pi/8)`$. The hypothesis includes any number of physical T/T-dagger bands whose axes commute pairwise after absorbing the Clifford intervals. The axes may be dependent. The exclusion allows arbitrary width, gate count, and carrier, output and reference inputs.

### Which native words are covered

Absorbing the Clifford gates of a native word into a fixed endpoint yields rotations about signed Hermitian Pauli axes. For a single T gate the scalar-sensitive formula is $`T_P=e^{i\pi/8}e^{-i\pi P/8}`$. Every set of commuting axes has isotropic label span, so choose a single Clifford carrying an independent basis of that span to distinct Z labels. Each remaining axis, dependent or independent, is then $`(-1)^u Z^b`$. On a column z its T/T-dagger action is $`\omega^{\pm(u\mathbin\oplus(b\cdot z))}`$. A signed affine parity has $`u\mathbin\oplus\ell(z)=u+(-1)^u\ell(z)`$ as an integer, which gives the displayed $`\phi`$, including its scalar. Conjugating by the chosen coordinate Clifford modifies F and G only. No physical recompile or free adjoint is assumed and no gate is removed from the original ledger.

The diagonal phase has a unique multilinear form modulo eight.
Expanding each parity gives arbitrary constant and linear coefficients,
even quadratic coefficients, and cubic coefficients divisible by four.
Conversely, the parity identities are
```math
\begin{aligned}
2z_i z_j &= z_i+z_j-(z_i\oplus z_j),\\
4z_i z_j z_k &= (z_i\oplus z_j\oplus z_k)
 -(z_i\oplus z_j)-(z_i\oplus z_k)-(z_j\oplus z_k)
 +z_i+z_j+z_k .
\end{aligned}
```
Thus every phase of this weighted-cubic form is a sum of parity phases.

### Robust exactness for this native conjugation

For binary a, define $`\partial_a\phi(z)=\phi(z+a)-\phi(z)`$, where z+a denotes bitwise XOR. The derivative of a parity is zero if $`\ell_j(a)=0`$, and is $`1-2\ell_j(z)`$ otherwise. Conjugating the ordered Pauli $`X^aZ^b`$ by D multiplies its column phase by $`\omega^{\partial_a\phi(z)}`$. This is a constant times a product of S-type parity phases. Every conjugated Pauli is therefore a Clifford, and a Hermitian input and output stay Hermitian.

Two separation facts will be used. Distinct signed Hermitian Paulis are at operator distance at least $`\sqrt2`$: anticommuting ones have squared difference $`2I`$, and distinct commuting ones have a joint column with eigenvalue difference two. For a Hermitian Clifford U that is not projectively a Pauli and any signed Hermitian Pauli P, put $`V=P^\dagger U`$. The symplectic action of V is nonidentity, since a Clifford with identity symplectic action is a Pauli up to scalar. Indeed its conjugation signs are a binary character, so a Pauli cancels them, leaving a scalar. Pauli twirling gives

```math
|\tau(V)|^2=4^{-q}\sum_{P'}\tau(P' V P' V^\dagger),
```

where q is the full number of physical qubits, $`\tau`$ is normalized trace and P' ranges over unsigned Hermitian Pauli representatives. At most half of its binary labels are fixed by a nonidentity linear symplectic map. Only fixed labels contribute and their terms have magnitude at most one. Hence $`|\tau(V)|\le1/\sqrt2`$. The normalized Hilbert–Schmidt distance, bounded above by operator distance, proves

```math
\|U-P\|_{\rm op}\ge\sqrt{2-\sqrt2}=2\sin(\pi/8).
```

Suppose $`K,L`$ are Cliffords with $`\|DKD^\dagger-L\|\lt \sin(\pi/8)`$. The proof also works if this strict inequality holds after rephasing L. Let $`\mathcal M`$ be the Pauli label subgroup sent to Paulis by D. It contains all Z labels. It is linear by multiplication, and it has the form $`\mathcal M=\{(a,b):a\in A_0\}`$ for an X-direction subspace $`A_0`$. If v is in $`\mathcal M`$, conjugation of $`D\tau(v)D^\dagger`$ by $`DKD^\dagger`$ is within $`2\|DKD^\dagger-L\|`$ of a Pauli. The computed conjugate is a Clifford by the derivative formula. The separation bound forces it to be a Pauli, so $`S(K)\mathcal M=\mathcal M`$. Thus K preserves $`B=\mathcal M^\perp`$, the Z subspace annihilating $`A_0`$ under the binary dot product.

Use a fixed invertible binary coordinate change to make B the Z labels on an active coordinate set and $`A_0`$ the X labels on its inactive complement. This is a CNOT basis change, absorbed into the analytical endpoint coordinates. For each inactive i, $`D X_iD^\dagger`$ is a Pauli with the same X label, so $`\partial_{e_i}\phi(z)=2c_i+4 b_i\cdot z`$ modulo eight. At $`z_i=0`$ this derivative reads exactly the multilinear coefficients of $`\phi`$ containing i, with the factor $`z_i`$ removed. Hence terms involving any inactive coordinate have even linear coefficients, quadratic coefficients divisible by four, and zero cubic coefficients. They form a fixed diagonal Clifford $`D_{\rm cl}`$. Write $`D=D_0D_{\rm cl}`$ and $`K'=D_{\rm cl} K D_{\rm cl}^\dagger`$, with $`D_0`$ depending only on active coordinates. Its phase remains a sum of parities by evaluating the old phase at inactive zero. $`K'`$ still preserves B and $`DKD^\dagger=D_0 K'D_0^\dagger`$.

Put $`E=D_0 K'D_0^\dagger(K')^\dagger`$ and $`L'=L(K')^\dagger`$. Since $`K'`$ signed-permutes joint B eigenvalue sectors, E is diagonal on their active coordinates, identity on the inactive factor, with eighth-root eigenvalues up to one scalar. It commutes with all Paulis in $`B^\perp`$. Since $`\|E-L'\|\lt \sin(\pi/8)`$, the Pauli separation above forces $`L'`$ to fix each of them literally by conjugation. The Pauli commutant then makes $`L'`$ diagonal on the active coordinates as well. Being a diagonal Clifford, its eigenvalue ratios are fourth roots of unity: conjugating a single-coordinate X makes each edge phase difference a power of i, and these edges connect the computational cube. Thus the ratios of corresponding eigenvalues of E and $`L'`$ lie in a common scalar multiple of the eighth roots. Distinct such values have separation at least $`2\sin(\pi/8)`$. Each value is within strictly $`\sin(\pi/8)`$ of one, so they coincide. Therefore $`DKD^\dagger`$ and L agree projectively. This proof uses the endpoint distance directly and makes no assertion at equality of the strict rounding radius.

### Literal phase degree of a field-conjugated Clifford

Use the ordered Pauli section $`P(a,b)=X^aZ^b`$. For any fixed
Clifford U,

```math
U P(v)U^\dagger=i^{\phi_U(v)}P(S_Uv),
```

where $`\phi_U`$ is a polynomial modulo four with linear terms
and even-coefficient quadratic terms. Multiply the images of the
ordered X and Z generators to obtain this formula; their pairwise
commutation phases supply exactly the quadratic terms.

If the coordinates v depend on x with Boolean degree at most d, this
phase has a multilinear polynomial modulo four of degree at most 2d.
Indeed, a Boolean sum of monomials lifts modulo four to their ordinary
sum minus twice the sum of pairwise products. Terms with at least three
monomial factors vanish modulo four. A quadratic term already multiplied
by two needs only its Boolean product. These are exact finite-ring
identities, independent of the number of coordinates or monomials.

The field CNOT query is phase-free in this ordered section:

```math
Q_x P(v)Q_x^\dagger=P(F(x)v),\qquad\deg F\le1.
```

Consequently, for any fixed Pauli input, the Clifford

```math
K_x=G(R_x\otimes I_Y)G^\dagger
```

has output-label degree at most two and literal phase degree at most
four modulo four. Read the native conjugation from the right: G-dagger
contributes a fixed phase; the first Q makes the label affine; R
contributes phase degree at most two; the second Q makes the label
quadratic; G contributes phase degree at most four.

### The physical output sign has degree at most eight

Assume $`\eta\lt \sin(\pi/8)`$. Apply the preceding rounding to

```math
K_x=G(R_x\otimes I_Y)G^\dagger,\qquad
L_x=F^\dagger(R_x\otimes X_{Y_x})F.
```

Apply the fixed coordinate change above to F and G and absorb $`D_{\rm cl}`$ into G. Rename the resulting middle factors D and $`K_x`$. Then $`K_x`$ preserves the active Z group for every x, and $`D K_xD^\dagger=E_x K_x`$ agrees projectively with $`L_x`$. The phase of $`E_x`$ at a computational active label z is

```math
\Phi_x(z)=\phi(z)-\phi(g_x(z))\pmod8,
```

where $`g_x`$ is the active inverse affine map under $`K_x`$. In particular, the i-th bit of $`g_x(0)`$ is the sign bit of the signed Z Pauli $`K_x Z_iK_x^\dagger`$, evaluated on active output z=0.

The phase bound above gives ordered phase degree at most four on any fixed Pauli. Each signed Z image on the active quotient has an even modulo-four phase. Its multilinear coefficients are even by Boolean Möbius inversion, so division by two bounds each bit of $`g_x(0)`$ by degree four.

Fix a physical output $`t`$ and let $`P=F^\dagger Z_{Y_t}F=i^cX^aZ^b`$, with literal sign. The copy target forces

```math
\mathrm{Ad}_{E_xK_x}(P)=(-1)^{[x=t]}P.
```

Because $`E_x`$ is diagonal, conjugation by $`K_x`$ alone has exactly the same X label a as P, by comparing computational-column support. In the active coordinates write $`\alpha=a|_B`$. The active forward affine map of $`K_x`$ must therefore preserve this shift: applying $`K_x P K_x^\dagger`$ to an active label shifts it by $`\alpha`$, so $`g_x(z+\alpha)=g_x(z)+\alpha`$. This implication uses only the action on active eigenvalues, and allows the full inactive fiber to mix.

Write $`i^{\theta(x)}`$ for the ordered phase of $`K_xPK_x^\dagger`$. Its matrix element from the all-zero computational column to row a gives the literal phase identity

```math
4[x=t]\equiv 2(\theta(x)-c)
  + \partial_\alpha\phi(0)
  - \partial_\alpha\phi(g_x(0))\pmod8.
```

This equality is drawn from a full operator identity after rounding, with no initialized input introduced into the model. Each selected parity term of $`\partial_\alpha\phi(u)`$ has the form $`\epsilon_j(1-2\ell_j(u))`$. Since $`\ell_j(g_x(0))`$ has Boolean degree at most four, its integer lift modulo four has degree at most eight. The factor two therefore leaves degree at most eight modulo eight. The $`\theta`$ term has degree at most four modulo eight. The full right-hand side takes values only zero or four, so integer Boolean Möbius inversion shows that its multilinear coefficients are multiples of four modulo eight. Divide by four to obtain $`\deg_{mathbb F_2}[x=t]\le8`$. This contradicts the exact degree p of a p-bit singleton. Since the contradiction used strict $`\eta\lt \sin(\pi/8)`$, the claimed nonstrict lower bound follows.

### Scope, stability and exact fixtures

The earlier independent-band proof used [individual axis matching](ONE_BAND_AXIS_MATCHING.md#1-statement-with-signs-inactive-wires-and-error). Here the preserved active Z span and the fixed output probe suffice. The rounding radius specializes the [general third-level rounding lemma](NATIVE_CLIFFORD_TRANSPORT.md#1-a-robust-exactness-lemma-for-every-third-level-source) using the eighth-root ratios of the diagonal correction.

For a seed $`R=VPV^\dagger`$, one physical T band in V always
produces a Clifford seed. A construction with commuting copy axes
therefore needs a genuinely non-Clifford seed at this error scale.
A route retaining the Clifford seed needs a copy outside the fixed
Clifford–diagonal–Clifford class. The native cost and complete return
remain separate obligations.

If a seed is within epsilon of this Clifford class and each actual
query is within delta of the exact field shear, the same commuting-axis
copy obeys the distance-to-class bound

```math
\widetilde\eta+2\epsilon+4\delta\ge\sin(\pi/8),
\qquad p\ge9.                                         \qquad(9)
```

This follows by the full-operator triangle inequality. It does not
infer nearness to the class from small commutators or a finite fit.

The [exact fixtures](../../tests/test_one_band_clifford_seed.py)
check signed affine phase intersections, including an orthogonal
four-axis map that fails the cubic condition; literal native matching
phases and actual inverses with an arbitrary inactive helper; and a
field-shear example whose phase genuinely has degree four modulo four.
They also check the modulo-four lifts, the singleton comparison and
the removal of an inactive diagonal Clifford with seven dependent parity axes. These bounded checks support the displayed identities;
the analytic proof supplies the all-size error floor.

<a id="clifford-at-all-copy-boundaries"></a>

## 6. A copy that transports only Clifford prefixes has growing depth

Keep a Clifford seed and the literal CNOT field query. Suppose the
conjugated seed is Clifford up to scalar for every address after each
actual physical T/T-dagger band of the copy. Fixed Clifford walls may
be arbitrary. If the complete copy error is below $`1/\sqrt2`$ and there
are d such bands, then $`p\le4\cdot7^d`$. In this class the native copy
depth therefore grows at least logarithmically with p.

For a Clifford family $`K_x`$, suppose the image of every fixed ordered
Pauli has label degree at most h and a phase exponent modulo four of
degree at most $`2h`$. The degree bound in Section 5 starts this
invariant at $`h=2`$. A fixed Clifford wall preserves it by the
ordered Pauli product rule.

Consider the next band D, in fixed diagonal coordinates. Both
$`K_x`$ and $`D K_xD^\dagger`$ are Clifford. The Pauli-subgroup argument
of Section 5 applies at zero error. After absorbing the fixed diagonal
Clifford, the correction $`E_x=D K_xD^\dagger K_x^\dagger`$ is diagonal
Clifford with phase $`\Phi_x(z)=\phi(z)-\phi(g_x(z))`$ modulo eight.
At each fixed active label z, each bit of $`g_x(z)`$ is the sign of
an image of an active Z combined with its label evaluated at z. Its
Boolean degree is at most $`2h`$. Every parity of those bits has
integer lift of degree at most $`6h`$ modulo eight, since only products
of up to three Boolean monomials survive. Thus $`\Phi_x(z)`$ at fixed z
has degree at most $`6h`$.

Write the diagonal Clifford phase as
```math
\Phi_x(z)=c_x+2\sum_i a_i(x)z_i+4\sum_{i\lt j}b_{ij}(x)z_iz_j
\pmod8.
```
Work-coordinate differences at zero recover the coefficients
$`2a_i`$ and $`4b_{ij}`$. Their values are even or divisible by four,
respectively. Boolean Möbius inversion in x permits coefficientwise
division, so the $`a_i`$ modulo four and the binary $`b_{ij}`$ have degree
at most $`6h`$. On a Pauli with X label of degree at most h the
diagonal Clifford adds a shear of degree at most $`7h`$ to the Z
label. Its phase has degree at most $`8h`$ modulo four. The linear
phase terms multiply $`a_i`$ by the modulo-four lift of an X bit,
whose degree is at most $`2h`$. The quadratic cocycle terms already
have coefficient two and use the Boolean product of two X bits
and a shear entry. Adding the incoming phase proves the invariant
with $`h'=7h`$, since $`8h\le2h'`$.

At the final wall the actual and ideal transported Cliffords send any
physical $`Z_{Y_t}`$ to signed Paulis at distance below $`\sqrt2`$.
They therefore agree literally. The singleton sign has degree p,
whereas the invariant at the last band bounds it by $`4\cdot7^d`$.
The proof uses Clifford transport at every stated boundary. A copy
that leaves and then returns to the Clifford group falls outside
this recurrence.

<a id="two-copy-band-dressed-intersection"></a>

## 7. The two-band middle is constrained by a shared dressed span

Put two actual native bands in one Pauli frame and write the copy as
$`C=F E_2E_1G`$ with fixed Clifford walls. Write $`B_i`$ for the
binary axis span of band i. At one address let
$`K=G(R_x\otimes I)G^\dagger`$ and
$`L=F^\dagger(R_x\otimes X_{Y_x})F`$. Both are Clifford when
the seed is Clifford. Use $`S(K),S(L)`$ for their symplectic maps and set
```math
S_1=B_1+S(K)^{-1}B_1,\qquad
S_2=B_2+S(L)^{-1}B_2,\qquad
I_*=S_1\cap S_2 .
```
If the operator error at this address is below $`\sin(\pi/8)`$, then
```math
S_1=B_1+I_*,\qquad S_2=B_2+I_* .
```
In particular every mismatch direction at either end is represented
in the shared span modulo that band's own axes. If $`I_*=0`$, the
actual intermediate $`E_1 K E_1^\dagger`$ is Clifford up to scalar.

To prove this, compare the two intermediate operators
$`M=E_1KE_1^\dagger`$ and $`N=E_2^\dagger L E_2`$.
Their distance is at most the copy error eta. For a label in
$`S_1^\perp`$, both the input Pauli and its K image commute with
the first band, so M sends it to a signed Pauli exactly. N has
the corresponding property on $`S_2^\perp`$. Any label in
$`I_*^\perp=S_1^\perp+S_2^\perp`$ is the sum of one label from
each subspace. Multiply the images under M and N, respectively,
with the literal phase of the input Pauli product. The result
is within $`2\eta`$ of the Hermitian M image. It is a signed
Hermitian Pauli because a skew-Hermitian unitary Pauli has
normalized Hilbert–Schmidt distance $`\sqrt2`$ from any Hermitian
unitary. This gives uniform Pauli proximity on $`I_*^\perp`$.

For a label also in $`B_1^\perp`$, the M image is
$`E_1(KPK^\dagger)E_1^\dagger`$, a Hermitian Clifford. The
Clifford–Pauli gap of Section 5 forces this image to be Pauli
exactly. The individual native axes within a band are independent.
If a Pauli anticommutes with s of them, its band image contains
$`2^s`$ distinct nonzero Pauli coefficients. Thus its image is
Pauli precisely when its label commutes with the band. It follows
that $`S(K)(I_*^\perp\cap B_1^\perp)\subseteq B_1^\perp`$.
Taking symplectic orthogonals gives
$`S(K)^{-1}B_1\subseteq I_*+B_1`$. The proof with N and the
second band gives the other inclusion. Both reverse inclusions
follow from the definitions.

If $`I_*=0`$, K preserves $`B_1`$. The relative word
$`E_1(K E_1^\dagger K^\dagger)`$ then has commuting axes in
$`B_1`$ and is a parity-phase diagonal in fixed Clifford
coordinates, so M sends every Pauli to a Clifford. The subspace
argument puts every image within $`2\eta`$ of a Pauli. The gap forces
exact Pauli images throughout and M is Clifford.

For a literal field orbit and $`p\gt196`$, a successful two-band
copy below this error must have $`I_*\ne0`$ for some address.
Otherwise M is Clifford at every address. The second band then has a
Clifford input and a Clifford comparison L within the rounding
radius of Section 5, so its output is Clifford as well. The
prefix theorem in Section 6 would give $`p\le4\cdot7^2`$.
This is a test of the actual two-band mechanism. A large shared span
still leaves the coherent copy identity to prove.
