# A six-layer lower bound for one-clean complex frames

[Current frontier](../../docs/OPEN_PROBLEM.md) · [Earlier complete-return bounds](ROBUST_DECISION_BIAS.md) · [Research index](../README.md)

This result, **R106**, excludes five native T layers for the prescribed
phase-dressed complete frame at fixed error and square-root physical width.
The proof combines a short description of five-layer endpoint statistics
with independent four-qubit frame blocks. One finite local inequality is
computer assisted; its complete integer certificate is included below.

The theorem uses one initialized qubit and arbitrary dirty inputs, including
reference entanglement. It does not bound elementary Clifford count or
T-count. It therefore applies, in particular, when those counts are also
restricted to the existing simultaneous budgets. It changes neither the
general upper bound nor the asymptotic order of the open depth gap.

<a id="six-layer-lower-bound"></a>

## 1. Statement and complete-operator contract

Write $`N=2^n`$. In the rotation convention used here,

```math
R(\theta)=
\begin{pmatrix}\cos\theta&-\sin\theta\\
\sin\theta&\cos\theta\end{pmatrix}.
```

At level $`j=0,\ldots,n-1`$, the layer $`L_j`$ applies
$`R(\theta_{j,p})`$ on each ordered computational pair

```math
|p\,0\,0^{n-j-1}\rangle,\qquad |p\,1\,0^{n-j-1}\rangle,
\qquad p\in\mathbb F_2^j,
```

and fixes the remaining basis vectors. Empty strings are omitted. The target
is the complete prescribed operator

```math
W=D_\phi L_{n-1}\cdots L_0,\qquad
D_\phi=\sum_{x\in\mathbb F_2^n}e^{i\phi_x}|x\rangle\langle x|.
```

Let $`q=n+b+1`$ be the total physical width, with b dirty qubits and
one clean qubit. Let $`J|\Psi\rangle=|\Psi\rangle|0\rangle`$ append
that clean qubit. The required approximation is

```math
\|VJ-J(W\otimes I_b)\|_{\rm op}\le\varepsilon,
\qquad \varepsilon=1/64.
```

The norm includes all system columns, arbitrary dirty states entangled with
references, clean leakage, workspace return and the target's literal scalar
phase. The circuit has arbitrary Clifford interlayers and physical parallel
layers of T or T-dagger gates on distinct wires. Its gate word, layout and
classical preprocessing may depend on all target parameters.

**Theorem R106.** For every fixed $`K\gt0`$, there is an
$`n_0(K)`$ such that, for every $`n\ge n_0(K)`$, some targets W in
this family cannot satisfy the displayed approximation with
$`q\le K\sqrt N`$ and at most five native T layers. This holds with
unrestricted gate counts at the stated width.

The hard family can be chosen with the first $`n-4`$ rotation layers
equal to identity, every remaining angle on the fixed 1,024-point grid
$`2\pi\mathbb Z/1024`$, and all output phases in
$`\{1,i,-1,-i\}`$. Almost every independent choice from this finite
block ensemble is hard as n grows. The assertion is worst-case, not a
lower bound for every frame.

Consequently the existing fixed-accuracy square-root-width frontier for
the phase-dressed family has lower bound six. The
[general logarithmic upper](ALL_PRECISION_LINEAR_DEPTH.md) remains
$`O(\log(n+2))`$. This proof does not raise the lower bound for the
all-real subfamily; its existing five-layer lower bound retains its scope.

The proof below deliberately establishes this width-bounded theorem. It
does not use or assert a width-independent strengthening or a necessary
intersection rank for six-layer circuits.

## 2. Binary Paulis, probabilities and descriptions

Modulo phase, M-qubit Paulis have labels in $`\mathbb F_2^{2M}`$.
Write $`[u,v]`$ for their alternating commutation form. An isotropic
subspace has pairwise commuting labels; a Lagrangian has dimension M.
A projective Clifford is specified by its binary symplectic matrix and
$`2M`$ generator-sign bits. Native Clifford scalar phases are eighth
roots, with $`\omega=e^{i\pi/4}`$.

For a commuting family of ell signed Pauli measurements, let
$`m_y`$, $`y\in\mathbb F_2^\ell`$, be its signed moments. Walsh
inversion gives its outcome law. If every reconstructed moment has additive
error at most eta, Parseval and Cauchy-Schwarz give

```math
\mathrm{TV}(p,\widetilde p)
\le \tfrac12\,2^{\ell/2}\eta.
```

Here the right side means half the l1 error even if the reconstructed vector
has negative entries. Choosing one actual outcome law from each occupied
description class instead gives a net of genuine probability laws with at
most twice this radius. We only count descriptions; their classical decoding
time is unrestricted.

<a id="product-magic-count"></a>

## 3. A Clifford with large product-magic overlap has a short description

Put

```math
|h\rangle=\cos(\pi/8)|0\rangle+\sin(\pi/8)|1\rangle,
\qquad t=1+\log_2(1/\eta),\quad 0\lt\eta\le1.
```

**Product-magic counting lemma.** The logarithm of the number of
projective k-qubit Cliffords C satisfying
$`|\langle h^{\otimes k}|C|h^{\otimes k}\rangle|\ge\eta`$ is

```math
O\!\left(kt\log(k+2)\right).
```

The constant is absolute. Including a native eighth-root scalar costs three
more bits. The case $`k=0`$ consists only of such scalars.

### 3.1. Pauli characteristic law and sparse inverse subspaces

For a pure k-qubit state xi and Hermitian Pauli representatives, define

```math
a(v)=\langle\xi|P_v|\xi\rangle,\qquad
\pi(v)=2^{-k}a(v)^2.
```

Pauli orthogonality gives $`\sum_v\pi(v)=1`$. Expanding
$`\mathrm{Tr}(\rho P_w\rho P_w)=a(w)^2`$ in the Pauli basis also
gives the exact Fourier identity

```math
\mathbb E_{v\sim\pi}(-1)^{[w,v]}=a(w)^2.
```

If C has symplectic matrix S and overlap at least eta, expanding
$`\mathrm{Tr}(\rho C\rho C^\dagger)`$ and taking absolute values
shows that the Hellinger affinity of pi and its pushforward by S is at
least $`\eta^2`$. Affinity cannot decrease under a marginal, by
Cauchy-Schwarz on each fiber.

For $`\xi=h^{\otimes k}`$, the characteristic law is a product law:
at one site its probabilities on $`I,X,Z,Y`$ are
$`1/2,1/4,1/4,0`$. Choose one axis $`e_i=X_i`$ or $`Z_i`$ at
each site. The parities $`[e_i,v]`$ are independent with bias 1/2.
For any label w, its parity bias is nonnegative and at most
$`2^{-|\mathrm{supp}(w)|}`$.

Choose an integer $`T=\lceil C_0t\rceil`$ for a sufficiently large
absolute constant. In the preimage $`S^{-1}L`$ of
$`L=\mathrm{span}\{e_i\}`$, the labels of weight at most
$`2T`$ span a subspace of codimension less than T. Otherwise choose
T members of the original inverse basis independent modulo that sparse
span. Every nonzero combination has weight greater than $`2T`$.
The corresponding T parities under the pushforward law have every
nontrivial Fourier coefficient at most $`2^{-2T}`$. Fourier inversion
therefore bounds their point probabilities by twice the uniform law.
Under pi they are independent bias-1/2 bits. Their affinity with uniform is

```math
c^T,\qquad c=\frac{\sqrt3+1}{2\sqrt2}\lt1.
```

The two marginal laws thus have affinity at most
$`\sqrt2c^T\lt\eta^2`$, a contradiction. If $`k\lt T`$, the
codimension assertion holds directly.

The argument also applies to a list of labels with disjoint supports and
biases 1/4. Replace c by
$`(\sqrt{5/4}+\sqrt{3/4})/2\lt1`$. Each inverse subspace in
either case can be stored by a basis with at most k vectors of weight
$`O(t)`$ and $`O(t)`$ dense exceptions. Its description uses
$`O(kt\log(k+2))`$ bits.

### 3.2. Six inverse subspaces determine the map up to few choices

First suppose k is positive and even. Use the all-X and all-Z spaces.
Also use two perfect matchings of the sites, the two alternating edge sets
of a cycle of length k, with permutation matrices $`P_1,P_2`$.
For each matching, split the graph basis
$`X_i Z_{P_j i}`$ into two lists, one selected endpoint from each
edge in one list and the other endpoints in the other. Each list has
disjoint supports and bias 1/4. Store the preimages of these six spaces.

Two symplectic maps giving these same inverse spaces differ, on the target
side, by a map preserving both coordinate spaces. It has the form
$`\mathrm{diag}(B,B^{-T})`$. Preservation of both graph spaces gives

```math
B^T P_j B=P_j\quad(j=1,2),\qquad
B(P_1^{-1}P_2)=(P_1^{-1}P_2)B.
```

The permutation $`P_1^{-1}P_2`$ has two cycles. A commuting binary
matrix is determined by the image of one standard basis vector per cycle,
so there are at most $`2^{2k}`$ remaining possibilities. For k=2,
the matchings coincide and the permutation has two one-element cycles,
giving the same bound. Add the generator signs.

For odd k, apply this count to $`C\otimes I`$ tested on
$`h^{\otimes(k+1)}`$. This injects the original set into the
even-size set. It is a counting device, not an ancillary qubit supplied
to the compiler. The claimed description bound follows.

<a id="spectator-removal"></a>

## 4. A common spectator code gives a signed moment net

Consider an exact Clifford representation
$`y\mapsto G_y`$ of $`\mathbb F_2^\ell`$, tested on
$`\xi=h^{\otimes k}|0^s\rangle`$. Assume its symplectic action
is $`T_y=I+A_y`$, with $`A_y`$ linear in y. The representation
is exact, including generator signs and scalar phases.

Call y significant when $`|\langle\xi|G_y|\xi\rangle|\ge\eta`$.
Choose a basis $`y_1,\ldots,y_v`$ of their span H from the
significant set, with $`v\le\ell`$. Outside H we will reconstruct
the moment as zero. Put $`F_i=G_{y_i}`$.

### 4.1. Only few spectator checks can move

Let $`S_0`$ be the span of the s spectator Z checks. For each i,
the squared overlap is at most the probability that xi passes the signed
checks $`F_i^\dagger S_0F_i`$. Suppose r independent spectator-X
syndromes occur among these checks. At most a fraction $`2^{-r}`$
of the stabilizer sum can contribute to its expectation on xi. The
zero-syndrome subgroup, modulo its intersection with $`S_0`$, gives
u independent commuting labels on the magic wires.

Its signed test probability is at most $`\lambda^{u/2}`$, where
$`\lambda=(1+1/\sqrt2)/2\lt1`$. To see this, choose u independent
binary coordinate pivots for this subgroup. They occupy at least u/2
distinct sites; keep one pivot from each. On a uniform subgroup label these
selected bits are independent fair bits. Each occupied selected site costs
at least a factor $`1/\sqrt2`$ in the modulus of its product-magic
Pauli expectation. Averaging proves the bound, regardless of check signs.
Consequently

```math
\eta^2\le2^{-r}\lambda^{u/2},\qquad
\mathrm{codim}_{S_0}(S_0\cap T_{y_i}^{-1}S_0)=r+u=O(t).
```

Define

```math
S'=\{z\in S_0:T_{y_i}z\in S_0\text{ for every }i\}.
```

Its codimension in $`S_0`$ is $`p=O(\ell t)`$, and $`p\le s`$.
Linearity of $`A_y`$ implies the same condition for every y in H.
The group law then makes $`S'`$ invariant: for $`z\in S'`$ and
$`y,z'\in H`$, the vector $`T_{z'}T_yz=T_{z'+y}z`$ remains
in $`S_0`$. Each significant generator also preserves the positive
check signs, since a negative common check would force its tested overlap
to vanish.

A spectator-only CNOT change of coordinates sends $`S'`$ to trailing
standard Z checks and fixes the spectator zero state. Restrict to this
code and delete those trailing wires. The induced operators are genuine
Cliffords on $`k+p`$ qubits: they preserve the Pauli normalizer modulo
the checks. They retain exact multiplication and phases. Indeed, nonzero
native Clifford entries are eighth roots times powers of $`1/\sqrt2`$;
restriction selects a submatrix, so a comparison with a normalized Clifford
lift fixes the remaining scalar to an eighth root. No unknown continuous
phase is discarded.

The physical coordinate change need not be stored: the requested scalar
moments are now tested on the known smaller state
$`h^{\otimes k}|0^p\rangle`$.

### 4.2. Counting each reduced generator

For a reduced generator F, its zero-spectator Kraus block has the form

```math
K_F=\langle0^p|F|0^p\rangle=\gamma C\Pi,
\qquad |\gamma|\le1,
```

where C is a k-qubit Clifford and Pi a stabilizer projector of codimension
at most p. One derivation inserts the p pulled-back output checks onto the
input stabilizer code. A commuting check is redundant, inconsistent, or
imposes one logical condition. A check anticommuting with an existing
one replaces it by a scaled Clifford isometry: a quarter turn generated
by their Pauli product realizes the normalized projection on the old
eigenspace. Completing the surviving symplectic bases extends the resulting
code identification to C.

Expand Pi into its signed Pauli average. The significant overlap and
$`|\gamma|\le1`$ imply that some Pauli-dressed $`CP`$ has
product-magic overlap at least eta. Section 3 therefore bounds the number
of possibilities for the symplectic matrix $`S_C`$ by
$`2^{O(kt\log(k+2))}`$.

Let B be the active-to-active block of F's symplectic tableau. Active
input labels whose images have no spectator X form a subspace of
codimension at most p. For each such label u the Kraus intertwining is

```math
K_F P_u=\pm P_{Bu}K_F.
```

It implies that $`P_u`$ preserves Pi and that $`P_{Bu}`$ and
$`CP_uC^\dagger`$ agree projectively on the output code. Their label
difference is consequently an output stabilizer check, in a span of
dimension at most p. Thus $`\mathrm{rank}(B-S_C)\le2p`$.
Store that difference by a rank factorization. Every remaining block of
the tableau has at least one side on the $`2p`$ spectator coordinates.
Including generator signs and the native scalar, one reduced F uses

```math
O\!\left(kt\log(k+2)+(k+p)p+k+p+1\right)
```

bits. The zero-magic case uses the direct spectator tableau bound.

### 4.3. Reconstructing the entire moment table

Record the v reduced signed Cliffords, the basis indices $`y_i`$,
and the dimensions. On H, multiply the recorded generators in a fixed
basis order and evaluate their overlap with the known smaller state. This
recovers the true signed moments exactly, including interference. Outside
H their magnitudes are below eta. The total description length is

```math
O\!\left(
\ell\{kt\log(k+2)+(k+p)p+k+p+1\}+\ell^2+\log(M+2)
\right),\qquad
M=k+s,\quad p\le\min\{s,O(\ell t)\}.
```

Take $`\ell=n+4`$, $`\eta=2^{-2\ell}`$ and $`M\le2q`$.
At $`q\le K\sqrt N`$, this is bounded by

```math
O_K\!\left(\sqrt N(n+1)^3+(n+1)^5\right)=o(N).
```

The probability net radius is at most $`2^{\ell/2}\eta`$, which
tends to zero. Counting all integers $`q\le K\sqrt N`$, all
possible active counts and dimensions costs only another $`O_K(n+1)`$
bits. No choice of dirty width within the cap is omitted.

<a id="endpoint-statistics"></a>

## 5. Every five-layer circuit supplies such endpoint statistics

Pad shorter circuits with empty T banks. Complete the signed axes of its
first and last banks to input and output Lagrangians, transported through
the outer Cliffords. Their output and transposed-input Paulis define a
joint Lagrangian $`\mathcal M`$ on the normalized physical Choi state

```math
|V\rangle=(V\otimes I)|\Phi_q\rangle,\qquad
|\Phi_q\rangle=2^{-q/2}\sum_z|z,z\rangle.
```

For a stabilizer code with check space S and ell logical qubits, the image
of $`\mathcal M\cap S^\perp`$ in $`S^\perp/S`$ is a logical
Lagrangian. Its kernel is $`\mathcal M\cap S`$, and

```math
\dim(\mathcal M\cap S^\perp)
=\dim\mathcal M-\dim S+\dim(\mathcal M\cap S).
```

Choose signed commuting lifts of a basis of that logical Lagrangian.
The signs, generator ordering and outcome-bit labels specify an oriented
logical stabilizer basis, with $`O(\ell^2)`$ bits of choices.

The outer T banks commute with these tests and cancel from every moment.
The adjacent T banks conjugate their Pauli factors to Cliffords. Absorbing
fixed Clifford interlayers into the probes leaves

```math
2^{-q}\mathrm{Tr}(C_y D E_yD^\dagger)
=\langle D|(C_y\otimes E_y^T)|D\rangle,
\qquad |D\rangle=(D\otimes I)|\Phi_q\rangle,
```

where D is the central physical bank. The joint probes form an exact
representation of $`\mathbb F_2^\ell`$. Transposition reverses the
input products, whose factors commute, so it introduces no projective
cocycle. Each input probe is an involution; transposition inverts its
binary symplectic action and therefore leaves that action unchanged.
Conjugating a Pauli by a transversal T bank gives a Pauli times
S or S-dagger on its active X coordinates. Its symplectic map is identity
plus fixed transvections activated linearly in y. Fixed conjugations and
tensoring the two halves preserve this property.

Each active Bell pair of $`|D\rangle`$ decodes by CNOT to an
equatorial magic qubit and a zero. A local Clifford sends the magic qubit
to h; inactive pairs decode to stabilizers. Section 4 therefore applies
with $`k+s=2q`$. The orientation choices and probability descriptions
together give only $`2^{o(N)}`$ possible approximate laws at the
permitted width. This statement allows unrestricted Clifford counts,
unrestricted T-counts within the five banks and arbitrary target-dependent
choices of every Clifford.

<a id="random-block-rejection"></a>

## 6. Independent four-level blocks reject every described law

Set $`s_*=4`$, $`d=16`$, $`m=n-4`$ and $`P=2^m`$.
Set the first m rotation levels to identity. Then

```math
W=\bigoplus_{t\in\mathbb F_2^m} W_t,\qquad
|\psi\rangle=P^{-1/2}\sum_t |t\rangle|w_t\rangle,
\qquad |w_t\rangle=d^{-1/2}\mathrm{vec}(W_t).
```

Choose every block independently: its fifteen angles are uniform on
$`2\pi\mathbb Z/1024`$ and its sixteen row phases uniform on
$`\{1,i,-1,-i\}`$. Multiplying any block by i preserves its law.

Embed psi in the physical Choi space by copying the prefix to input and
output, adding dirty Bell pairs, and setting both clean coordinates to
zero. The code checks are the m copied-prefix ZZ checks, the $`2b`$
dirty Bell checks and the two clean Z checks. Thus its logical dimension
is $`\ell=2n-m=n+4`$, as used above.

### 6.1. The unrestricted clean-one branch costs a factor of two

Every lifted test commutes with the input-clean Z. Its law Q on the full
physical Choi state is consequently

```math
Q=\tfrac12 Q_0+\tfrac12 Q_1.
```

The second law is unrestricted. On the normalized input-clean-zero branch,
the initialized-isometry error bounds the Euclidean distance to the encoded
psi by epsilon, including both dirty and reference coordinates. Hence
the corresponding measurement law $`Q_0`$ is within epsilon in total
variation of the ideal logical law. There is no assumption on the
clean-one branch, and no extra clean input is supplied by using the Choi
state as an analytic test.

Fix any oriented logical stabilizer basis and any genuine predicted law
$`Q'`$ from the net. We show that a random target can be implemented
by a circuit with this basis and a law within the vanishing net radius
of $`Q'`$ only with probability $`\exp(-\Omega(P))`$.

### 6.2. Measurements with large prefix-shift rank

Let r be the rank of the logical measurement's projection onto prefix-X
labels. Every basis vector has a prefix marginal uniform on an affine set
of $`B=2^r`$ prefixes. Conditional on a supported prefix, its local
ket is a stabilizer ray on eight bits. For one fixed basis vector these
conditional rays form one Pauli orbit with equal multiplicities: a
commuting stabilizer label with a prescribed prefix shift transports one
conditional ket to another by a local Pauli. Different lifts differ by a
stabilizer of that ray. The orbit has at most $`4^8`$ elements.

Write $`p_j=|\langle e_j|\psi\rangle|^2`$ and
$`\mu_j=\mathbb E p_j`$. Apart from a fixed normalization,
the amplitude is a sum of B independent complex variables of modulus at
most one. Their laws are invariant under multiplication by i, so their
means vanish and their real covariance matrices are isotropic. When
$`\mu_j\gt0`$, at least $`B/4^8`$ summands have second moment
bounded below by an absolute positive constant. This uses only the finite
set of local stabilizer rays and the finite block ensemble.

As r grows, the normalized sum therefore obeys the two-dimensional
Lindeberg central limit theorem uniformly over all these choices: after
variance normalization the largest summand is $`O(B^{-1/2})`$ and
the total covariance is $`I_2/2`$. Expanding the fourth moment gives
a uniform bound. Thus $`p_j/\mu_j`$ converges to a mean-one
exponential in the Wasserstein metric of order one. Uniformity also follows
by applying this triangular-array argument to any sequence of choices.
It controls $`x\mapsto(x/2-a)_+`$ uniformly in $`a\ge0`$.

Define $`F=\sum_j(p_j/2-Q'_j)_+`$. The exponential expectation is
$`\mathbb E(X/2-a)_+=e^{-2a}/2`$. Weighting by $`\mu_j`$,
using $`\sum_j\mu_j=1`$, and applying Jensen gives

```math
\mathbb EF\ge e^{-2}/2-o_{r\to\infty}(1),
```

uniformly in $`Q'`$; indices with $`\mu_j=0`$ contribute nothing.

Changing H blocks changes psi in norm by at most $`2\sqrt{H/P}`$,
and changes F by at most the same amount. This yields exponential
concentration at every fixed deviation. For completeness, the Hamming
distance to a median half-set is one-Lipschitz in each independent block.
Its median is zero. The bounded-differences inequality gives mean
$`O(\sqrt P)`$ and upper tail $`\exp(-\Omega(P))`$ above any
fixed positive fraction of P. A deviation of F by Delta from its median
requires at least $`P\Delta^2/4`$ changed blocks. Apply the distance
bound to each median half-set. Since F is bounded, its mean and median
differ by $`o(1)`$.

For a sufficiently large fixed $`r_0`$, this proves, uniformly for
$`r\ge r_0`$ and large n,

```math
\Pr\{F\le0.02\}\le e^{-cP}
```

for a fixed $`c\gt0`$. A successful circuit would instead give
$`F\le\varepsilon/2+\mathrm{TV}(Q,Q')`$: use
$`Q\ge Q_0/2`$ coordinatewise and the total-variation bound from
Section 6.1. The right side tends to $`1/128\lt0.02`$.

### 6.3. Measurements with small prefix-shift rank

Now let $`r\lt r_0`$. Retain just those measurement labels with zero
prefix-X part. They contain exactly $`m-r`$ independent pure
prefix-Z checks, identifying cosets c of $`B=2^r`$ prefixes.
Indeed, the pure prefix-Z intersection is the annihilator of the
prefix-X projection. The remaining eight independent local labels form
a Lagrangian on the eight local qubits: their symplectic brackets have no
prefix contribution. For each t the same local stabilizer basis is measured,
up to an outcome-label shift $`\alpha(t)`$.

The physical lifts commute with dephasing the input prefix, the dirty Bell
projector and both clean Z checks. Commutation with copied-prefix checks
forces matching prefix shifts on input and output, here both zero.
In the normalized input-clean-zero and fixed-input-prefix branch, project
onto matching output prefix, clean output zero and the dirty Bell state.
The retained local ket is

```math
d^{-1/2}\mathrm{vec}(W_t+E_t),\qquad
\|E_t\|_{\rm op}\le\varepsilon.
```

The bound follows by compressing the isometry error to the prefix and
clean sectors and taking the normalized dirty partial trace. The latter
is operator-norm contractive because it averages diagonal compressions
to a dirty orthonormal basis. Omitted sectors have nonnegative
measurement probabilities.

All rays in a local stabilizer basis have the same Schmidt rank h across
output/input and equal nonzero Schmidt coefficients. Their reshaped
matrices therefore have trace norm $`\sqrt h`$. With

```math
a=\varepsilon\sqrt{h/d},\qquad
p_{t,j}=|\langle e_{j+\alpha(t)}|w_t\rangle|^2,\qquad
m_c=B/P,
```

the amplitude perturbation is at most a. Positivity and the clean-branch
factor give the necessary coordinatewise inequality

**Inequality (1).**

```math
\frac{Q_{c,j}}{m_c}
\ge\frac1{2B}\sum_{t\in c}(\sqrt{p_{t,j}}-a)_+^2.
```

The [exact local certificate](#exact-local-certificate) establishes a
uniform $`\kappa\gt0`$ such that, for every local stabilizer basis,

**Inequality (2).**

```math
\sum_j(\sqrt{p_j^*}-a)_+^2\ge2+\kappa,\qquad
p_j^*=\max_{W_t}|\langle e_j|\mathrm{vec}(W_t)/\sqrt d\rangle|^2,
```

where the maxima are over the specified finite ensemble. One may take
$`\kappa=10^{-5}`$ from the certified margin below.

Here is an explicit uniform rejection argument. Put
$`\delta=\kappa/4`$. At least a fraction
$`\delta/(1+\delta)`$ of the equiprobable cosets satisfy
$`\sum_jQ'_{c,j}\le(1+\delta)m_c`$. Otherwise their total
probability would exceed one. For each such coset, the sum over j of
the separate maxima of the right side of (1) is at least
$`1+\kappa/2`$. Independence of its B blocks permits these
individual maxima, and the outcome shifts only permute the local list.
Some outcome therefore has a maximal excess over
$`Q'_{c,j}/m_c`$ at least $`\kappa/(4d^2)`$.

Choose that outcome and one maximizing block tuple before sampling.
The tuple occurs with probability at least $`2^{-182B}`$:
each block has fifteen ten-bit angles and sixteen two-bit row phases.
Since $`B\le2^{r_0}`$ is bounded, this is uniformly positive.
These events are independent between cosets. A Chernoff bound implies
that a positive fraction of eligible cosets realize the excess, except
with probability $`e^{-c'P}`$. Summing (1) over their chosen outcomes
forces a fixed positive total-variation distance between Q and
$`Q'`$. This contradicts the vanishing net radius. The constants
can be extremely small, but are independent of n, the measurement and
the predicted law.

### 6.4. Union bound and quantifiers

For every oriented logical basis and every probability-net representative,
the probability of a successful target is at most
$`\exp(-c_*P)`$ for a common $`c_*\gt0`$. Both prefix-rank
cases were uniform in these choices. The number of orientation and circuit
descriptions at all widths $`q\le K\sqrt N`$ is
$`\exp(o_K(N))`$, while $`P=N/16`$. Their union therefore
has probability tending to zero exponentially in N.

This proves the theorem for all sufficiently large n, with the threshold
allowed to depend on fixed K. Circuit-specific compilation and measurements
were included in the union. The argument uses the necessary consequence
of the full operator contract, so its phase-insensitive Choi test also
excludes the stronger literal-phase implementation.

<a id="exact-local-certificate"></a>

## 7. The exact four-bit local certificate

The only computer-assisted premise is inequality (2). Its exhaustive
enumeration, witness data and independent integer replays are in
[the certificate directory](../../scripts/certificates/choi_six_layer/).
Run the repository wrapper from its root:

```bash
python scripts/verify_choi_six_layer_certificate.py
```

No numerical optimization is needed to reproduce the certificate.

### 7.1. Exhausting local stabilizer bases

Write local output/input coordinates as $`y,i\in\mathbb F_2^4`$.
Every eight-qubit stabilizer basis has affine supports on the cosets of
some $`A\subset\mathbb F_2^8`$. Each coset contains $`|A|`$
basis rays with a common quadratic chirp up to binary linear signs.
This follows by using Z checks for the affine support and the remaining
translation checks for its linear phase ratios.

Pauli changes translate supports and alter chirps by linear signs.
A linear sign on A extends to a row sign times a column sign. Independent
fourth-root row phases absorb row chirps. Independent column signs also
preserve the target maximum: moving a sign matrix through each real
rotation uses

```math
R(\theta)\mathrm{diag}(a,b)
=\mathrm{diag}(a,b)R(ab\theta),\qquad a,b\in\{1,-1\},
```

and leaves an absorbable output sign. Angle negation preserves the grid.

Choose coordinates $`(u,v,w)`$ on A consisting of its pure-row,
pure-column and shared parts, with dimensions j,k,t. The row determines
$`(u,w)`$ and the column determines $`(v,w)`$. Removing row
fourth-root phases and arbitrary column signs reduces every chirp to

```math
i^{\lambda(v)}(-1)^{u^TMv},
```

where lambda is a binary linear form interpreted as a bit. To check this,
write the stabilizer chirp as an i-power of linear binary coordinates
times a quadratic sign. Pure-row terms are row phases; pure-column sign
terms are column signs. Terms involving w with only one of u or v belong
to the corresponding side. The remaining cross term is $`u^TMv`$.
Replacing the sum of column-bit i-exponents by its binary parity changes
only a column sign. All reduced chirps are consequently indexed by M
and lambda. Their Schmidt rank is

```math
h=2^{t+\mathrm{rank}(M)}.
```

There are $`2^t`$ orthogonal shared sectors, and in each the character
matrix has $`2^{\mathrm{rank}(M)}`$ distinct orthogonal rows.
The removed factors preserve this rank.

For each support coset c, let $`S_c`$ be the largest unnormalized
absolute sum of frame entries against its chirp. The sign gauges imply
$`p_j^*=S_c^2/(16|A|)`$ for the $`|A|`$ rays in that coset.
Thus inequality (2) follows from

**Inequality (3).**

```math
\sum_c\left(S_c-\frac{\sqrt{h|A|}}{64}\right)_+^2
\gt32.0003.
```

In fact the corresponding local sum exceeds
$`32.0003/16\gt2+10^{-5}`$.

### 7.2. Phase-independent integer lower scores

Enumerate all row-reduced echelon subspaces A. At a tree node the incoming
column token and one fresh token split under its rotation. For each coset,
the recursive certificate lower-bounds the maximum real contribution
after fourth-root row phases. Each row can be made nonnegative, and
disjoint child scores add. Its leaf score is one for an allowed
$`(y,i)\in c+A`$ and zero otherwise. At an internal node take the
largest of three feasible witnesses:

1. Set its rotation to identity or a signed switch and add the child
   scores, whose token sets and subtrees are disjoint.
2. Retain one row with a allowed entries among its incoming and later
   path tokens. At least $`\lceil a/2\rceil`$ lie in one real or
   imaginary quadrature. Path rotations can realize an arbitrary real
   unit row on these tokens, giving $`\sqrt{\lceil a/2\rceil}`$.
3. Retain the incoming column on b allowed rows. Subtree rotations
   distribute it uniformly there, giving $`\sqrt b`$.

Other columns do not lower the third witness: average their independent
column signs and use convexity of the maximum real part over the four row
phases. Additional rows contribute nonnegatively. Floor square roots in
units of $`1/100`$, so every stored score is a rigorous lower bound.

For $`\dim A\ge6`$, a signed permutation frame has sixteen
occupied entries. Row phases align each occupied entry in a chosen
coset. The sum of squared occupancy counts over cosets is at least
$`16^2/(256/|A|)=|A|\ge64`$. This gives an analytic high-dimension
case.

The subspace counts by dimension $`0,\ldots,8`$ are

```math
1,\ 255,\ 10795,\ 97155,\ 200787,\ 97155,\ 10795,\ 255,\ 1,
```

summing to 417,199 and agreeing with the binary Gaussian binomial
coefficients. Outside 29 exceptional supports the integer lower scores
give $`\sum_cS_c^2\ge45`$. The correction vector in (3) has
norm $`16\sqrt h/64\le1`$. Before finite-grid rounding this gives
$`(\sqrt{45}-1)^2\gt32`$ by the reverse triangle inequality.

### 7.3. Rational witnesses cover all exceptional chirps

The 29 supports give 1,112 reduced chirp types. For each type and coset,
the witness table supplies fifteen rational rotation pairs
$`(a,b)/1105`$ with $`a^2+b^2=1105^2`$. There are 14,848 such
type/coset records. For a chosen row, start with its coefficient on input
zero equal to one. At depth j multiply the existing coefficients by a
or b according to the next row bit, and append the fresh coefficient
$`-b\,1105^j`$ or $`a\,1105^j`$. The common final denominator
is $`1105^4`$.

Collecting the permitted chirped coefficients gives a Gaussian integer
$`z_y`$ at each row. The possible row phases yield points
$`i^jz_y`$ for $`j=0,1,2,3`$. Form the Minkowski sum of their
convex hulls over the sixteen rows. A maximum Euclidean norm occurs at
a vertex; every such vertex is attained by actual row-phase choices.
Integer cross products construct the hull, and squared integers give
its exact squared norm before division by $`1105^8`$.

The checker rounds the score down in units of $`10^{-4}`$ using
integer square roots and rounds the correction up at the same scale.
The minimum corrected squared sum is exactly bounded below by

```math
\frac{3515617905}{100000000}=35.15617905\gt32.
```

The replay verifies coverage, every Pythagorean pair, the reduced chirps,
Schmidt ranks, cosets and integer score bounds. Floating-point searches
only proposed the fixed rational witnesses; no floating-point claim is
used in their verification.

### 7.4. Passing to the fixed 1,024-angle grid

Rounding each rotation level changes its operator by at most the largest
angle error in that level. Four levels therefore cost at most
$`\rho=4\pi/1024`$ in operator norm. The same trace-norm estimate
used in Section 6.3 shows that an operator perturbation rho reduces the
square root of the sum in (3) by at most $`16\sqrt h\,\rho`$.

For ordinary supports the enumeration additionally records
$`h_*=2^{\min\{\mathrm{rank}(A_y),\mathrm{rank}(A_i)\}}`$, an
upper bound on the actual Schmidt rank. Including the analytic
high-dimension case, the uncorrected squared-score minima for
$`h_*=1,2,4,8,16`$ are bounded below by

```math
47.8096,\quad47.8096,\quad46.4648,\quad59.2324,\quad64.
```

The integer/rational replay verifies, for each corresponding v,

```math
\sqrt v-16\sqrt{h_*}\left(1/64+4\pi/1024\right)\gt\sqrt{32.0003}.
```

For exceptional witnesses, the already-corrected squared-score minima
at $`h=1,2,4`$ are respectively
$`40.78720258,35.15617905,39.30227262`$. Each rational unit complex
pair $`z=(a+ib)/1105`$ satisfies
$`1+\Re(z^{1024})\ge18/10000`$, checked by ten exact squarings.
If delta is its distance to the nearest grid angle, then

```math
0\le1024\delta\le\pi,\qquad
1+\cos(1024\delta)\le\tfrac12(\pi-1024\delta)^2.
```

Hence the four-level rounding cost improves to
$`\rho\le4(\pi-0.06)/1024`$. With $`\pi\lt355/113`$,
the replay verifies for each exceptional minimum v that

```math
\sqrt v-16\sqrt h\,\rho\gt\sqrt{32.0003}.
```

These are strict rationally certified comparisons after directed square-root
bounds. They prove (3), including the uniform margin needed for the
small-prefix-rank rejection. The analytic argument uses no claim that a
finite experiment alone proves an asymptotic theorem.

<a id="scope-and-next-gap"></a>

## 8. Scope, evidence and remaining operation

The complete proof consists of the analytic description and rejection
arguments in Sections 2-6 plus the finite exact certificate in Section 7.
The Choi states, stabilizer projections and probability measurements are
mathematical tests of a promised unitary; they are not resources available
to the compiler. Dirty inputs are arbitrary throughout, and the
unconstrained clean-one sector is retained explicitly through its factor
of two.

The exact certificate has two independently organized support enumerations
and an independent exceptional-case replay. These validate the named local
inequality. They do not certify every analytic lemma mechanically. The
probabilistic proof gives hard instances for sufficiently large n, without
an optimized explicit threshold or a compact deterministic list of them.

This result leaves all general upper constructions and selected Results
A-D unchanged. It supplies no sublogarithmic general compiler, no
diverging lower bound and no six-layer lower bound for the all-real
subfamily.

At six native layers, removing the two outer banks and converting the
adjacent probes leaves **two** central banks with their intervening
Clifford. Their Choi state can have correlations between the magic
coordinates. [R107](TWO_BANK_INTERSECTION.md#middle-bank-intersection) bounds the common axis span required in those two banks. Its [partition argument](TWO_BANK_RELATION_COMPONENTS.md#middle-bank-partition-bound) excludes independent small components, and its [transition argument](STABILIZER_TRANSITION_RECORDS.md#middle-stabilizer-extent) excludes small stabilizer extent. The subsequent [signed two-bank law](TWO_BANK_SIGNED_LAW.md#depth-floors)
bounds these endpoint laws and raises the worst-case complex floor to seven
layers and the real floor to six.
