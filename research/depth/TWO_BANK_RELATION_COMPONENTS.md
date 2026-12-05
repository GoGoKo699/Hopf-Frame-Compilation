# Relations between groups of middle-bank rotations

A six-layer circuit at the width of
[R106](CHOI_SIX_LAYER_LOWER_BOUND.md#six-layer-lower-bound) must distribute its two
central banks' affine relations across groups. The total number of relations can be
extensive even when every relation is confined to a pair of rotations. This page
counts the relations left after arbitrary groups have been allowed to solve their
internal constraints.

<a id="middle-bank-partition-bound"></a>

## The partition bound

Use the complete operator, one initialized qubit, error $`1/64`$ and random complex
four-level blocks of R106. Write $`N=2^n`$ and let the physical width satisfy
$`q\le K\sqrt N`$ for fixed $`K\gt0`$. Pad a shorter word with empty banks to obtain
six. For its two central banks, write $`U=D_2 C D_1`$ after absorbing the boundary
Cliffords. Their normalized Choi state is $`(D_2\otimes D_1^T)|C\rangle`$. On the
direction space of the affine computational support of the stabilizer state
$`|C\rangle`$, the active site of each T occurrence defines a binary linear form.
Denote the list of occurrences by E, and the rank of the forms with indices in A by
$`r(A)`$.

Choose **any partition** $`E=\bigsqcup_j E_j`$ into nonempty groups. Put

```math
s=\max_j r(E_j),\qquad d=\sum_j r(E_j)-r(E).
```

Use $`s=d=0`$ for the empty list. The integer d counts independent relations between
groups after all relations within each group are imposed. It is a rank difference
and requires no choice of relation basis. With singleton groups it equals the usual
intersection dimension of the two transported active-axis spans. Each bank's own
forms are independent because its Choi marginal is maximally mixed.

**Theorem.** For each fixed K there is a constant $`c_K\gt0`$ with the following
property. Except on a subset of R106 targets of probability $`\exp(-\Omega_K(N))`$,
for all sufficiently large n every successful six-layer decomposition and every
partition of its middle occurrences obey

```math
(s+1)^3 2^{4s}(n+1)^2(n+d+1)\ge c_K\sqrt N.
```

In particular, for bounded group rank and large n, every partition needs
$`d=\Omega_{K,s}(\sqrt N/(n+1)^2)`$. Partitioning into the connected components of
the binary matroid of the forms gives $`d=0`$, so some such component has rank at
least $`n/8-O_K(\log(n+2))`$. Indeed the assertion is immediate at $`s\ge n`$, and
at $`s\lt n`$ the polynomial prefactor for $`d=0`$ is at most $`(n+1)^6`$. Here the
components partition a list into maximal pieces connected by minimal linear
dependences. Their spans form a direct sum, since any dependence is a sum of minimal
dependences. The theorem applies to target-specific Clifford choices and arbitrary
gate counts at the given width. It gives a necessary condition at six layers.

## 1. Independent phase blocks before the cross-group checks

A stabilizer state is uniform on an affine computational support with a Clifford
chirp on that support. Choose binary linear coordinates on its direction space and
extend them to computational coordinates by an affine permutation. Its linear
fourth-root phases and quadratic signs are implementable by a diagonal Clifford in
these coordinates. These phases commute with the middle T phases, so they can be
moved into the final change of Clifford coordinates. The remaining phase on the
support is a product of eighth roots from the individual active forms. A translation
of the support flips signs of the affected T exponents and contributes a fixed
scalar. Only normalized Choi moments enter this calculation.

Choose a basis of the forms within each group. On independent copies of these local
coordinates let $`s_j=r(E_j)`$ and define the flat states

```math
|b_j\rangle=2^{-s_j/2}\sum_{x\in\mathbb F_2^{s_j}}
 \omega^{f_j(x)}|x\rangle,\qquad
f_j(x)=\sum_{i\in E_j}\epsilon_i l_i(x)\pmod 8,
\qquad \omega=e^{i\pi/4},\quad \epsilon_i\in\{1,-1\}.
```

The simultaneous local coordinates realized on the original support form a linear
subspace of codimension d in their direct sum. Choose origins as above, or use
signed checks for an affine translate. Its projector $`\Pi`$ imposes d independent Z
parities. All computational amplitudes of the product have the same modulus, so the
projection probability is exactly $`2^{-d}`$. An invertible linear coordinate change
identifies its supported coordinates with the $`r(E)`$ independent forms. Every
further direction of the original support is in a plus state and can be turned into
a zero by Hadamard. Thus the middle Choi state is Clifford-equivalent, up to a
global scalar, to

```math
2^{d/2}\Pi\bigotimes_j|b_j\rangle\otimes|0\cdots0\rangle.
```

The representation fits the same $`2q`$ Choi wires since $`\sum_j s_j\le |E|\le2q`$.
In local coordinates record each signed row in at most $`s+1`$ bits, together with
the group sizes and ranks. In occurrence order grouped by block this costs
$`O(q(s+1)+q\log(q+2))`$ bits. The physical permutation is absorbed in the Clifford
coordinate change. The moment description below counts all possible probes in the
resulting coordinates.

## 2. Counting Cliffords with significant overlap on a product of blocks

Remove each block's full signed Pauli stabilizer by a deterministic local Clifford
coordinate change. It factors the block into a state on at most s qubits with no
nonidentity Pauli stabilizer and zero spectators. Move these zeros to the common
spectator register. The remaining product is denoted by g on k qubits. Its factors
and their coordinates can be recovered from the recorded block data with
unrestricted classical calculation. The projector is conjugated by the same
coordinate change. Its checks can act on the newly exposed zeros.

For a Hermitian Pauli label v on a residual block let $`a(v)=\langle P_v\rangle`$.
Each such expectation is also a Pauli expectation of its original flat block. For
its X shift u, the phase difference is

```math
f_j(x+u)-f_j(x)=\mathrm{constant}-2\sum_{i:l_i(u)=1}\epsilon_i l_i(x)\pmod 8.
```

The corresponding Pauli expectation, up to a unit scalar, is the overlap of the
uniform plus state with itself after a diagonal Clifford. Each factor
$`i^{\pm l_i(x)}`$ in the derivative is a parity S gate, and the Pauli Z character
is Clifford as well. For two stabilizer states on $`s_j`$ qubits the squared overlap
is either zero or $`2^{-h}`$ for an integer $`0\le h\le s_j`$. Indeed, multiplying
their signed Pauli projector sums leaves just their common unsigned checks under the
trace. The sign character on that intersection either sums to zero or gives its full
size. Consequently every nonzero squared expectation is at least $`2^{-s}`$, and
after extracting the exact stabilizers every nonidentity label has squared
expectation at most $`1/2`$. The nonzero-expectation labels span the entire binary
Pauli space of each residual block. Indeed a Pauli orthogonal to their span under
the commutation pairing would commute with the density matrix in its Pauli
expansion. A pure state is an eigenstate of any such Pauli.

**Block counting lemma.** For $`t=1+\log_2(1/\eta)`$, $`0\lt\eta\le1`$, the
projective Cliffords F on the k residual qubits with
$`|\langle g|F|g\rangle|\ge\eta`$ have descriptions of length

```math
O\!\left((s+1)^3 2^{4s}(k+1)t\log(k+2)\right).
```

The implicit constant is absolute.

To prove this, use the Pauli law $`\pi(v)=2^{-k}\langle P_v\rangle^2`$. Its parity
bias at w is $`\langle P_w\rangle^2`$. The Hellinger affinity of the law and its
pushforward by F's symplectic matrix S is at least $`\eta^2`$. Both facts follow by
the two Pauli expansions in
[R106, Section 3](CHOI_SIX_LAYER_LOWER_BOUND.md#product-magic-count). For a label on
h occupied residual blocks its bias is at most $`\rho^h`$ with $`\rho=1/2`$ by
independence. On each residual block choose an ordered linear basis of
nonzero-expectation labels. Each basis label has bias at least $`\alpha=2^{-s}`$. A
sum of such labels on two different blocks has bias at least $`\alpha^2`$.

Consider any list of these single or paired labels that uses disjoint blocks across
its members. Under the original law its parities are independent with biases at
least $`\alpha^2`$. A Bernoulli bit of bias b has affinity with uniform equal to
$`(\sqrt{1+b}+\sqrt{1-b})/2\le\exp(-b^2/8)`$, as follows by squaring. Choose
$`T=\lceil 16(t+1)/\alpha^4\rceil`$ and put $`w=2T`$, so $`\rho^w=2^{-2T}`$. In the
inverse image of the list's span under S, vectors occupying at most w blocks span a
subspace of codimension less than T. Otherwise T of the inverse list elements are
independent modulo this subspace. Every nontrivial combination then has bias at most
$`2^{-2T}`$ under the original law. The T corresponding forward parities under the
pushforward have point probabilities at most twice uniform by Fourier inversion.
Their original law has affinity at most $`\exp(-T\alpha^4/8)`$ with uniform.
Affinity cannot decrease under marginalization, whereas the affinity of these two
marginal laws is at most $`\sqrt2\exp(-T\alpha^4/8)\lt\eta^2`$. This proves the
codimension bound. A basis of each inverse space now uses at most $`2k`$ labels with
at most w occupied blocks and at most T dense exceptions. List block positions and
their at most $`2s`$ label bits per position. One list costs
$`O((s+1)2^{4s}(k+1)t\log(k+2))`$ bits, since $`w,T=O(2^{4s}t)`$.

Here is a collection of such lists that determines S up to few choices, without
assuming the blocks are identical. Group the blocks by their residual qubit counts.
For each count and each local basis position, split its blocks into two halves of
the same size m, putting one leftover block aside when needed. Index the halves by
the same set of m positions. Record the inverse spaces of the two individual halves,
the graph pairing matching equal indices, and the graph pairing matching indices
after a cyclic shift. In a graph list each member is the sum of the two chosen local
labels. Each of these four lists has disjoint block supports. Record the inverse
lines for the leftover labels separately. The number of lists is $`O((s+1)^2)`$.

Two maps with the same records differ on the target by a map preserving all these
spaces. On a pair of halves it preserves the two coordinate spaces, so it acts by
two matrices. Preserving the equal-index graph makes these matrices equal.
Preserving the shifted graph makes this matrix commute with a cyclic permutation. It
is determined by the image of the first basis vector, giving at most $`2^m`$
choices. Each leftover line is fixed pointwise. Across local basis positions and
group sizes the coordinate spaces give a direct sum of the whole Pauli space, hence
the residual choice uses $`O(k)`$ bits. Add the $`2k`$ Pauli generator signs. This
proves the lemma, including empty and singleton groups.

## 3. Projected product and spectator checks

A six-layer circuit gives exactly the signed endpoint probes of
[R106, Section 5](CHOI_SIX_LAYER_LOWER_BOUND.md#endpoint-statistics), now evaluated
on the two-bank middle Choi state. Removing the outer banks and conjugating the
endpoint Paulis through their neighboring banks give an exact Clifford
representation $`y\mapsto G_y`$ with involutory symplectic maps $`T_y=I+A_y`$,
linear in y after subtracting the identity. These properties survive the fixed
middle-state Clifford changes. Take $`\ell=n+4`$, $`\eta=2^{-2\ell}`$ and select a
basis for the span H of indices with moment magnitude at least eta from those
indices themselves. There are at most ell selected generators.

Write $`|v\rangle=|g\rangle|0^u\rangle`$ for the unprojected product. For a selected
F the expansion of both copies of the d-check projector in
$`2^d\langle v|\Pi F\Pi|v\rangle`$ yields two check Paulis P and Q such that

```math
|\langle v|P F Q|v\rangle|\ge\eta 2^{-d}.
```

The symplectic map is unchanged by these Paulis. Let $`S_{\rm all}`$ be the zero
spectators' Z span before projection. For a generator with this ordinary product
overlap, its individual spectator defect, the codimension of
$`S_{\rm all}\cap T_F^{-1}S_{\rm all}`$ in $`S_{\rm all}`$, is $`O((s+1)t')`$ where
$`t'=1+d+\log_2(1/\eta)`$. In detail, testing the pulled-back spectator checks gives
probability at most $`2^{-r}`$ times the average modulus of the Pauli expectations
for a subgroup of b independent residual active labels. Here r counts independent
spectator X syndromes and the defect is $`r+b`$, by taking the zero-syndrome
subgroup and quotienting out its pure spectator Z elements. Choose b binary
coordinate pivots in its active labels and keep one from each occupied block, at
least $`b/(2s)`$ when $`s\ge1`$. These are independent fair bits for a uniform
subgroup element. A one in any such bit costs a factor at most $`1/\sqrt2`$ in its
Pauli expectation modulus. Thus the test probability is at most

```math
2^{-r}\left(\frac{1+1/\sqrt2}{2}\right)^{b/(2s)}.
```

Its lower bound $`(\eta 2^{-d})^2`$ proves the stated defect estimate. If there are
no active residual blocks, $`b=0`$ and the first factor suffices.

For exact signed reconstruction we must retain only spectator checks that still
stabilize the **projected** state. Put
$`S_0=S_{\rm all}\cap\mathrm{span}(\Pi\text{ checks})^\perp`$. Its codimension in
$`S_{\rm all}`$ is at most d, and its positive Z checks commute with the projector.
For each selected generator, imposing $`T_F z\in S_0`$ on $`z\in S_0`$ costs at most
the individual defect plus d dimensions. Intersect these conditions for all selected
F, calling the resulting subspace $`S'`$. Linearity of $`A_y`$ imposes the same
conditions for the whole H. The group law then makes $`S'`$ invariant under H. A
selected generator must preserve its positive signs on this common subspace because
its overlap on the projected state is nonzero. A spectator CNOT change takes $`S'`$
to trailing Z coordinates. All projector checks commute with them, and their
trailing Z factors act as identity when these spectator zeros are deleted. The
unchanged unprojected product and the surviving signed projector, now recorded using
$`O((k+p+1)d)`$ bits, still give the normalized projected state. Here the remaining
spectator count satisfies

```math
p\le\min\{2q-k,\ d+O(\ell((s+1)t'+d))\}.
```

All selected generators induce exact signed Cliffords on the common remaining wires,
as in [R106, Section 4](CHOI_SIX_LAYER_LOWER_BOUND.md#spectator-removal). In
particular their scalar phases are retained.

Apply the two-projector expansion once more on the reduced space to each selected F.
The Pauli-dressed Clifford has the same symplectic map and ordinary overlap at least
$`\eta2^{-d}`$ on $`|g\rangle|0^p\rangle`$. Its zero-spectator Kraus block is a
scaled active Clifford times a stabilizer projector of codimension at most p.
Expanding that projector produces an active Clifford with product overlap at least
$`\eta2^{-d}`$. The active-to-active tableau block differs from its symplectic
matrix by rank at most $`2p`$ by the Kraus intertwining argument of
[R106, Section 4.2](CHOI_SIX_LAYER_LOWER_BOUND.md#spectator-removal). The block
counting lemma, a rank factorization and the remaining spectator rows and columns
therefore encode the original selected generator in

```math
O\!\left((s+1)^3 2^{4s}(k+1)t'\log(k+2)+(k+p+1)(p+1)\right)
```

bits, including its own signs and scalar. This uses each generator's tableau
independently.

## 4. Uniform count and rejection

Multiply the last bound by ell and add the local block description, projector data,
basis indices, dimensions and $`O(\ell^2)`$ oriented logical basis bits. Since
$`k+p\le2q`$, the spectator contribution is at most $`O(q\ell(p+1))`$ before using
the second bound on p. Thus the total record is bounded by

```math
O_K\!\left((s+1)^3 2^{4s}\sqrt N (n+1)^2(n+d+1)\right).
```

Encoding integers up to $`2q`$ for all widths and the possible cap parameters costs
$`O_K(n+1)`$ further bits. The global Clifford encoding, group memberships in
physical coordinates and the target's circuit are not needed to evaluate the
moments. The decoder knows the reduced projected state, its signed generator
tableaus and the selected index basis. It computes exact signed moments on H by
multiplying the generators and uses zero elsewhere. Walsh inversion and selection of
one genuine probability law per occupied record give a probability net of total
variation radius at most $`2^{\ell/2}\eta=o(1)`$.

The
[R106 random-block rejection](CHOI_SIX_LAYER_LOWER_BOUND.md#random-block-rejection)
applies to each fixed oriented logical basis and each such law, with the clean-one
branch's factor of two included. Its success probability is at most $`\exp(-cN)`$
for an absolute $`c\gt0`$. All the records violating the theorem with sufficiently
small $`c_K`$ have lengths below $`cN/(2\log 2)`$ bits and hence their union still
has exponentially small probability. The union includes all parameter-specific
middle choices and all partitions admitting such a short record. This proves the
bound for all sufficiently large n.

## Example of extensive intersection

Use q divisible by four and divide the wires into groups of four. In each group let
the intervening Clifford implement the invertible binary matrix
$`I+\mathbf1\mathbf1^T`$ on computational strings. It squares to the identity
because the group size is even. Use a T gate on every wire of both banks. On the
Choi support the local forms are the four $`x_i`$ and the four $`x_i+b`$, where b is
their binary sum. The latter have weight three, so no axis of the second bank
duplicates one from the first. The two spans coincide and the total middle
intersection has dimension q, its largest possible value. Grouping the eight
occurrences of each four-wire group gives $`s=4`$ and $`d=0`$. Such middle banks
cannot serve typical R106 targets at the admitted width.

<a id="quadratic-symmetry-count"></a>

## A connected block with quadratically many bits of Clifford symmetry

Use a single group of q wires with $`q\ge4`$ divisible by four. Let
$`u=\mathbf1`$, $`B=I+uu^T`$, $`C_B|x\rangle=|Bx\rangle`$ and
$`D=T^{\otimes q}`$. For the middle unitary $`D^\dagger C_B D`$, removing
the computational Choi encoding by a Clifford leaves q zero spectators
and the flat q-qubit state

```math
|v_q\rangle=2^{-q/2}\sum_x\omega^{f(x)}|x\rangle,
\qquad f(x)=|x|-|Bx|=
\begin{cases}0,&|x|\text{ even},\\2|x|-q,&|x|\text{ odd}.\end{cases}
```

The two parity branches give orthogonal stabilizer kets. The occurrence
matroid has a connected component of rank q, as shown in the
[stabilizer transition proof](STABILIZER_TRANSITION_RECORDS.md#connected-central-example).
The same state has a quadratic logarithm of exact Clifford symmetries
after all its Pauli stabilizers have been removed.

First determine those stabilizers. A label $`X^aZ^v`$ can stabilize the
state up to a sign or Pauli phase only if

```math
f(x+a)-f(x)=4(v\cdot x)+c\pmod 8
```

for a fixed c. If a is odd, restrict to even x, subtract the value at
zero and divide by four modulo two. The left side becomes
$`|x|/2-x\cdot a`$ modulo two, whereas the right side is linear in x.
The polarization of the first term on the even subspace is the dot
product. It is nonzero, for instance on $`e_1+e_2`$ and $`e_2+e_3`$.
This rules out odd a. For even a the even branch first gives $`c=0`$
and $`v\in\mathrm{span}\{u\}`$. On odd x the derivative is
$`2|a|-4(x\cdot a)`$ modulo eight, which must be constant there. Hence
$`a\in\mathrm{span}\{u\}`$ as well. For $`a=0`$ one must have $`v=0`$.
For $`a=u`$ the odd derivative is four because q is divisible by four.
The sole nonidentity signed stabilizer is therefore $`+X^uZ^u`$. This
Pauli is Hermitian and has eigenvalue plus one on $`|v_q\rangle`$.
Mapping it to a single spectator Z leaves a stabilizer-free state on
$`q-1`$ qubits.

Set $`r=q/4`$ and take the columns of the binary matrix P to be
the indicator vectors of r disjoint groups of four wires. Thus P has
full column rank, $`P^TP=0`$, and every word in its image has weight
divisible by four. For every alternating binary $`r\times r`$ matrix A
(symmetric with zero diagonal), define

```math
M_A=I+PAP^T,\qquad U_A|x\rangle=|M_Ax\rangle.
```

The matrices form an abelian group with $`M_AM_{A'}=M_{A+A'}`$ and
$`M_A^2=I`$. For $`z=M_Ax-x`$, the weight of z is divisible by four,
and $`x\cdot z=(P^Tx)^TA(P^Tx)=0`$ over the binary field. The weight
identity for $`x+z`$ gives $`|M_Ax|\equiv|x|\pmod 4`$. Each
computational permutation $`U_A`$ is a Clifford with literal entries
zero or one. It fixes $`|v_q\rangle`$ with scalar exactly one. Its
symplectic map is block diagonal with the same $`M_A`$ on X and Z
coordinates, since $`M_A^{-T}=M_A`$. The differences from the identity
are linear in A and multiply to zero in every pair.

The restrictions of these Cliffords to the positive $`X^uZ^u`$ code
remain distinct even modulo scalar. Indeed, equality of two projective
restrictions would make $`U_{A+A'}`$ a scalar on that code. For each x
the code contains a vector supported on $`\{x,x+u\}`$, obtained by
projecting $`|x\rangle`$ onto it. A scalar restriction must preserve
every such pair. It therefore forces
$`\mathrm{im}(P(A+A')P^T)\subseteq\mathrm{span}\{u\}`$. Its rank is
$`\mathrm{rank}(A+A')`$ because P is injective and its transpose is
surjective. A nonzero alternating matrix has rank at least two, as its
two-by-two principal submatrix at any nonzero off-diagonal entry is
invertible. Thus $`A=A'`$. Even the residual symplectic maps are distinct.
On the full label space the difference from identity has rank
$`2\,\mathrm{rank}(A+A')`$. Trivial action on the logical quotient
$`S^\perp/S`$ for the one-dimensional check span S would make that
rank at most two, since $`S^\perp`$ has codimension one and maps into
S under the difference. The code restriction therefore yields at least

```math
2^{r(r-1)/2}
```

distinct projective Clifford symmetries on the $`q-1`$ residual qubits.
Their logarithm grows quadratically along widths divisible by four.

Consequently an arbitrary two-bank residual state does not obey the
product counting lemma of R106 for **individual** large-overlap
Cliffords. This example counts distinct symmetries, all with the same
expectation one. It neither identifies all these symmetries as
physical endpoint probes nor gives distinct measurement laws. Its
parity-branch decomposition permits a short record of the laws by
[stabilizer transitions](STABILIZER_TRANSITION_RECORDS.md#stabilizer-pair).
