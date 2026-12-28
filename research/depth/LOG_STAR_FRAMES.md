# Complete frames in exponential-in-log-star T-depth

[Guarded count](GUARDED_COUNT.md) · [Exact lookup](SHIFTED_KEY_ROUTING.md) ·
[Exact work return](EXACT_WORK_TRANSFER.md) ·
[Theorem 2](../../manuscript/PUBLICATION_SCOPE.md#theorem-2)

## Theorem

Let $`\log^*n`$ count binary logarithms to reach at most one. At every fixed integer
$`L\ge6`$, every
[prescribed real or phase-dressed complex magnitude Hopf frame](../../docs/HOPF_INTERFACE.md)
on $`n`$ qubits has a measurement-free Clifford+T approximation with **zero initialized
helpers** and simultaneous guarantees

```math
\begin{aligned}
 \|\widehat W-W\otimes I_b\|_{\mathrm{op}}&\lt 2^{-L},\\
 T, b&=O_L(2^{n/2}),\qquad G+T=O_L(2^n/n),\\
 D_T&=2^{O_L(1+\log^* n)}.
 \end{aligned}
```

Here $`b`$ counts borrowed qubits and $`G`$ elementary Cliffords. The approximation includes
literal phases, every logical column and every superposition with work and inaccessible
references. In particular it applies to the first column with approximate joint return
of borrowed work. The same additive depth order holds for approximate word lookup at
fixed tolerance, with the R91 counts and width. The bound grows more slowly than any
fixed iterated logarithm. Constant depth, the corresponding improved **exact** lookup
bound, and exact borrowed factorization at this depth remain open.

In the proof write $`d_*(n)=2^{C(1+\log^* n)}`$. The constant $`C`$ may increase when
absorbing finite factors. It is absolute for lookup and may depend on $`L`$ in the frame
application.

## 1. One list for every possible mask

A complete indicator on $`p`$ address bits XORs the unit vector indexed by the address
into an arbitrary bank of $`2^p`$ bits. We require full-space operator error at most
$`2^{-u}`$ for an integer $`u\ge1`$. At bounded $`p`$ or $`u\gt \log_2(p+2)`$ use the
[exact normalized indicator](SHIFTED_KEY_ROUTING.md#5-final-normalization). Otherwise
split into three balanced blocks. For a block of $`b`$ address bits put $`v=u+5`$. Thus
$`v=O(\log(b+2))`$ on this branch.

Use a private [guarded count](GUARDED_COUNT.md#guarded-count) for each row $`a`$, feeding
$`\mathbf1\oplus x\oplus a`$ by CNOT and X. Its all-ones bit is exactly
$`[x=a]\nu_b(M_a,Z_a)`$, with computational masks $`M_a`$ and spectator labels $`Z_a`$. Wrong
rows are silent even on failure. To condition a sign on stable bits, difference the
corresponding product sign on a private old target before and after the XOR, then undo
the XOR. There are at most two extra controls, so the cubic sign circuit of the guarded
count suffices. Only read-only controls are shared. All rows have private T targets.

Let $`w=w_b`$ be the [mask length including spectators](GUARDED_COUNT.md#count-resources).
Count computational masks separately for each fixed spectator tuple.
Set $`H=16+v+\lceil\log_2(w+1)\rceil`$. The count lemma gives $`\log(w+1)=O(k^{A_0})`$ and
failure $`\exp(-\Omega(k^{A_0+3}))`$ for $`k=\Theta(\log b)`$. The latter is below
$`2^{-31H}`$ above an absolute cutoff. Among $`D=2^{8H}`$ independent uniform computational shifts, a
fixed original assignment has at least $`B_*=2^{3H}`$ bad positions with probability at
most $`D^{B_*}2^{-31HB_*}`$. Multiplying by $`2^w`$ gives a bound below one since
$`w-23H2^{3H}\lt 0`$. A single list works across rows since success is
independent of the counted input. Fix such a list by finite enumeration. Repetitions are allowed. No physical state is sampled.

Put the output bank in its Hadamard basis. Shift every row's computational masks by the
same list entry indexed by an arbitrary borrowed label and undo the shift after each
pass. First analyze exact shifts. At fixed address, Fourier output character and
original mask labels, let $`f`$ be the character bit indexed by the matching row. Every
other row is exactly silent. Let $`P`$ project onto the bad positions of this row and $`Q`$
be its Walsh conjugate. The restricted Walsh matrix has fewer than $`B_*^2`$ entries of
modulus $`1/\sqrt D`$. Thus $`\mu=\|PQ\|\le B_*/\sqrt D=2^{-H}`$. Only the matching row
enters this bound.

<a id="four-pass"></a>

## 2. Four passes and their exact error

Define $`A=f(I-P)`$ and $`B=f(I-Q)`$. For a Pauli $`M`$ on one arbitrary borrowed qubit $`h`$,
write

```math
M^A=I_h\otimes(I-A)+M_h\otimes A .
```

The row signs, each controlled by its character bit and $`h`$, give controlled Z.
Conjugate by Hadamards on $`h`$ for X. Change the label and control bases once per
parallel pass. In chronological order apply

```math
\boxed{X^A,\quad Z^B,\quad (-X)^A,\quad (-Z)^B .}
```

Conjugate the third pass by $`Z_h`$ and the fourth by $`X_h`$. These are elementary
Cliffords with no additional work, predicate, or T layer. The minus signs are relative
to the disabled sector and are essential. If $`f=0`$ the ideal word is the identity. For
$`f=1`$ and orthogonal failures the action on any joint eigenvalues $`a,b`$ of $`A,B`$ is
$`(-1)^{ab+a+b}=-1`$.

To check noncommutation, put $`R=I_h\otimes(I-2A)`$, $`S=I_h\otimes(I-2B)`$, $`X_0=X^A`$,
$`Z_0=Z^B`$. For comparison a six-pass circuit performs the first two passes twice, then
the two standalone signs $`R,S`$. In matrix order the two operators are

```math
F_4=S Z_0 R X_0 Z_0 X_0,\qquad
 F_6=S R Z_0 X_0 Z_0 X_0.
```

Interchanging $`R`$ with $`Z_0`$ would generally be invalid. We evaluate the new word
directly.

### Principal planes

Assume $`f=1`$. Write $`\mu=\|PQ\|_{\mathrm{op}}`$. Then

```math
\boxed{\|F_4+I\|_{\mathrm{op}}=2\mu\sqrt{2-\mu^2}\le 2\sqrt 2\,\mu.}
```

To prove this, diagonalize $`PQP`$ on the range of $`P`$. For a unit eigenvector $`e`$ with
eigenvalue $`c^2`$ strictly between zero and one, set $`t=\sqrt{1-c^2}`$ and
$`e'=(Qe-c^2e)/(ct)`$. The projection identities show that $`e'`$ is a unit vector
orthogonal to the range of $`P`$ and that $`Qe'=ct e+t^2e'`$. Distinct orthonormal
eigenvectors give mutually orthogonal planes. The remaining part admits simultaneous
eigenvectors, including any excess kernels or ranges. On the plane and with $`h`$ first,

```math
P=\begin{pmatrix}1&0\\0&0\end{pmatrix},\quad
 Q=\begin{pmatrix}c^2&ct\\ct&t^2\end{pmatrix},
```

```math
 X_0=\begin{pmatrix}P&I-P\\I-P&P\end{pmatrix},\quad
 Z_0=\mathrm{diag}(I,2Q-I).
```

For $`G_i=(F_i+I)^\dagger(F_i+I)`$, multiplication gives

```math
G_4=4c^2
 \begin{pmatrix}
 1&ct&-t^2&0\\
 ct&2t^2&ct&0\\
 -t^2&ct&1&0\\
 0&0&0&0
 \end{pmatrix}.
```

Inside the matrix, the difference of coordinates one and three has eigenvalue $`1+t^2`$.
On their normalized sum and coordinate two the block is the outer product of
$`(c,\sqrt2\,t)`$ with itself. Thus the largest singular value of $`F_4+I`$ is
$`2c\sqrt{2-c^2}`$. A simultaneous eigenvector contributes error two if both failure
projections are one and zero otherwise. The formula follows by monotonicity in $`c`$ and
$`\|PQP\|=\mu^2`$.

For a direct comparison let $`x=c^2`$. On the same plane, expanding the other determinant
gives

```math
\det(yI-G_6)=g_x(y)^2,\qquad
 g_x(y)=y^2-x(24-36x+16x^2)y+64x^2(1-x)^2 .
```

At the largest eigenvalue of $`G_4`$ one finds

```math
g_x(4x(2-x))=64x^2(x-1)^3\lt 0\qquad(0\lt x\lt 1).
```

The larger root is strictly greater. Apply this on a plane attaining $`\mu`$ for strict
global improvement at $`0\lt \mu\lt 1`$. The errors agree at the endpoints. The
[exact polynomial check](../../scripts/certificates/indicator_transfer/verify_four_pass.py)
reduces both characteristic polynomials modulo $`t^2+c^2-1`$.

For a nonempty computational failure set of size below $`\sqrt D`$, every Walsh entry has
nonzero magnitude, so $`\mu\gt 0`$. In the intended large dimensions the common good subspace
is nonempty. The ideal four-pass word is $`-I`$ there and differs from $`-I`$ on some other
vector. At this fixed character it therefore depends on borrowed inputs. This disproves
a direct inference of exact return from the small error. It leaves open a different
construction or cancellations in a larger word.

<a id="word-lookup"></a>

## 3. Pay for the shifts and assemble a word

Take the maximum over the preserved address, character and original mask sectors. Undo
the output Hadamards. This unitary comparison includes arbitrary superpositions with
inaccessible references.

Use one shorter indicator on $`8H`$ bits at precision $`v+5`$. Apply the linear shift matrix to all rows' masks
from an arbitrary old bank, query into the bank, repeat the matrix and use the actual
inverse query. The old bank terms cancel in the ideal comparison. The copies cost
$`O(2^b w D)`$ CNOTs. All signs have private T targets and stable shared Clifford
controls. Replace the shorter operator on the entire bank before invoking the row-wise
direct sum.

Use the actual inverse of each implemented shift. Each of the four passes costs two
shifts, each shift two shorter indicator visits. By replacing the smaller operators in
full norm first, the raw error is at most

```math
2\sqrt2\,2^{-H}+16\,2^{-(v+5)}\lt 2^{-v}.
```

This estimate is uniform over the direct sum above, including arbitrary entangled input
and work. In
[shared-layer fusion, Section 9](POLYNOMIAL_OVERHEAD_INDICATOR_FUSION.md#shared-layer-indicator-fusion),
one bilinear sweep pair handles all parents. Conjugating a root X by the resulting
linear map flips the chosen leaf regardless of old bank values. Two leaf copies around
this flip, then its actual reverse, return all internal inputs in the ideal comparison.
Four traversals over three layers, with a raw call and inverse at each, cost
$`24\cdot2^{-v}\lt 2^{-u}`$ in error. The 24 raw operations in one three-block reduction
still use $`v=u+5`$ for requested precision $`u`$. The number of recursive indicator visits
drops from $`24\cdot24=576`$ to $`24\cdot16=384`$. To spend at most half the raw error on shorter visits, six passes
would use $`v+6`$ bits. Four need only $`v+5=u+10`$ bits.

For T-count, raw Clifford count and width the nonrecursive block costs
$`2^{b+O((\log b)^{A_0})}`$. Since $`8H=O((\log p)^{A_0})`$ and $`b\le p/3+1`$, a constant
number of those costs and recursive $`C2^{8H}`$ costs fit in $`C2^p`$ with the $`O(2^p)`$
fusion. Choose the cutoff first so the recursive coefficient after division by $`2^p`$ is
below $`1/2`$. Choose $`C`$ for the base and the remaining cost. The high-precision branch
uses the [exact normalized indicator](SHIFTED_KEY_ROUTING.md#5-final-normalization), with the same
absolute order of volume. In particular the count constants are independent of $`u`$.

Each reduction uses constantly many guarded counts in sequence, parallel
across rows. With the shifts and fusion included, indicator depth satisfies

```math
 D(p,u)\le C_0\left(d_*(p)+\max_{b} D(8H_b,u+10)\right).
```

Here $`H_b`$ is the list parameter of block $`b`$. Two reductions eventually bring $`p`$ to at most $`\log_2 p`$, and precision increases by
ten bits each time. In the high-precision fallback at local address $`p'`$ and precision
$`u'`$, one has $`p'\lt 2^{u'}`$, hence old depth
$`2^{O(\sqrt{\log\log(p'+4)})}\le2^{O(1+\sqrt{\log(u'+2)})}`$. As $`u'\le u+O(1+\log^*p)`$
the bound, including all recursive multipliers, is $`2^{O(1+\log^*p+\sqrt{\log_2(u+2)})}`$.
The
[word-query audit](APPROXIMATE_QUERY_FRAME_TRANSFER.md#2-from-six-readout-calls-to-one-complete-word-query)
places at most four completed indicator visits outside the batches. Use precision $`u+2`$
for each to obtain operator error at most $`2^{-u}`$ on an arbitrary output word. For $`a`$
address bits, $`q`$ output bits, $`F=2^a q`$ and extra dirty budget $`B\ge C_4(a+2)`$, the
[R91 allocation](PARALLEL_BILINEAR_WORD_QUERY.md#4-an-allocation-at-every-sufficient-dirty-width)
gives $`O(\sqrt F+F/B)`$ T gates, $`O(F)`$ Cliffords and depth

```math
O(F/B^2)+2^{O(1+\log^* a+\sqrt{\log_2(u+2)})}.
```

The empty address is a fixed Clifford word. The budget excludes live addresses, outputs
and other reserved registers. For $`a\le 2n+O_L(1)`$ and $`u=O_L(1+\log^* n)`$ the
additive depth is $`O_L(d_*(n))`$, including queries with very short addresses.

## 4. A single early stage

This application uses the early-stage factor of
[global stage](GLOBAL_BORROWED_PRECISION_STAGE.md), the packing audit of
[query transfer](QUERY_DEPTH_FRAME_TRANSFER.md), Section 2, and the control identity of
[joint-return theorem](../../docs/JOINT_RETURN_FRAMES.md). The one-clean early factor
suffices. Applying the helper-removal identity to each **early factor** saves the suffix
margin in each long table. Invoking a whole one-clean frame at every reduction would
give an unbounded number of square-root-cost calls.

Fix $`L\ge6`$, $`\delta=2^{-L}`$. Put $`J=4(1+\log^* n)`$ and $`l=L+\lceil\log_2(J+1)\rceil+12`$.
We use at most $`J`$ reductions and finish with a catalogue. The full initial sign
reduction can be done just once as in [R98, Section 3](QUERY_DEPTH_FRAME_TRANSFER.md),
rounding to a grid with no zero signs at total operator cost at most $`\delta/512`$ and
moving the two Boolean signs to the outside. This leaves positive magnitudes at every
node, including supplied continuations in initially singular subtrees. Each sign uses a
query and its adjoint with Z echoes. Use word precision $`2^{-(L+10)}`$ for those four
occurrences. All original logical columns are covered.

### Budget with one temporary zero

Suppose $`m'`$ levels are present with the earlier $`n'-m'`$ bits an unchanged prefix, on
$`n'=n-1`$ logical qubits. Put

```math
t'=\lceil\log_2(m'+2)\rceil,\qquad
 \chi=\lceil\log_2(l+2)\rceil+(t')^3,\qquad
 r=\lceil A\chi\rceil.
```

Use the stage only when $`l=O(t')`$ with an absolute implied constant, and $`r\lt m'/2`$. Its
ideal target is the prescribed first $`a=m'-r`$ layers, active only on the sector where
the trailing $`r`$ bits are all zero. Its external helper starts at zero. With the large
fixed absolute $`A`$ chosen below and an exclusive dirty pool $`\Theta(\sqrt N)`$, this
single stage obeys

```math
\begin{aligned}
 \text{initialized operator error}&\le 2^{-l},\\
 T &\le C_5\left(\sqrt N\,(m')^{-10}+2^{C_5\chi}\right),\\
 G &\le C_5\left(N\,(m')^{-10}+2^{C_5\chi}\right),\\
 D_T&\le O_L(d_*(n)).
 \end{aligned} \qquad\text{(7)}
```

Here $`N=2^n`$. The standalone exponent constant may be increased after choosing $`A`$. We
give the details needed for uniformity as $`l`$ varies.

Use the one-stage ledger (3)–(6) of
[R98](QUERY_DEPTH_FRAME_TRANSFER.md#2-audit-of-one-modified-early-stage) and the
fast-reference variant of the global stage, which allows arbitrary stage precision $`l`$.
In every long position use the same packed union of actual addresses and outputs as in
that audit. This gives a constant number of sequential complete word calls on tables of
row count times output length at most $`2^{n'-r+C_6\chi}`$, up to fixed polynomial factors
in $`m'+l+2`$. These bounds apply to metadata, selected fine rows, rank and residual
source queries and the augmented coarse-block readout, with prefix included as specified
there. The matching, rank, hash and source arithmetic uses no extra independent
arbitrary long input bank. At each short position the address bits are short tags,
metadata, source indices or routing parameters. The common union has size $`O(\chi)`$, by
the initialized allocation in the global stage's Section 4 and its Section 6 standalone
list. These tables may be packed into one word with separate outputs. A parity of
products with stable data can be implemented by a bilinear grid against that word before
and after the query, followed by its actual reverse. The short saved-suffix test reads
$`r`$ bits and the used-work test reads $`O(\chi)`$ bits. Neither is appended to a long
table. The paired layouts and selected packings use constantly many complete short
indicators as in [paired routing](PAIRED_PERMUTATION_ROUTING.md), with one common
selector for each joint site permutation and a separate auxiliary array. Their grid
operations have constant depth independent of the number of sites. Thus even when the
approximate selectors or bodies move their control bits, replacement of the entire calls
by their ideal full operators costs at most the sum of the individual tolerances. The
exact cancellation arguments are used after this comparison.

For the capped references use the following short preparation in the comparison of
[capped reference](FAST_CAPPED_GEOMETRIC_REFERENCE.md). Let $`R`$ be its power-of-two
truncated cap dimension.

For each cap, take $`R-1`$ additional zero bits from the active suffix and apply
Hadamards. XOR the position $`j`$ of the first 1, indexed from zero, or $`R-1`$ when absent,
to the zero low $`\log_2 R`$ bits of the geometric coin by a short table in the exact
comparison. Conditional on $`j`$, the earlier auxiliary bits are zero, the bit at $`j`$ is
one when present, and all later bits are plus. Apply H on every auxiliary bit indexed
$`i\gt j`$ and X when $`i=j`$, in separate batches. The predicates depend on the unchanged
index. In the H batch write $`H=R_y(\pi/4) Z R_y(-\pi/4)`$ with
$`R_y(\theta)=\exp(-i\theta Y/2)`$. A Clifford conjugate of T realizes the outer rotation
up to scalar, canceled by its inverse. Between them the signs $`(-1)^{[i\gt j]b_i}`$ use
read-only short tests with private targets. All auxiliary bits return to zero on this
column. The amplitudes left on the coin are $`2^{-(j+1)/2}`$ for $`j\lt R-1`$ and
$`2^{-(R-1)/2}`$ for $`j=R-1`$. $`R=1`$ needs no gates.

There are $`O((t')^2)`$ bins and each uses $`R_i-1=O(l+\log(t'+2))=O(t')`$ auxiliary zero
bits. The total is
$`O((t')^3)`$, so enlarge the fixed conditional suffix reservation accordingly. To see
that there are only constantly many approximate short calls here, concatenate the
first-one encodings into one word on all these auxiliary bits. The controlled-H batch
uses one joint sign on the index bits and the auxiliary bits (the parity of the selected
signs) between parallel conjugating Clifford+T words. The final X batch uses one word on
the indices. High coin bits are untouched. All these addresses have $`O(\chi)`$ bits. With
exact table replacements this word has precisely the desired capped column, so the same
full-space projector comparison in
[capped reference](FAST_CAPPED_GEOMETRIC_REFERENCE.md) applies, including occupied
inactive work. The ordinary precision sources and coefficient rotations still take
$`O(l)`$ depth at fixed polynomial local cost, without a sequence of approximate short
queries.

Keep **all** high coin bits and private auxiliaries in the augmented projector.
Otherwise the zero test accepts extra orthogonal directions. The
[full-space comparison](FAST_CAPPED_GEOMETRIC_REFERENCE.md#2-a-full-space-comparison-for-transported-zero-tests)
rotates the short positive column to the desired column at norm cost equal to their
vector discrepancy. It is valid for any completion. When $`R`$ is strictly smaller than
the original dimension, the squared discrepancy is $`(4-2\sqrt2)2^{-R}`$. Use the source's
cap cutoff and original mathematical weights, including those above the short support.

These substitutions use a bounded number $`K_0`$ of approximate complete calls including
all adjoints in a single stage. The bound is independent of $`m',n,l`$ because the
sequence of positions is fixed, short tables at a common position are concatenated, and
the global source and recovery grammar has constant repetitions. Take the precision
integer $`u=l+\lceil\log_2(4K_0)\rceil`$ per substituted call. By Section 3 every such
call has the required additive depth, and the total cost in error is at most $`2^{-l}/4`$.
The global stage with exact queries has error at most $`2^{-l}/16`$. This gives (7)'s
error with slack. The full-operator comparison allows arbitrary leakage, even within
paired layout wrappers. No exact address preservation of the physical approximants is
assumed.

For counts the absolute constants of Section 3 are important. With $`l=O(t')`$ the fixed
polynomial in $`m'+l+2`$ is bounded by $`C(m')^d`$ for a fixed $`d`$. Choose $`A`$ larger than
the long-address exponent $`C_6`$ by at least $`2d+80`$, increasing this fixed difference if
needed as in R98 equation (7). The factor $`2^{-(r-C_6\chi)/2}`$ absorbs the polynomial
and leaves a suppression factor at most $`(m')^{-10}`$. The larger $`r`$ appears in the separate saved-suffix
test only, with no feedback into $`C_6`$. Standalone volume, including short calls and the
new references, is $`2^{O(\chi)}`$ at fixed $`A`$. This proves the count inequalities in
(7). Since $`\chi=O_L((\log n)^3)`$, all local words and arrays fit at the same time as an
exclusive $`\Theta(\sqrt N)`$ pool for the largest query. The long-table width-depth term
is bounded, and all $`O(l)`$ terms are absorbed by $`d_*(n)`$.

## 5. Remove the helper locally

With $`m`$ logical levels still to do set

```math
c=\lceil\log_2(m+1)\rceil,\qquad m'=m-c-1,
```

and take $`r,a`$ from Section 4 for this $`m'`$. Apply a reduction only for $`m`$ above the
cutoff in Section 6. The final $`c+1`$ logical bits are a $`c`$-bit cycle register and a
temporary helper $`h`$. The $`r`$ bits immediately before them are the retained suffix of
Section 4. There are $`a`$ active layer bits between the original prefix and that suffix.

Use the affine cycle through zero of length $`M=2^c-1\ge m`$ and a fixed word outside it
as in [joint-return theorem](../../docs/JOINT_RETURN_FRAMES.md). It is the permutation
induced by multiplication by a primitive field element on $`c`$ bits, conjugated by a
translation moving the fixed point away from zero. On $`h=0`$ a paired Clifford shift and
two controlled swaps give the cycle and its inverse on a borrowed register. On $`h=1`$
their product is identity. Denote this operation by $`S`$. Its T count is $`O(c)`$ and its
T-depth is constant. Move the clock bits to the front of the ordered prefix by a
Clifford reordering. At each cycle position $`j`$, let $`V_j`$ be the first $`\min(j,a)`$
prescribed layers and $`R_j`$ be the square root of layer $`j`$ if $`1\le j\le a`$, identity
otherwise. At zero and at the fixed word both are identity. For $`V_j,R_j`$ all actions
are restricted to the $`r`$-bit all-zero suffix. These are exactly two early-stage targets
from Section 4 on $`n-1`$ bits with a prefix of length $`n-m+c`$ and $`m'`$ bits left. They
need no target-specific modification except assigning the corresponding upper angles,
setting unused angles zero or halving the angles of a single layer.

Let $`D`$ negate when $`h=0`$, the $`r`$ trailing auxiliary positions of this early stage are
zero, $`1\le j\le a`$ and the selected target data bit $`j`$ equals one. Compute a word of
$`a`$ one-hot-or-zero controls from the $`c+r+1`$ short bits. A binary inner product with
the active data, differenced before and after that returned shift, supplies the desired
sign with a call and its actual inverse. This is a short operation of cost $`2^{O(\chi)}`$
since $`c=O(t')`$. The ideal sign is identity on every inactive suffix.

In operator order use

```math
(V S V^\dagger S^\dagger)^\dagger R D R^\dagger D .
```

On the sector with $`h=0`$ and $`r`$ zeros, the cyclic predecessor at zero contributes
$`V_a^\dagger`$ before the outer inverse. At active $`j\gt 0`$ write $`G_j`$ for layer $`j`$. The first commutator gives
$`V_jV_{j-1}^\dagger=G_j`$. The second gives $`R_j^2=G_j`$ since the target
Z reverses its rotation. The outer inverse cancels them in this order. Other positions are identity. On a
nonzero $`r`$-suffix both $`V,R`$ and $`D`$ are identity in the ideal comparison. At $`h=1`$
both centers are identity. Consequently this implements exactly the first $`a`$ desired
layers on the logical sector with all $`r+c+1`$ trailing bits zero, with identity on the
other sectors. The clock and helper are original data and the construction handles all
their input values.

For the physical words first replace the four short calls for the two $`D`$ factors by
their ideal versions at cost at most $`4\cdot2^{-l}`$, using precision $`l`$ or better. Each
of the two one-clean stage words is then used only in a conjugation of an operation
supported on $`h=0`$. The elementary estimate from
[joint-return theorem](../../docs/JOINT_RETURN_FRAMES.md), Section 1, costs at most four
times its initialized error for that conjugation. Indeed the center minus identity is
$`J_0(S_0-I)J_0^\dagger`$ where $`J_0`$ inserts $`h=0`$. Replace the two isometries separately
with norm factor at most two each. This proves a full-space error bound $`12\cdot2^{-l}`$
per reduction and preserves (7) within fixed factors. The paired shift's extra borrowed
word must be reserved outside the stage circuits. All other borrowed work can be reused
at completed boundaries.

## 6. Total depth, counts and error

For sufficiently large absolute $`C_7`$, stop the reductions when

```math
m\le M_0=C_7 2^L(J+1).
```

Above this cutoff $`l=O(t')`$ with an absolute constant, $`m'\ge m/2`$ and $`r\lt m'/2`$. The
recurrence for the remaining height is $`m\gets r+c+1\le C_9(\log_2(m+2))^3`$. Increase
$`C_7`$ so that two successful reductions leave at most $`\log_2 m`$ levels for all $`m`$
where both are performed. Thus at most $`J`$ reductions occur. Their accumulated error is
at most $`12J2^{-l}\le12\delta/4096`$. Their T count is $`O_L(\sqrt N)`$ and Clifford count
$`O_L(N)`$, by (7), since $`J M_0^{-10}=O(1)`$ and $`J2^{O_L((\log n)^3)}=o(\sqrt N)`$. Their
total depth $`O_L(Jd_*(n))`$ fits $`O_L(d_*(n))`$ with an enlarged exponent constant.

Finish the remaining frame by the R90 whole catalogue in
[terminal catalogue](DIRTY_CATALOGUE_TERMINAL.md), Sections 2–8. Four commutator
factors, two selected swaps per factor, two translations per swap and two program visits
per translation give 32. Replace all these full-space calls before canceling the paired
permutations and taking the maximum error over program entries. The program has
$`q=O_L(2^{m_{\mathrm{end}}})`$ bits and its table size is $`2^{n-m_{\mathrm{end}}}q=O_L(N)`$. The
local word and translation depth is $`2^{O_L(m_{\mathrm{end}})}=O_L(d_*(n))`$ since
$`m_{\mathrm{end}}=O_L(1+\log^*n)`$. Its separate volume $`2^{2^{O_L(m_{\mathrm{end}})}}=o(\sqrt N)`$
at fixed $`L`$. Use the 32 completed program query occurrences at precision $`L+10`$,
including actual inverses. The terminal error is at most $`9\delta/256+32\delta/1024`$
including rounding, factor precision and query substitutions. For a bounded range of $`n`$
where the allocation estimates do not yet hold use the
[earlier fixed-precision theorem](../../docs/JOINT_RETURN_FRAMES.md) and enlarge the $`L`$-dependent
constant.

For a phase-dressed frame append the borrowed phase-gradient commutator of
[joint-return theorem](../../docs/JOINT_RETURN_FRAMES.md), Section 4, with $`q_L=L+8`$
bits, using word tolerance $`\delta/(512q_L)`$ per occurrence and synthesizing the whole
gradient up to scalar within $`\delta/256`$. This adds at most $`(2\pi+3)\delta/256`$ error,
canceling the common phase with its actual adjoint. The two gradient factors cost
$`2\delta/256`$ together and $`2q_L`$ word visits cost $`\delta/256`$. For this large-size
construction the total error divided by $`\delta`$ is bounded by

```math
\frac{1}{512}+\frac{4}{1024}+\frac{12}{4096}+
\frac{9}{256}+\frac{32}{1024}+\frac{2\pi+3}{256}\lt 0.11146.
```

Every replacement is uniform on borrowed inputs and their reference extensions.
[Exact Clifford resynthesis](CLIFFORD_COUNT_AT_SQUARE_ROOT_WIDTH.md#claim) of the final
word at width $`q=\Theta_L(\sqrt N)`$ gives
$`G=O((q^2+qT)/\log_2(q+2))=O_L(N/n)`$ without increasing T-depth.

The [finite checks](../../tests/test_guarded_count.py) exercise the nested guards and
the four-pass conversion. The
[local transfer checks](../../tests/test_exact_work_transfer.py) include occupied
suffixes and leakage. The cutoffs, preprocessing and asymptotic bounds follow from the
proof.
