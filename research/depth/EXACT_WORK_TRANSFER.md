# Fast complete frames with exact borrowed return

[Uniform exact-return theorem](../../docs/ZERO_CLEAN_FRAMES.md) ·
[Logical clock identity](../../docs/JOINT_RETURN_FRAMES.md#2-compiling-many-real-layers-at-once) ·
[Exact lookup](SHIFTED_KEY_ROUTING.md#5-final-normalization)

## Theorem

Fix an integer $`L\ge6`$. For $`n\ge1`$ logical qubits and budget
$`B\ge0`$ of arbitrary borrowed qubits, put $`\eta=2^{-L}`$, $`N=2^n`$,
$`w=\min\{n+B,\sqrt N\}`$ and
$`d(n)=2^{C\sqrt{\log_2\log_2(n+4)}}`$ for a sufficiently large
absolute $`C`$. Every [prescribed real frame](../../docs/HOPF_INTERFACE.md#4-complete-addressed-depth-operator)
$`W`$ has a measurement-free Clifford+T word with **zero initialized
helpers** satisfying simultaneously

```math
\begin{aligned}
\widehat W&=U\otimes I_b,\quad b\le B,\qquad
\|U-W\|_{\mathrm{op}}\lt\eta,\\
T&=O_L(N/w),\qquad G+T=O_L(N/\log_2(w+2)),\\
D_T&=O_L(N/w^2+d(n)).
\end{aligned}
```

Here $`T`$ includes inverse T, $`G`$ counts elementary Cliffords and
$`D_T`$ counts native T layers. The same guarantees hold for every
phase-dressed complex magnitude frame precisely in the range
$`n+\min(B,3)\ge L+2`$, by the construction below and the
[determinant obstruction](../../docs/ZERO_CLEAN_FRAMES.md#4-why-three-borrowed-wires-are-enough-for-the-phase).
The norm includes literal phase and every column. The equality holds
exactly on all inputs, including those entangled with a reference.

The improvement at fixed accuracy is the additive depth term.
The [precision-uniform construction](../../docs/ZERO_CLEAN_FRAMES.md#theorem)
retains its own depth and preprocessing guarantees. Here the classical
search need only terminate. An approximate joint return of the work
would be insufficient for the equality above.

## 1. A stronger one-flag interface

First assume $`n`$ sufficiently large at the fixed $`L`$ and
$`B\ge\sqrt N/n`$. Use $`b=\min\{B,\lceil\sqrt N\rceil\}`$.
For $`r=n-1`$ data qubits, a bit $`h`$ and external work $`E`$,
let $`J_h`$ insert zero at $`h`$. Given a real frame $`F`$ on the
$`r`$ data bits and $`\nu=2^{-l}=\eta/128`$, we construct a word $`A`$ with

```math
A=A_{\mathrm{data},h}\otimes I_E,\qquad
\|AJ_h-J_h(F\otimes I_E)\|\le\nu.
```

The first relation covers both initial values of $`h`$. The second
allows leakage on $`h`$. Section 4 makes this bit part of the logical
data. We reserve the name *external* for work on which we require an
exact tensor identity.

**Exact tables.** At every query use the [exact word construction](SHIFTED_KEY_ROUTING.md#5-final-normalization)
with the [width allocation](PARALLEL_BILINEAR_WORD_QUERY.md#4-an-allocation-at-every-sufficient-dirty-width).
For $`u`$ address bits, $`v`$ outputs, $`V=2^u v`$ and an exclusive pool
$`b_0\ge C_Q(u+2)`$ the cost is

```math
T=O(\sqrt V+V/b_0),\qquad D_T=O(d(u)+V/b_0^2).
```

The complete XOR has phase one and restores the address and pool.
Finish each call before another operation reuses these registers.
At a shared address concatenate outputs into one word as in the
[query transfer](QUERY_DEPTH_FRAME_TRANSFER.md#2-audit-of-one-modified-early-stage).
A constant table is Clifford.

**Scalar words.** Use the [companion rotation alphabet, §§11.1–2](https://github.com/GoGoKo699/Borrowed-Qubit-State-Preparation/blob/4c28a155471e461e75ba60279fbda2743103633a/paper/11-rotations.md).
For $`R_P(t)=e^{-itP}`$ supply argument $`2t`$ there. The inverse-closed
alphabet consists of $`R X R^\dagger X`$, its Hadamard conjugate and
their inverses, with $`R=THT`$. It is dense in $`\mathrm{SU}(2)`$ with
literal phase. For each letter replace both X gates by the exact
addressed flip $`X_f`$ for its predicate. A false predicate gives
identity on every target input. Four disjoint letter predicates cost
at most eight scalar XORs per position. A disabled row uses the empty
word. Thus each compiled table, including its synthesis error, acts
solely on the address and target.

Use these words for the attenuation bit and coefficient banks of the
[small-workspace source](SMALL_WORKSPACE_DESCENDANT_SOURCE.md#2-replace-calibration-by-a-borrowed-real-rotation).
At fixed $`l`$ the number of letters is bounded in terms of $`l`$ alone.
Include activity in the preserved label, and keep every index,
attenuation target and private source field in data. There is no
external precision register. With source tolerance $`\delta=\nu/1024`$,
take error at most $`\delta/64`$ per coefficient or calibration bank.
The five flagging words each contain three such banks. Together with
the expansion error $`\delta/2`$ this gives $`47\delta/64\lt\delta`$.

The [sign and Hadamard masks](COHERENT_DESCENDANT_LOADER.md#boolean-phases-and-variable-suffix-hadamards)
remain exact. For a sign, XOR into a borrowed bit, apply Z, undo the
XOR and repeat Z. For a Hadamard mask use the same sequence with a
word of borrowed controls and controlled Hadamards on distinct targets.
The controls have arbitrary offsets. They cancel because the target
gates are exact commuting involutions and the mask depends only on
preserved labels.

## 2. An early stage on every physical input

Use the [global stage](GLOBAL_BORROWED_PRECISION_STAGE.md#5-global-table-addresses-and-physical-scheduling)
with the following choices of precision and physical implementation.
At remaining height $`m`$ write the data as prefix $`P`$ of length
$`r-m`$, active block $`X`$ of length $`a=m-r_0`$ and trailing reserve
$`Z`$ of length $`r_0`$. Put

```math
t=\lceil\log_2(m+2)\rceil,\quad \chi=1+t^3,\quad
r_0=\lceil A_0\chi\rceil
```

for a sufficiently large constant $`A_0`$ depending on $`L`$. Stop if
$`r_0\ge m/2`$. Save the activity by XOR of $`[Z=0]`$ into $`h`$.
Write $`H`$ for the resulting bit. With initial $`h=0`$, exactly the
active sector provides zeros in $`Z`$. With initial $`h=1`$, **any
nonzero** $`Z`$ can occur at $`H=1`$. Exact external return must hold
even there.

**Direct rounding.** Take $`\tau=2(l+t)+16`$ and $`\Delta=2^{-\tau}`$.
For each prescribed split use [clipped probability rounding](INTERVAL_DILATION_DEPTH.md#2-finite-rounding-and-the-atom-embedding).
Sample the squared cosine within $`\Delta/4`$, round to a multiple
of $`\Delta`$ and clip to $`[\Delta,1-\Delta]`$. Choose each sign from
a sample accurate to $`\sqrt\Delta/8`$. The node error is below
$`2\sqrt\Delta`$ even for an uncertain sign. The maximum at each
level and the sum over levels cost at most $`2m\sqrt\Delta\le\nu/128`$.
Include dormant descendants. Use the rounded tuple throughout, with
its two [exact sign gauges](HOMOGENEOUS_MAGNITUDE_DEPTH.md#2-separate-signs-without-a-sign-oracle)
enabled by $`H`$.

Since $`\tau=O_L(t)`$, rebuild the [bin and compact-coin geometry](GLOBAL_BORROWED_PRECISION_STAGE.md#2-geometry-and-metadata-are-independent-of-final-precision)
at exponent $`\tau`$, including the padded exponents, alias assignments,
shears and matchings. This gives $`O_L(t^2)`$ bins, $`O_L(t)`$ free
donor sites in $`Z`$ and $`O_L(t^3)`$ total additional fields. The
positive rounded frame itself meets the tolerance. This removes the
sparse correction and its recovery circuit.

**Layout rule.** For each actual selector $`\sigma`$, exchange specified
ordered logical sites with initial segments of external banks. During
the body preserve $`\sigma`$. In that sector require an operator on
the live segments and other unparked logical sites tensored with
identity on parked old values, idle sites and the routing auxiliary.
Even a phase depending on a parked value would violate this rule.
Conjugation by the layout then acts on logical sites only. Taking the
direct sum over selectors gives the exact external factorization.
Use the [paired permutation](PAIRED_PERMUTATION_ROUTING.md#3-the-paired-word-and-complete-work-return)
and its actual inverse. Its auxiliary permutation cancels because that
array stays outside the body. Enumerate a direct permutation for every
selector, avoiding the [malformed interval issue](PAIRED_PERMUTATION_ROUTING.md#4-fair-baseline-and-applications).

Here is the full schedule, with all sites counted from zero inside an
array. At $`H=0`$ all increments vanish and the sources are disabled or
cancel against their actual inverses on arbitrary occupied inputs.

1. **Tagged source and endpoint.** Use logical tags, endpoint fields
   and source scratch in $`Z`$. Extract the last-one tag and erase the
   marker by two consecutive XORs, using the actual tag in the second.
   A root or invalid tag has zero marker. Run the tagged source and
   compute the coarse bin from the fine tag, including the root in the
   first bin. Apply the descendant inverse at the selected endpoint.
   Derive endpoint and donor geometry from the same actual bin. Disable
   the episode on invalid bins.
2. **Fine readout.** For a bin of height $`q_i`$ ending at $`d_i`$ set
   $`\alpha_i=d_i-q_i`$ and $`s_i=q_i\tau`$. Exchange the interval
   $`X[\alpha_i:d_i)`$ with the first $`q_i`$ leaf-bank sites. Exchange
   the first $`s_i`$ sites of $`X[d_i:a)`$ followed by the disjoint free
   reserve with the first $`s_i`$ coin-bank sites. This works for every
   content since $`a-d_i+m_{\mathrm{free}}\ge2(s_i+2q_i)`$.
   The rectangle source reads the preceding prefix and live leaf
   and targets the live coin. Membership reads the prefix and coin,
   and XORs the leaf. The [Hadamard and label sandwich](COIN_DILATION_DEPTH.md#4-paid-physical-embedding-and-actual-inverse)
   changes the fine tag using the selected coin. Its surrounding
   embedding and actual inverse ignore that tag. Undo the layout,
   reload descendants and uncompute the endpoint with the unchanged
   bin.
3. **Compact compression.** In the [global compressor](CAUSAL_COMPACT_COIN_DEPTH.md#4-one-global-compression-word-with-disjoint-query-banks)
   load all metadata into fixed logical fields. For each actual split
   $`k_i`$ clamp to $`[0,q_i]`$ in every layout and table. Exchange the
   first $`k_i`$ and remaining $`q_i-k_i`$ block sites with the live Low
   and High bank prefixes respectively. Use one layout on the joint
   metadata. XOR the local shears from selected High to Low, then
   erase High by XOR from the new Low tuple and metadata. Missing
   seeds give zero shear and unrecognized codes give zero erasure.
   Undo the layout before changing metadata.
4. **Rank and matching.** The [rank windows](CAUSAL_COMPACT_COIN_DEPTH.md#5-one-joint-source-on-metadata-selected-rank-windows)
   in the logical code $`Q`$ exclude all metadata. Make invalid windows
   empty. Calibration may read $`Q`$ as a physical address but ignores
   all selected rank bits. Use a separate logical index $`J`$ in the
   matching queries $`Q\to J`$, $`J\to Q`$, $`Q\to J`$, including $`P`$
   when needed. Missing rows have zero increments. An arbitrary
   uncleared $`J`$ remains in data.
5. **Coarse readout.** Apply the [capped reference inverses](FAST_CAPPED_GEOMETRIC_REFERENCE.md)
   on disjoint logical coins and private scratch, XOR the enabled
   coarse label into its old tag and apply the forward references.
   Test **every** coin bit and every private scratch bit in each
   augmented nonzero predicate. Retain the original mathematical
   weights and use the [coarse label convention](CAUSAL_COMPACT_COIN_DEPTH.md#7-whole-coarse-flags-reference-work-and-actual-inverses).
   Reverse the entire compact embedding. With the central XOR
   disabled the sandwich cancels on every input.

For ragged tables use [selected address packing](PAIRED_PERMUTATION_ROUTING.md#5-selected-address-packing-for-completed-xor-queries).
Exclude the entire possible output union from every address, ignore
all fillers, and zero the XOR increments on idle output slices.
Temporary motion of fillers cancels at unpacking. The saved activity
XOR is finally inverted on the *current* $`Z`$. All these operations
satisfy the external identity for either initial flag value.

## 3. Error on the initialized flag

For the active ideal input, the initial source produces the selected
root or marker column with its depth tag. Unloading the descendants
at $`d_i`$ gives the [local band](COIN_DILATION_DEPTH.md#3-exact-spectral-depth-from-the-last-nonzero-block)
of depth $`j`$ with old tag $`\alpha_i+j`$. After the rectangle
embedding and Hadamards, the last nonzero $`\tau`$-bit block is $`j`$,
with zero for the local root. XOR $`\alpha_i+j`$ to erase the tag.
Reloading the descendants restores the column. The compact embedding
then places that column in the corresponding coarse band so the
augmented coarse XOR erases the bin with phase one. On these ideal
images the choices in Section 2 reproduce the original embeddings.

For an initialized inclusion $`J`$, actual word $`U_0`$, ideal isometry
$`E_0`$ and ideal middle unitary $`M`$ with $`ME_0=E_0F_0`$, one has

```math
\|U_0^\dagger M U_0 J-JF_0\|
\le 2\|U_0J-E_0\|.
```

Indeed $`\|U_0^\dagger E_0-J\|=\|E_0-U_0J\|`$. This handles both
readouts without specifying an inverse outside an ideal image.
The endpoint inverse is likewise needed only on its descendant
image for the comparison. Use the actual adjoint on the physical
state throughout.

Take the [full-space reference comparisons](FAST_CAPPED_GEOMETRIC_REFERENCE.md#2-a-full-space-comparison-for-transported-zero-tests)
at errors $`\epsilon_i`$ with $`\sum_i\epsilon_i\le\nu/1024`$,
for example using equal shares rounded down to dyadic powers.
They cost at most $`2\sum_i\epsilon_i`$ through the sandwich.
Orthogonal preserved labels take a maximum. Initial, endpoint, fine
and compact source errors thus total at most
$`\delta+2\delta+2\delta+2\delta=7\delta`$. Including rounding, one
stage costs at most $`(8+7+2)\nu/1024\lt\nu/16`$.
Its ideal output restores $`Z`$ and the final XOR restores $`h`$.
On the original inactive sector the body cancels exactly. Earlier
leakage propagates by unitarity without resets.

Run at most two such stages, updating $`m`$ to $`r_0`$ each time.
The unprocessed height is $`O_L(1+(\log_2\log_2(r+4))^3)`$, including
any bounded-height early stop. Use the digit terminal of Section 5
at tolerance $`\nu`$, leaving $`h`$ idle. Its error is below $`\nu/32`$.
Adding these bounds on the ideal flag-zero inputs proves the
one-flag estimate. The external identity holds on the full space
by Section 2, independently of this estimate.

## 4. A clock entirely on logical wires

Use the [two-frame identity](../../docs/JOINT_RETURN_FRAMES.md#2-compiling-many-real-layers-at-once)
with a different shift. A compensating shift on external work
conditioned on $`h`$ need not cancel through flag leakage. Instead
implement the controlled cycle directly.

With $`m`$ levels left, let $`c=\lceil\log_2(m+1)\rceil`$ and
$`t=m-c-1`$. If $`t\le0`$ finish by Section 5. Otherwise the last
$`c+1`$ logical sites serve as clock and flag. On $`h=0`$ let $`S`$
advance a cycle of $`2^c-1\ge m`$ words starting at zero, fixing
the remaining word. Take identity on $`h=1`$.

Choose a primitive binary polynomial of degree $`c`$ by finite
search. Multiplication by its root in the polynomial basis is a
cyclic shift followed by adding the wrap bit into the nonconstant
tap positions. Conjugate by translation by a nonzero word to
place zero on the long cycle. The translations under control are
Clifford. The cyclic shift is two reversals, each a disjoint swap
bank. Under common control these cost constant T-depth by the
[seven-parity schedule](../../docs/JOINT_RETURN_FRAMES.md#2-compiling-many-real-layers-at-once).
Within a parity type the forms are independent or are repeated
copies of the control whose phases combine. A nonzero wrap mask
can be sent to one coordinate by a linear change of basis on its
targets, reducing the controlled additions to a single Toffoli.
Thus $`S`$ costs $`O(c)`$ T gates at constant native T-depth.

Let $`G_1,\ldots,G_t`$ be the next addressed layers in time order
after removing the final $`c+1`$ zero tests. Layer $`G_j`$ still
tests its $`t-j`$ remaining trailing data bits. Order the $`n-1`$
nonflag bits with clock first, then the $`n-m`$ prefix and the
$`t`$ active bits. Set the first $`c+n-m`$ levels of two real frames
to zero angles. At clock position $`j`$ prescribe

```math
\begin{aligned}
V_j&=G_{\min(j,t)}\cdots G_1,\qquad V_0=I,\\
R_j&=\begin{cases}G_j^{1/2}&1\le j\le t,\\
I&\text{otherwise}.\end{cases}
\end{aligned}
```

Halve the angles for the square root and use both identities at
the fixed word. Let $`D`$ be the exact sign on $`h=0`$, $`1\le j\le t`$
and target bit $`j`$ of the active block equal to one. Use the sign
echo of Section 1. In matrix order set

```math
C_0=VSV^\dagger S^\dagger,\qquad K_0=RDR^\dagger D .
```

At $`h=0`$ on the cycle, $`C_0`$ has block $`V_jV_{j-1}^\dagger`$ with
cyclic predecessor. Both products give $`G_j`$ on active positive
positions since target Z reverses the half rotation. At zero the
first gives $`V_t^\dagger`$ and the second identity. Elsewhere both
are identity, including at $`h=1`$. Hence $`C_0^\dagger K_0`$ acts
by $`V_t`$ exactly on the original all-zero suffix and by identity
on its complement. The layers need not commute.

For either $`M=S,D`$, use the [supported conjugation estimate](../../docs/JOINT_RETURN_FRAMES.md#1-using-an-uninitialized-bit).
Since $`M-I=J_h(M_0-I)J_h^\dagger`$, the actual conjugation obeys

```math
A M A^\dagger-I=(AJ_h)(M_0-I)(AJ_h)^\dagger .
```

Replacing its isometries in turn costs at most $`4\nu`$ as
$`\|M_0-I\|\le2`$. This full-space bound uses no accuracy assumption
on $`h=1`$. Each ingredient already factors on $`E`$. Apply the reduction
at most twice starting at $`m=n`$, updating $`m`$ to $`c+1`$. This
leaves $`O(\log_2\log_2(n+4))`$ levels and costs at most
$`16\nu=\eta/8`$ in error.

## 5. Terminal layers and leaf phases

**Real terminal.** On $`s`$ data bits use tolerance $`\rho=2^{-k}`$,
either $`(s,\rho)=(n,\eta)`$ or $`(r,\nu)`$. For a layer with $`j`$
trailing bits use $`k_j=k+j+10`$ digits of a turn. Round each angle
within one grid spacing. Use the [selected flip echo](../../docs/JOINT_RETURN_FRAMES.md#3-finishing-the-real-frame)
for each digit. XOR its prefix predicate into a borrowed bit, flip
the target if this bit is one and the suffix zero, then repeat both.
The exact net flip $`X_*`$ is independent of the borrowed bit.
The two address lengths are $`s-j-1`$ and $`j+1`$.

For digit angle $`\alpha`$ apply $`X_* U_0^\dagger X_* U_0`$ with
$`U_0`$ within $`\rho 2^{-j}/(1024 k_j)`$ of $`R_Y(\alpha/2)`$ up to
phase. The scalar cancels. The disabled row is identity. Use
[Solovay–Kitaev synthesis](https://arxiv.org/abs/quant-ph/0505030)
with the inverse-closed alphabet in Section 1, costing
$`\mathrm{poly}(k_j)`$ gates. The terminal error is at most

```math
\sum_{j\ge0}\frac{(2\pi+2)\rho 2^{-j}}{1024}
=\frac{(2\pi+2)\rho}{512}\lt\frac{\rho}{32}.
```

**Leaf phases.** For $`n\ge p=L+6`$ form one block of $`2^p`$ leaves
per preceding prefix. Sample real arguments within $`\eta/64`$
radians using dyadic turns. In each block subtract from one sample
an integral number of turns nearest the *sum* in turns. The target
sampled phases are unchanged. The adjusted block mean has magnitude
at most $`\pi/2^p`$ radians.

Let $`\mu_x`$ denote adjusted means in radians below prefixes within
the block. At each internal prefix use $`R_Z((\mu_{x1}-\mu_{x0})/2)`$.
Its two child phases are $`\mu_{xj}-\mu_x`$, so the contributions
telescope to the centered arguments. The $`p`$ scalar tables, including
the preceding prefix in each address, use tolerance $`\eta/(64p)`$
each. The omitted means cost their maximum even when they differ
between blocks. The diagonal error is at most $`(\pi+2)\eta/64\lt\eta/8`$.
Together with the real errors this gives the stated literal bound.

## 6. Simultaneous costs and finite cases

In the wide branch reserve an exclusive $`b_0=\Theta(b)`$ pool
per successive long query. All live arrays and routing auxiliaries
are separate. The [global address accounting](QUERY_DEPTH_FRAME_TRANSFER.md#2-audit-of-one-modified-early-stage)
applies with the following input unions.

- Initial and endpoint sources, signs, calibration and anchors use
  $`P`$, at most one data bank and $`O_L(\chi)`$ extra bits. The
  $`r_0`$-bit activity test is separate.
- Fine packing uses the maximum selected length, bounded locally
  by $`\alpha_i+q_i+s_i\le a+m_{\mathrm{free}}`$, plus short fields.
- Compact metadata use one logical bank. Each shear direction reads
  one external union of at most $`a`$ sites and writes the other.
  Rank and matching index tables read a single $`Q`$ of length
  $`a+O_L(\chi)`$. Matching shifts read $`P`$ and short fields.
  Augmented readout counts all coins and private scratch together
  in $`a+O_L(\chi)`$ bits.

Including output length, $`V\le2^{r-r_0+C_1\chi}`$ per long position.
Fix all overhead coefficients before choosing $`A_0`$ sufficiently
large to absorb the polynomial factors in $`m`$. There are $`O_L(1)`$
successive long positions per stage. Joint short layouts, masks and
packing use $`2^{O_L(\chi)}`$ volume and $`O_L(\log_2(\chi+2))`$
depth by the paired routing and short-table bounds. Capped references
run on disjoint sites at depth $`O_L(1+\log_2(t+2))`$. The local
volume and all polynomial minimum pool sizes fit in $`o(b)`$ since
$`b\ge\sqrt N/n`$. The two stages therefore cost together

```math
T=O_L(\sqrt N+N/b),\quad D_T=O_L(d(n)+N/b^2).
```

At either terminal, the T cost per layer is bounded up to constants by

```math
k_j\left(\sqrt{N/2^j}+2^{j/2}
+\frac{N/2^j+2^j}{b}+\mathrm{poly}(k_j)\right).
```

The width term in the depth bill uses $`b^2`$ in the denominator.
The decreasing series converge after factoring out $`\sqrt N`$ or
$`N`$. The increasing terms sum to $`N^{o(1)}`$ before division by the
width where applicable. The remaining polynomial in
$`\log_2\log_2(n+4)`$ multiplying additive lookup depth is absorbed
by increasing the absolute exponent constant in $`d(n)`$. The outer
sign and phase tables require $`O_L(1)`$ full-width calls. Thus the
same bounds hold for the whole word. With $`q=n+b=\Theta(w)`$,
[literal Clifford resynthesis](CLIFFORD_COUNT_AT_SQUARE_ROOT_WIDTH.md#claim)
gives $`G=O((q^2+qT)/\log_2(q+2))`$ without changing the operator,
width or increasing T-depth. This proves both count bounds.

For $`B\lt\sqrt N/n`$ and sufficiently large $`n`$ use the
[uniform exact-return theorem](../../docs/ZERO_CLEAN_FRAMES.md#theorem).
Its additive $`n(L+\log_2(n+2)+d(n))`$ term is absorbed by
$`N/(n+B)^2\ge n^2/4`$ eventually. The same theorem with determinant
correction covers every remaining feasible phase-dressed case.

For the bounded range of real dimensions use no auxiliary bit.
In a layer targeting site $`t`$ assign angle zero on disabled rows.
Expand its real angle function of the other bits in Walsh characters
with coefficients $`\alpha_S`$. The layer is the commuting product

```math
\prod_{S\subseteq[n]\setminus\{t\}}
\exp\!\left(-i\alpha_S Y_t\prod_{a\in S} Z_a\right).
```

Conjugate a single-qubit rotation by CNOTs from $`a\in S`$ into $`t`$
for each factor. Section 1 permits literal scalar error below
$`\eta/(2n2^{n-1})`$ per term, with the remaining slack for certified
input approximation. Compactness bounds the word lengths uniformly
over angles in these finitely many dimensions at fixed $`L`$.

The [count lower bounds](../../docs/ZERO_CLEAN_FRAMES.md#6-matching-lower-bounds-for-each-family)
carry over. Layer capacity $`D_T\ge T/(n+B)`$ matches the worst-case
depth when the width term dominates. Optimal depth at square-root
width remains open.
