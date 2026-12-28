# Exact guarded counting on borrowed qubits

[Relative clock readout](RELATIVE_CLOCK_EXTRACTION.md) ·
[Tree alignment](SIGNED_CLOCK_ALIGNMENT.md#2-align-the-powers-using-one-tree)
· [Approximate lookup and frames](LOG_STAR_FRAMES.md) ·
[Finite checks](../../tests/test_guarded_count.py)

<a id="guarded-count"></a>

**Guarded count lemma.** A measurement-free native Clifford+T circuit with
no initialized helpers adds a binary Hamming weight, an all-ones test and a
success bit to arbitrary targets. On a failing mask sector all three
additions vanish. The success bit depends only on the borrowed mask labels.
The mask labels act as coherent controls. Their superposition can become
entangled with the answer. On each sector the circuit restores all work
with literal phase one. This specifies the unitary on the full space.

For $`t\ge1`$ input bits let $`k_t=\lceil\log_2((t+1)^2+1)\rceil`$. There
is an absolute $`A_0\ge2`$ such that the internal T-depth, volume and
failure fraction obey

```math
 \begin{aligned}
 D(t)&=2^{O(1+\log^* t)},\\
 \log_2(1+V_t)&=O(k_t^{A_0}),\\
 \Pr_M[\nu_t(M,Z)=0]&\le \exp(-\Omega(k_t^{A_0+3}))
 \quad\text{for every fixed }Z .
 \end{aligned}
```

Here $`V_t`$ bounds each of T count, elementary Clifford count, and width.
The iterated logarithm counts binary logarithms down to at most one. Count
uniform assignments of computational mask bits $`M`$ separately for each
tuple of spectator labels $`Z`$. A returned XOR supplying the input incurs
only [constantly many visits](#outside-visits). It is a Clifford operation
on ordinary address bits. Section 1 specifies the more general interface
needed for induction.

Each vertex of a binary tree can read a relative clock and perform short
arithmetic on a known successful sector. A failed child contributes a
penalty at its nearest live parent. This sends the answer outside the range
of a valid count. A second count detects any unsuccessful entry in the bank
that reads out this result. The second count can itself be imperfect
because its positive answer is required only on an all-zero input. These
two operations give a count that is exact when available and otherwise a
silent XOR. The availability never depends on the counted input.

For equality testing, apply the all-ones test to the complemented
difference of the address and a fixed row. Every incorrect row is silent on
every mask. The [lookup construction](LOG_STAR_FRAMES.md) uses this fact to
obtain a full operator-norm bound. The counting fraction alone gives no
such bound.

## 1. The exact internal task

For each $`t`$ construct a circuit $`S_t`$ with an arbitrary mask register
$`M_t`$ and arbitrary private scratch. Its external input is a returned XOR
$`E`$ adding a vector $`x`$ of $`t`$ bits into an arbitrary target. The
following oracle convention will be used.

- One may call $`E`$ or its actual inverse on the reserved target. Other
  arbitrary targets can be exchanged with it by swaps. The input may depend
  on unchanged external data in any fixed orthogonal decomposition, and on
  the labels of the mask registers. On each such sector the call returns
  all data, all masks, and all other registers exactly, and adds $`x`$ by
  XOR. The circuit may be used with ordinary public $`x`$ by CNOTs or with
  constants by X gates. A caller must implement the specified shift and
  supply any additional private space. No oracle is left unpaid at the end.
- At every boundary where $`S_t`$ requests $`E`$ or its inverse, the word
  so far preserves each label sector of the **entire** mask $`M_t`$. In
  particular $`E`$ may internally use those very masks, provided its
  completed action is the specified shift controlled by them. All other
  scratch of a suspended operation is excluded from $`E`$.

The exact action of $`S_t`$ on arbitrary output targets is an XOR by

```math
 (\nu_t,\ \nu_t[|x|=t],\ \nu_t\,\mathrm{bin}(|x|)),\qquad\text{(1)}
```

with $`|x|`$ the integer Hamming weight, $`\mathrm{bin}`$ its
$`\lceil\log_2(t+1)\rceil`$-bit encoding and a success bit $`\nu_t`$ that
is a function of $`M_t`$ alone. Throughout, failure is a sector condition
on an arbitrary quantum register. A probability refers only to uniform
counting of masks, for eventual use in selecting a finite list of classical
shifts. The circuit is never promised a random state.

Split the mask register into computational bits $`M`$ and separate
spectators $`Z`$ in specified orthonormal bases. The spectator bases are
products of the ordinary and signed clock eigenbases of Section 3, used
only for analysis. Preserving a success subspace alone at a request would
be insufficient. The external XOR may distinguish two labels in that same
subspace. A completed $`S_t`$ is still a returned XOR (1), with
$`\nu_t(M,Z)`$ independent of its input $`x`$. Each computational mask
sector **and** each spectator-label sector is preserved at every external
input-call boundary. Only the computational masks are ever shifted in the
final approximation. In the induction require the success estimate
uniformly for every fixed tuple $`Z`$, counting uniformly only over $`M`$.

At bounded $`t`$ implement each of the required Boolean outputs by its
finite multilinear polynomial in the coordinates of $`x`$. A product of two
returned shifts into arbitrary registers is realized by the mixed
difference described below, so the finite base needs no masks and has
success identically one. For large $`t`$, the construction uses two
provisional words at arities $`h=t`$ and $`h=Q_t`$. Define

```math
 k_h=\lceil\log_2((h+1)^2+1)\rceil,\qquad Q_h=2^{k_h},\qquad r_h=\lceil k_h^D\rceil .\qquad\text{(2)}
```

The exponent $`D`$ is an absolute constant fixed in Section 5. Each
provisional word uses the previously proved full $`S_{r_h}`$ construction.
Both $`r_t`$ and $`r_{Q_t}`$ are strictly smaller than $`t`$ above a
constant threshold since $`Q_t=O(t^2)`$. All smaller exceptions use the
finite base. The induction will give $`\Pr[\nu_t=0]\le t^{-2}`$ for each
fixed tuple of spectators and a stronger quantitative bound in Section 5.

Here is the allocation at one non-base level. Each provisional word has its
own ordinary counter, tree of signed clocks, slot keys and lower calls. The
second word tests the first word's bank in Section 4.5.

| Registers of the two provisional words | Role at every outside request |
| --- | --- |
| Raw keys for every slot, all lower computational masks | Fixed computational labels |
| All lower spectator clocks | Fixed eigenlabels |
| Ordinary counter and signed root of the second word | Two additional spectators, idle during requests |
| Main counter and signed root, other local clocks, payloads and arithmetic scratch | Private work excluded from the input provider |

An observer for an $`S_t`$ already in use consists of a fresh copy of its
word with the **same masks**, fresh disjoint scratch and zero input
displacement, implemented by identity on an arbitrary target. It yields
$`\nu_t`$ by copying the first answer bit to an arbitrary destination both
before and after a call, then running the actual inverse. The copies cancel
the unknown old bit. Many observers can run in parallel on disjoint mask
sets. Such an observer may be used while the original $`S_t`$ is paused at
an external call. Its mask state is then exactly the original mask control
on each sector by the second convention. The observer is an ordinary
circuit with a hardwired input. It does not make any call to the suspended
circuit. This convention covers the spectator clocks in their specified
eigenbases. No preparation, copying of an unknown state or measurement is
required.

### Two useful XOR identities

If $`E`$ adds a vector to an arbitrary old target, XOR a linear function of
the target into another word before and after $`E`$, then undo $`E`$. This
adds the same function of the displacement, even when the old target is
unknown. This rule also allows arbitrary duplication of the queried bits.
If $`U,V`$ give two shifts on separate arbitrary words $`Y_0,Y_1`$, let
$`C`$ add a bilinear form of these words to a destination. In chronological
order use

```math
 C, U, C, V, C, U^\dagger, C, V^\dagger .
```

This adds the bilinear form of the displacements and restores both words.
Sums of many such forms and many outputs can share the same shifts. Apply
Hadamards to each distinct destination around a simultaneous batch of cubic
signs. For each cubic $`abc`$ use a private dirty bit $`d`$ and the integer
identity

```math
 \sum_{s\in\{0,1\}^3}(-1)^{|s|}\bigl(d\oplus s_1a\oplus s_2b\oplus s_3c\bigr)
 \equiv 4abc\pmod8 .
```

Each of the eight terms is a CNOT shear onto $`d`$, a T or its inverse, and
the inverse shear. The eight bands can be aligned with private targets for
every monomial, leaving shared bits as Clifford controls only. Higher
bounded-degree products use a fixed number of mixed differences. The cubic
sum vanishes if any of $`a,b,c`$ is zero. Otherwise it is $`4`$ or $`-4`$,
independent of the old bit modulo eight. For a sign, apply Z before and
after the returned XOR of its bit, then undo the XOR. All identities allow
arbitrary initial states and reference extensions.

## 2. Classical computations between returned shifts

In either provisional word abbreviate $`k=k_h`$, $`Q=Q_h`$, $`r=r_h`$. In
Sections 2–4.3 write $`t`$ for the local number of vertices $`h`$. Use the
already constructed $`S_r`$. Its gates require no initialized wires. Every
temporary zero in Section 3 will be supplied on a selected key sector in
Section 4.

1. An AND of at most $`r`$ input bits is available with a one-sided guard.
   Pad with ones, obtain the second bit of (1) by a copy echo and return
   the remaining outputs by the actual inverse. This supplies
   $`\nu_r\,\mathrm{AND}`$. The observer obtains the very same $`\nu_r`$
   without needing the inputs. Negated literals use fixed complements on
   the shift vector. An unguarded Boolean multiplication of two shift
   coordinates costs only constantly many visits by the ordinary bilinear
   mixed difference, even with shared input coordinates.
2. Any fixed-depth, polynomial-in-$`k`$ size Boolean circuit of AND, OR,
   NOT, parity, and threshold gates can be implemented as a **returned XOR
   of some deterministic function** for every fixed mask assignment. It has
   a separate test $`\lambda`$ depending only on these masks and
   independent further masks, such that $`\lambda=1`$ implies the function
   is correct on all inputs. Use returned shifts for every logical layer. A
   threshold pads its inputs with zeros and uses the binary count from (1)
   followed by a comparison with a fixed integer. The comparison XORs the
   disjoint cases of a first differing bit and, if appropriate, equality,
   each tested by a guarded AND. The number of extra gates is polynomial in
   $`\log r`$. Complements and XORs are affine. An OR uses the complement
   of an AND of complements. Under failures, the resulting functions can be
   arbitrary, but are still literal returned binary XORs. No provisional
   negation of a failed AND is used as a certified predicate. For a full
   module with at most $`r`$ such $`S_r`$ gates, observe all its gate
   success bits and apply one more independently masked guarded AND to
   them. This defines $`\lambda`$. Its probability of failure is at most
   $`(r+1)r^{-2}`$ by the inductive hypothesis. Correctness holds whenever
   it is one. The observer for $`\lambda`$ calls the gate observers on
   constant inputs, then the validation AND on those returned shifts. The
   validation AND uses distinct masks from the gates it checks.
3. To supply simultaneous inputs, turn one shift $`E`$ into a joint shift
   for any affine collection of its coordinates, including arbitrary
   duplications, by a CNOT shear before and after $`E`$, followed by
   $`E^\dagger`$ on its original targets. Apply constants separately. At a
   threshold layer use identical padded $`S_r`$ schedules with separate
   masks, imposing one joint shift at their synchronized input requests.
   When only a subset of coordinates is retained, copy that subset to the
   output by a CNOT difference and actually reverse the calls, regardless
   of the old targets. Earlier wires still needed at later layers are
   included in the returned shift by the same operation. Thus the number of
   sequential logical layers controls the depth multiplier and visit count.
   The fan-in, number of parallel gates and number of copies enter the
   volume. External $`E`$ and $`E^\dagger`$ always have the same completed
   XOR action, so a simultaneous layer may use a common orientation. No
   oracle is conditionally executed on a quantum branch.

The module output remains a deterministic shift when $`\lambda=0`$. It will
only be trusted where $`\lambda=1`$. The module and the observer for
$`\lambda`$ use identical masks for the corresponding gates. All other
private space is separate. If an external shift uses such a validator while
the gates are paused, the observer convention permits that use. Any call on
masks that overlap physically is sequenced, with the user of the returned
shift paused. It is never simultaneous with the caller's own motion of
those masks.

The synchronized use of lower words also allows a joint input shift
controlled by their own masks. To see this, fix all the original mask
labels in the layer and an external control sector. At an input boundary
every running word has each mask back in that original sector by induction.
Its other scratch can still be entangled with masks or arbitrary private
data. On this block the joint supplied shift is exactly the product of the
required translations on disjoint destinations, including where those
translations depend on the other words' original mask labels. The next
local segments then have the same action as the independent ideal-input
circuits. Induction over the aligned call positions and linearity give the
assertion on arbitrary joint inputs. Between these positions no work or
target of a running word is shared. Any observer invoked here is a fresh
word on the preserved masks with completely separate private scratch.

### The arithmetic needed is in this circuit class

Here are direct nonuniform constructions to fix the scope of the claim. All
bit lengths and numbers of integers in this paragraph are polynomial in
$`k`$.

- Many nonnegative integers can be summed in constant threshold depth.
  Split them into base $`B=2^h`$ digits, where $`B`$ exceeds the number of
  summands and is polynomial in $`k`$. A sum of corresponding digits is
  polynomially bounded, so its exact value can be tested by all unary
  thresholds on a polynomial number of copied input bits. Separate this sum
  into its low digit and a carry less than $`B`$. The result is a sum of
  two ordinary long binary words. For each carry of this last addition, OR
  the possibilities for the last carry generator followed by propagating
  bits. This has constant AND/OR depth. Signed or modular variants use
  sufficiently many bits and negation.
- For iterated products use a fixed finite list of distinct primes of
  polynomial size, with product $`M`$ exceeding the possible integer
  result. Such lists can be found by enumeration. For example
  $`\binom{2m}{m}\ge 2^{2m}/(2m+1)`$ and the exponent of a prime $`p`$ in
  this binomial coefficient is at most $`\lfloor\log_p(2m)\rfloor`$ by the
  factorial formula. Thus the product of the primes up to $`2m`$ has binary
  logarithm at least $`(2m-\log_2(2m+1))/\log_2(2m)`$, ample for
  polynomially many result bits at polynomial $`m`$. Reduce each operand
  modulo each small prime by a weighted sum with weights $`2^j\bmod p`$ and
  a polynomial-size lookup on the bounded sum. For each small field,
  hardwire its multiplication labeling by a cyclic ordering of its nonzero
  elements and a separate zero flag. The product uses addition of these
  labels modulo $`p-1`$, or zero if any factor is zero. These are
  polynomial-size finite tables and bounded sums. Reconstruct by summing
  the standard fixed Chinese remainder coefficients in $`[0,M)`$ times the
  residues. Each term can be selected from a polynomial list of constants.
  The sum is at most a polynomial multiple of $`M`$, so compare it with all
  possible multiples, subtract and select in parallel. This proves the
  needed constant-depth nonuniform construction without assuming
  general-purpose unit-cost arithmetic.
- Modulo $`2^k`$, take reduced nonnegative representatives before forming
  products. An odd $`b`$ has inverse $`\sum_{i=0}^{k-1}(1-b)^i`$, since
  $`(1-b)^k=0`$ modulo $`2^k`$. The preceding operations pay this sum, all
  path products of $`O(k)`$ ratios, all arithmetic additions, and
  comparison with fixed dyadic numbers of polynomial bit length.

The total size of any of our fixed arithmetic modules before choosing $`r`$
is polynomial in $`k`$. Padding threshold gates only adds
$`\mathrm{poly}(\log r)`$ comparison overhead in the number of $`S_r`$
gates. The final choice of the exponent $`D`$ in (2) can therefore dominate
the module sizes including validation, as well as the key length and group
count below.

## 3. Polynomial-size clean relative readout

The signed clock on $`q=Q/2`$ computational labels has
$`T|z\rangle=(-1)^{[z=q-1]}|z+1\bmod q\rangle`$. Its complete eigenbasis is
$`|\xi_b\rangle=q^{-1/2}\sum_z\zeta^{-bz}|z\rangle`$ with odd $`b\bmod Q`$,
$`\zeta=e^{2\pi i/Q}`$, eigenvalue $`\zeta^b`$. An ordinary $`Q`$-cycle has
eigenbasis $`|\chi_a\rangle=Q^{-1/2}\sum_j\zeta^{-aj}|j\rangle`$ for all
residues. We require the XOR of $`ab^{-1}\bmod Q`$, preserving both clocks,
with the numerator ordinary or signed and the denominator signed. The
probes below are coherent. No eigenstate is prepared and no probe is
measured.

The
[earlier clean readout](RELATIVE_CLOCK_EXTRACTION.md#2-a-short-family-of-probes)
uses a nearest-vector decoder among exponentially many labels. We need
polynomially many classical gates in the short parameter $`k`$. Change the
probes and decoder and reuse
[exact calibration](RELATIVE_CLOCK_EXTRACTION.md#3-symmetrization-and-exact-calibration).

### A polynomial decoder

For a residue $`a\bmod 2^k`$, put $`\theta_j=a/2^{j+1}\bmod1`$ for
$`0\le j\lt k`$. Use two probe types for each exponent $`2^{k-1-j}`$ to
estimate $`\cos(2\pi\theta_j)`$ and $`\sin(2\pi\theta_j)`$ separately. Each
type is repeated $`C_1(k+1)`$ times, with a sufficiently large absolute
$`C_1`$. In the computational distribution the signs are independent on
each fixed eigenlabel. With probability at least $`15/16`$ all $`2k`$ means
are within $`1/32`$ of their expectations, since Hoeffding and a union
bound give failure at most $`4k\exp[-C_1(k+1)/2048]`$ with $`C_1`$ chosen
for all $`k\ge1`$. Assign $`\tilde\theta_j`$ to the nearest of 64 equally
spaced unit-circle points using the observed mean pair, with fixed ties.
This is a polynomial-size table on the two bounded counts. Algebraic chord
comparisons permit exact choices even at ties. When the means are accurate,
its chord distance to the true point is at most
$`2\sqrt2/32+\pi/64\lt 2\sin(\pi/16)`$, hence circular distance below
$`1/16`$.

Take $`\theta_{-1}=\tilde\theta_{-1}=0`$. Then the integer

```math
 b_j=2\theta_j-\theta_{j-1}
```

is bit $`j`$ of $`a`$. Write $`\tilde\theta_j=\theta_j+n_j+e_j`$ with
$`n_j`$ integral and $`|e_j|\lt 1/16`$ on success. Rounding
$`2\tilde\theta_j-\tilde\theta_{j-1}`$ to the nearest integer, allowing
negative results, gives $`b_j+2n_j-n_{j-1}`$. Multiplying by $`2^j`$ and
summing telescopes to $`a`$ modulo $`2^k`$, since $`n_{-1}=0`$ and
$`|2e_j-e_{j-1}|\lt 3/16`$. This is a parallel classical decoder of the
type in Section 2.

### Calibration and exact verification

Use these probes on the two symmetrized labels $`d=t'(a+s'b)`$, $`e=t'b`$
with $`s'`$ uniform, $`t'`$ uniform odd, prepared coherently by Hadamards
with the low bit of $`t'`$ fixed to one. The two-label success probability
is at least $`7/8`$. For a control qubit prepared in plus, apply the clock
power controlled by that qubit, then apply $`S^{-r'}`$ and H, $`r'=0,1`$.
The computational sign mean is $`\mathrm{Re}(i^{-r'}\zeta^{na})`$ for power
$`n`$. Both probe lists together have polynomial length. For probe control
strings $`y,y'`$ and the two sums $`J,J'`$ of the corresponding powers
times the control bits, execute $`U_A^{t' J}T_B^{t'(s' J+J')}`$ before the
final probe Cliffords, with $`U_A`$ the numerator cycle and $`T_B`$ the
signed denominator cycle. The combined signed and ordinary powers use a
constant number of arithmetic permutations. For a signed power these are
the exponent sum and product, its wrap sign, and the modular translation of
the clock coordinate. Both the forward classical permutations and their
inverses are in Section 2's class.

The probe candidate is $`\widehat d\widehat e^{-1}-s'`$ when $`\widehat e`$
is odd, otherwise invalid. The map $`(s',t')\mapsto(d,e)`$ is a bijection
onto all pairs with $`e`$ odd. For fixed probe outcomes with an odd decoded
denominator the candidate is correct precisely when

```math
 d=e\widehat d\,\widehat e^{-1}\pmod Q.
```

Hence the probability $`P`$ of a correct valid ratio is sector-independent
and at least $`7/8`$. For each probe on label $`a'\in\{d,e\}`$ the sign
probability has numerator $`2\pm(i^{-r'}\zeta^{na'}+i^{r'}\zeta^{-na'})`$
over 4. After substituting the required value of $`d`$, each root power in
the expansion is a fixed power of $`\zeta^e`$. Its average over odd $`e`$
is $`0`$ or $`\pm1`$. Thus the expanded real numerator is a Gaussian
integer, and $`P`$ lies on the grid $`1/(Q4^m)`$ where $`m`$ is the total
number of probes.

Precompute $`P`$ exactly by finite enumeration. Choose

```math
 \alpha=2^{-k-2}\left\lfloor\frac{2^{k+2}}{4P}\right\rfloor,
 \qquad \beta=Q(1/4-\alpha P).
```

Here $`\alpha\le 2/7`$, $`0\le\beta\lt 1/4`$, and both have polynomial bit
length. Choose the estimate with weight $`\alpha`$, an independent uniform
guess with weight $`\beta`$ and an invalid record otherwise. The choice
uses a uniform binary register and fixed comparisons. The successful weight
is exactly $`\alpha P+\beta/Q=1/4`$.

To reflect the successful records, for a candidate $`w`$ phase a uniform
register $`j`$ by $`\zeta^{j(a-bw)}`$ using both clocks. Apply Hadamards to
$`j`$. The zero outcome has squared weight one for a correct ratio and zero
otherwise, by summation over $`j`$. Negate on zero and validity, then run
the actual inverse.

Let $`v`$ be the normalized prepared vector on a clock sector and $`P_0`$
the projector onto successful records. Then

```math
 (2|v\rangle\langle v|-I)(I-2P_0)v=2P_0v
```

since $`\|P_0v\|^2=1/4`$. Conjugate the reflection about zero on **all**
initialized preparation wires, including arithmetic scratch, by the
preparation unitary. Leave the clocks and arbitrary work unrestricted in
the zero projector. Its conjugate projects onto the prepared vectors on the
orthogonal clock sectors, tensored with identity on dirty work. Only the
action on the initialized subspace enters this identity. Copy the ratio by
XOR and reverse the amplified computation, preserving both clock
eigenlabels and all phases. The same symmetrization works for a signed
numerator.

All quantum actions between the classical modules are Clifford operations
or reflections implemented by a tested short predicate and a Z echo. For
the reflection positive on zero one may include the scalar $`-I=XZXZ`$ on
an arbitrary bit. To implement a classical permutation on a clean sector,
XOR its value into a clean output, swap and clear the old input by the
inverse function XOR. There are constantly many sequential modules, and
their zero-key requirements are polynomial in $`k`$. If any elementary
$`S_r`$ in these modules can fail, the whole clean readout is relied on
only where its combined validator from Section 2 is one. On all masks it is
at least a unitary preserving **the lower-level masks** at the end. Motion
of its own clean-input key when the validator fails will be handled by the
selection rule.

## 4. Constructing the exact guarded count

### 4.1. Arithmetic payloads and a reusable slot

Use a binary tree with parent $`\lfloor i/2\rfloor`$ for $`i>1`$, with
$`t`$ vertices and modulus $`Q=2^k>(t+1)^2`$. For each nonroot vertex, read
the parent signed label relative to the vertex signed label. At the root
the ordinary counter supplies the numerator and the signed root supplies
the denominator. Each vertex also uses a fixed list of permutations
implementing selected additions and signed powers. All have polynomial-size
classical descriptions as just proved. The following involution
decomposition avoids a large relabeling table.

To translate a vector of words $`y`$ by $`c`$ depending only on stable
controls, with each word reduced modulo its own power of two, take a
further arbitrary bit $`h`$. The involution

```math
 F_c(h,y)=(1-h,c-y)
```

is obtained by conjugating $`X_h`$ by the permutation which replaces $`y`$
by $`c-y`$ only at $`h=1`$. That latter permutation is its own inverse and
has a short arithmetic circuit of Section 2. Executing $`F_0,F_c`$ in time
order gives $`y\mapsto y+c`$ and returns $`h`$. This covers parallel
addends, the sum into an exponent and addition of an exponent into a clock
coordinate. For a Boolean sign on the old clock coordinate, apply a Z echo
to an arbitrary extra payload bit around the arithmetic XOR of the sign
bit. The arbitrary bit returns. The conditional complements in the
controlled increment echo are Clifford maps with a bounded-degree selected
version.

As in the
[selective echo](TERNARY_KEY_ROUTING.md#4-use-the-certificate-without-reading-any-unknown-label),
reserve a common polynomial key length $`K`$ covering the clean inputs for
any slot operation, including the clean temporary output of its in-place
permutation. Each slot has its own raw $`K`$-bit key $`A_b`$ and arbitrary
payload and scratch. Allocate also independent lower masks for all the
$`S_r`$ gates used in the slot's classical modules. Let $`\lambda_b`$
validate **all** of them by the construction of Section 2, including the
forward and reverse arithmetic tables, the readout calibration and its
verification. It is one fixed predicate for the slot, reused across all its
tasks. Thus if $`\lambda_b=1`$, every slot operation preserves the whole
zero-key subspace, and so also its complement. If $`\lambda_b=0`$, the raw
key can move freely without affecting its eligibility, defined next.

### 4.2. Exact selection despite failed tests

Choose $`s`$ groups of $`2^K`$ slots at each vertex, with $`s`$ a
sufficiently large polynomial in $`k`$ to be fixed below. Use distinct
lower masks for different positions in the following test unless an
observer explicitly reuses a mask. In each group, index slots by all
$`K`$-bit strings $`b`$ and set

```math
 \begin{aligned}
 h_b&=\lambda_b\,\xi_b[A_b=0],\qquad &j&=\bigoplus_b b h_b,\\
 v_b&=h_b\,\xi'_b[j=b], &g&=\bigoplus_b v_b ,
 \end{aligned}
```

where $`\xi_b,\xi'_b`$ are the intrinsic success bits of the independently
guarded equality tests. The equality tests are padded ANDs from Section 2
and all additional products in this display have bounded fan-in. Regardless
of the failures, at most one $`v_b`$ can hold. The masks of each equality
test are disjoint from the key it checks. Every completed slot unitary
preserves all $`h_b`$. For an invalid slot the factor $`\lambda_b`$ stays
zero independent of the raw key, and for a valid slot the zero-key
projector is preserved. All lower masks return.

For group $`l`$, introduce a separate classical circuit for the path
arithmetic of its vertex from Section 4.3. Write $`\gamma_l`$ for the
validator of that circuit. The circuit may use the selected ratios and all
path data as **virtual inputs**. Its validator never needs any of those
values. Use a separate padded $`S_r`$ for the prefix test of each group and
denote its success bit by $`\omega_l`$. Set

```math
 e_l=g_l\gamma_l\omega_l,\quad
 p_l=\omega_l\prod_{j\lt l}(1-e_j),\quad
 \sigma_{l,b}=v_{l,b}\gamma_l p_l.\qquad\text{(3)}
```

The value $`p_l`$ is exactly the guarded conjunction emitted by that prefix
test. Since $`v_{l,b}=1`$ implies $`g_l=1`$, some slot is selected if and
only if at least one $`e_l=1`$. When there is one, it is the valid slot in
the **first** such group. Let $`a_i`$ be the parity of all $`\sigma_{l,b}`$
at vertex $`i`$.

Here is the schedule for (3). All prefix tests are identical padded $`S_r`$
words, run in parallel on distinct masks. Whenever they request their
external shift, pause all of them. In this interval compute the joint shift
of the $`e_j`$ using the observers of the very same $`\omega_j`$ on
hardwired zero, together with the separate $`g_j`$ and $`\gamma_j`$
computations. Duplicate and complement the needed coordinates by the CNOT
shear rule and actually reverse the temporary computations. The masks of
each prefix test are preserved at that boundary by induction. Every
observer uses fresh non-mask scratch. It acts as a function of the original
masks even on a superposition where the suspended work is entangled with
them. Within a hardwired observer, any further such request is at strictly
smaller arity. There is no sequence of $`s`$ successive decisions. Formula
(3) would be unreliable if the earlier groups were counted as eligible
without their $`\omega_j`$ factors.

Swap the primary payload with the selected slot by three sweeps. XOR the
primary bits into the selected slot, XOR the parity of selected slot bits
into the primary, then repeat the first sweep. When there is no selected
slot this is identity. Apply the actual inverse after the operation. The
sweeps and selected centers use only bounded-degree products of the exact
selectors and stable bits. In each sweep the selected source and target
bits are distinct. The shared primary control can be included in the
parallel cubic construction of Section 1. For a relative XOR, the routed
payload consists of the two clocks and an arbitrary internal output. XOR
the selected internal output into an external destination before and after
the parallel clean readouts, then reverse the readouts. The two copies
cancel the original contents and leave the selected relative label. For the
involution above use the parallel relabelings, a selected $`X_h`$ and their
actual inverses. For the sign use a selected Z before and after the
parallel sign XORs and actually reverse the XORs. In every case the
selection is invariant at the boundary of those parallel slot words. On
each fixed selector block the center ignores all unselected slots. Their
actual inverses cancel arbitrary off-code motion even on entangled inputs,
restoring the individual raw keys before any outside visit. The action on
the primary payload is therefore exactly the specified operation when
$`a_i=1`$, and exactly identity otherwise, for all masks.

### 4.3. The counter with an out-of-range failure value

For vertex $`i`$ write $`C_i`$ for its children, $`P_i`$ for the nonroot
vertices along its path, $`\beta_i`$ for its odd signed clock eigenlabel
and $`x_i`$ for the corresponding input bit. Use the
[alignment tree](SIGNED_CLOCK_ALIGNMENT.md#2-align-the-powers-using-one-tree),
of height at most $`k`$ and maximum degree three. Give the two child edges
distinct colors avoiding the parent edge. Use the three disjoint matching
stages to obtain
$`\rho_i=a_i\beta_{\lfloor i/2\rfloor}\beta_i^{-1}\bmod Q`$ for $`i>1`$.
Together with linear copying this gives a joint returned shift of the
$`\rho_i`$, the $`a_i`$ and the computational coordinate $`j`$ of an
arbitrary ordinary counter. The external input is inserted separately
below.

At each vertex every one of the $`s`$ parallel path arithmetic circuits
computes both alternatives, indexed by $`b=0,1`$,

```math
 g_i^{(b)}=j a_1\left(b+(t+1)\sum_{c\in C_i}(1-a_c)\right)
 \prod_{h\in P_i}\rho_h\pmod Q.
```

These computations are all classical circuits of Section 2 on $`O(k^2)`$
input bits, supplied by the joint returned shift. They use multiplication,
summation and bit operations. Whatever the masks, their actual outputs are
returned XORs of deterministic functions. XOR the outputs after multiplying
each by its group selector $`\bigoplus_{b'}\sigma_{l,b'}`$, using a
bilinear mixed difference. This gives exactly the requested pair where
$`a_i=1`$, since any selected group has $`\gamma_l=1`$. Else it gives zero,
which is also the desired pair because the path is broken or the root
failed.

The same group validator must include **both** options. This increases the
number of small arithmetic gates by at most a constant factor. These two
returned shifts use no external query $`E`$. All routed echoes have
restored the individual slot keys at completion. Form the desired joint
exponent XOR $`U`$ by the binary identity

```math
 \mathrm{bin}(g_i)=\mathrm{bin}(g_i^{(0)})
 \oplus x_i\bigl(\mathrm{bin}(g_i^{(0)})\oplus
 \mathrm{bin}(g_i^{(1)})\bigr).
```

The last term is a bilinear mixed difference between one joint shift of all
$`x_i`$ and one joint shift of the option differences. The products here
act separately on the bits of the two option words. Use a constant number
of calls to the shifts and their actual inverses, plus the constant-depth
shared cubic phase batch. The options are controlled by the clock
eigenbasis, counter coordinate and the unchanged masks. They commute at
completed shift boundaries with the external shift, whose own input is
external data and the same unchanged masks. In particular the whole counter
word $`V_m`$ below costs an absolute constant number of visits to the
outside $`E`$, irrespective of the number of lower-level visits **inside**
the option calculations.

There is one more scheduling issue here. In computing the inputs to the
path circuits, the ratios and the vertex flags use the group validators
$`\gamma_l`$ of those circuits. The requesting layer of path circuits is
paused at its input boundaries, so its $`S_r`$ masks are available for
their hardwired observers. Whenever a composed circuit for a prior layer is
called, its own masks are separate from the later ones. The computation of
the validator on gate observers depends only on masks and never on ratios,
selectors or path inputs. It therefore does not call back into the
suspended path computation. This is the same input-boundary rule as for
(3).

#### Exact application of the powers

To apply the aggregate of $`T_i^{g_i}`$, convert the bitwise XOR to modular
addition and take a difference of powers. Use arbitrary $`k`$-bit words
$`A_i'`$ and $`B_{id}`$ for each vertex and bit position $`0\le d\lt k`$
(one $`A_i'`$ per vertex). For position $`d`$ let $`b`$ be the high $`k-d`$
bits of $`B_{id}`$, $`f`$ an arbitrary private $`k-d`$ bit word and $`z`$
the old low bit of the **addend** $`f`$. At each vertex let $`P`$ add every
$`f`$ to the corresponding $`b`$, and let $`K_0`$ complement each $`b`$
when its $`z`$ is one. These are joint permutations of $`O(k^2)`$ bits at a
vertex, implemented guarded by that vertex's $`a_i`$. Use the returned
$`U`$ on the low bits of all $`f`$. In chronological order run

```math
 K_0,\ P^\dagger,\ U,\ P,\ U^\dagger,\ K_0.
```

Where $`a_i=1`$, the change between complements is
$`(f\oplus g_{id})-f=(-1)^z g_{id}`$, where $`g_{id}`$ is bit $`d`$ of
$`g_i`$ and XOR changes only the low bit of $`f`$. Since bitwise
complementation maps $`b`$ to $`-1-b`$, the outer complements cancel the
sign and offsets, giving $`B_{id}\gets B_{id}+2^d g_{id}`$. Where
$`a_i=0`$, $`g_i=0`$ and the whole word is identity there. Call the result
$`J`$.

Let $`L_0`$ add the sum of all $`B_{id}`$ at a vertex into $`A_i'`$ on
success. It is a single guarded permutation of $`O(k^2)`$ bits. Then
$`L_0^\dagger,J,L_0,J^\dagger`$ adds $`g_i`$ modulo $`Q`$ into each
$`A_i'`$ and returns all other registers. Call it $`B`$. Let $`W_0`$
perform $`T_i^{A_i'}`$ at each successful vertex. This is a guarded signed
permutation on the label and exponent, including sign
$`(-1)^{\lfloor(z+A_i')/q\rfloor}`$ on the old clock coordinate $`z`$
**before** the unsigned translation. Exponent overflow modulo $`Q`$ is
harmless since $`T_i^Q=I`$. Now $`W_0^\dagger,B,W_0,B^\dagger`$ returns the
exponents and acts, on the stated clock eigenbasis, by

```math
 \zeta^{\sum_i\beta_i g_i}=\zeta^{\beta_1 j m},\qquad
 m=\sum_{i\ \mathrm{live}}\left(x_i+(t+1)\sum_{c\in C_i}(1-a_c)\right).
```

Call this word $`V_m`$. The eigenbasis statement is valid at every
completed $`W_0`$ because on failure that operation is exactly identity.
Each arithmetic word finishes before any readout reuses its keys. No
internal motion of a key, payload or clock is assumed to commute with
another call.

Here live means every vertex on the path including both endpoints
succeeded. The product of relative labels on a live path telescopes to
$`\beta_1\beta_i^{-1}`$ modulo $`Q`$. Every broken path gives zero
exponent. Every failed child of a live parent contributes its penalty at
that parent. On the ordinary counter eigenbasis this changes the key $`c`$
to $`c-\beta_1m`$. If the root succeeded and any other vertex failed, the
shallowest failed vertex contributed at least $`t+1`$ at its parent. Always
$`m\le t+(t+1)(t-1)\lt Q`$. On full success $`m=|x|`$.

### 4.4. A provisional count at arity $`h`$

Return to the notation of (2). The two provisional arities $`h=t`$ and
$`h=Q_t`$ both use **full** guarded counts $`S_{r_h}`$ of smaller arity.

Use exactly the vertices, selection, validators, and power application of
Sections 3–4.3, with $`h`$ substituted for $`t`$ and the two exponent
options in Section 4.3. Denote by $`G_h`$ the conjunction of the vertex
successes. This is a mathematical description, never a physical gate. The
ordinary counter and the signed root labels of this **provisional** word
are $`c,\beta`$. Their relative label is $`u=c\beta^{-1}\bmod Q_h`$. The
action of $`V_m`$ changes it to $`u'=(u-m)\bmod Q_h`$ when the root
succeeds. In the provisional word, these two clocks are active scratch and
may move during calls to its input shift. The input shift must not act on
them. All other masks, including the descendant spectator labels, keep the
input-boundary property of Sections 1–4.

Use the guarded root readout $`R`$ as a virtual input, with no occurrence
of the outside shift, to construct a returned XOR into an arbitrary bank of
length $`Q_h`$. Write $`e_u`$ for the unit vector at coordinate $`u`$. When
the root succeeds, the desired displacement is

```math
 I(u)=\eta_u e_u.\qquad\text{(4a)}
```

For each $`v=0,\ldots,Q_h-1`$, a padded lower $`S_{r_h}`$ tests equality
$`u=v`$ by its guarded conjunction. Use $`s_h=\lceil k_h^{A_0+3}\rceil`$
independent replicas of this test for that coordinate. Apply (3) with a
single candidate per replica, $`v_{l,0}=g_l=1`$, and $`\gamma_l`$ the
observed success of replica $`l`$. Use distinct prefix-test masks. The
factors $`\gamma_l`$ here are intrinsic guard bits and can be read without
invoking the root readout. Give only the first eligible replica's result to
the output by a bilinear mixed difference. Its effective success $`\eta_v`$
means some $`\gamma_l\omega_l=1`$ for that coordinate. All coordinate and
replica gates have synchronized input requests. The root's readout shift is
duplicated by the joint CNOT shear, so the depth does not multiply by
$`Q_h`$ or $`s_h`$. Section 5 shows the failure bound below. The entire
vector $`(\eta_v)_v`$ has a returned XOR obtained by taking the parity of
the corresponding exclusive group selectors, using constant-input
observers. This computation uses no root readout, counter or external
input. The $`\eta_v`$ depend only on this group of lower masks, including
their spectator labels. For every fixed assignment of spectators,

```math
 \Pr[\eta_v=0]\le\exp(-s_h/64).\qquad\text{(4b)}
```

The masks giving $`\eta_v`$ are held fixed over all uses of the bank (4a).
If the root fails, its readout adds zero and the final answer is suppressed
by the root success bit.

Let one bank toggle be (4a), and the second be the **whole** word

```math
 V_m,\quad I,\quad V_m^\dagger
```

in time order on another arbitrary bank, using the very same masks in
$`I`$. Thus its toggle when the root succeeds is $`\eta_{u'}e_{u'}`$. In
particular $`V_m`$ is **outside** all recursive uses of the readout to
implement $`I`$. With two arbitrary old banks, the usual four corners can
take any binary bilinear form of these two displacements. For a matrix
$`B`$ the result is obtained by polarizing $`Y_0^\top B Y_1`$ instead of
the identity inner product. Its monomials use private dirty phase targets,
so even a dense $`Q_h\times Q_h`$ array for each of $`O(k_h)`$ outputs
costs polynomial volume in $`h`$ and constant T-depth for the cubic sweeps.
Include the root success bit by a further bounded-degree mixed difference.

Choose the entry at position $`(u,u')`$ of each matrix to be the desired
output bit in the following vector, where $`d=(u-u')\bmod Q_h`$.

```math
 b_h(d)=[d\le h]\,\bigl(1,[d=h],\mathrm{bin}(d),[d=0]\bigr).
```

Use the prescribed count width on valid entries and zeros on invalid ones.
If the root succeeded but some other vertex failed, $`m>h`$ and
$`m\lt Q_h`$, giving zero. If the root failed, the extra root factor gives
zero. If every vertex succeeded, $`m=|x|`$. Consequently the provisional
word, denoted by $`P_h`$, adds the exact vector

```math
 G_h\,\eta_u\eta_{u-|x|}\,b_h(|x|),\qquad\text{(4c)}
```

where the subscript is interpreted modulo $`Q_h`$. This is still a returned
XOR on the clock eigenlabels, which are restored at the end. The factor can
depend on the input through $`u-|x|`$. Hence (4c) alone does **not**
satisfy the strong inductive contract. All occurrences of the outside shift
in $`P_h`$ are in a constant number of $`V_m`$ words, each with a constant
number of such occurrences by Section 4.3. Nothing in the implementation of
(4a) calls the outside shift.

### 4.5. Validate the whole bank by an independent provisional word

For the main $`P_t`$ let $`H_0=\prod_{v=0}^{Q_t-1}\eta_v`$. The
displacement of $`1-\eta_v`$ for all these $`Q_t`$ coordinates is available
jointly without the main external shift or its clock labels. On this
virtual input, use a separate provisional $`P_{Q_t}`$ and retain its
**last**, zero-test bit by the copy echo. Denote its root and
ordinary-counter relative label by $`z`$ and its vertex and bank successes
by $`G',\eta'_j`$. By (4c) this last output is exactly

```math
 B=H_0\,G'\,\eta'_z.\qquad\text{(4d)}
```

Indeed, if any $`\eta_v=0`$ the zero test vanishes irrespective of all
label-dependent failures. When all are one, the validator is counting zero,
the two relative labels agree and the two identical factors multiply to
$`\eta'_z`$. The validator's outside shift acts only on the main bank masks
and its own target, with separate non-mask scratch. It never calls $`P_t`$,
constructs path data for $`P_t`$, or inspects the main clock registers.

Multiply the first three fields of (4c) at $`h=t`$ by (4d), using a binary
mixed difference of the two completed returned shifts. The two shifts have
controls diagonal in the same mask and label bases and their target fields
are separate. On $`H_0=1`$ every main bank entry is available, and on
$`H_0=0`$ the product vanishes. This gives (1) with

```math
 \nu_t=G_t H_0 G'\eta'_z.\qquad\text{(4e)}
```

In particular (4e) is independent of the main relative label, the outside
input, and their correlations with anything else. The main two clocks can
remain arbitrary non-mask scratch. The two clocks defining $`z`$ in the
**validator** are added to the spectator mask of the full $`S_t`$.

This distinction is essential for the observer contract. During each actual
external call the whole validator is idle. Its two added spectator labels
are therefore preserved, as are all the descendant masks and spectator
sectors by induction. During the validator word, its own two active clock
labels may move, but no actual outside call occurs. The provisional word
always returns them at its completed boundary. The mixed difference only
alternates complete words and a fixed bilinear gate. The main active clocks
need never be observed during an external call. Thus the full $`S_t`$ has
the suspended-input property of Section 1. Its actual inverse has that
property too, because the completed word and each prefix up to a call
preserve all mask sectors. At a later use of its observer with fixed
all-zero input it uses the very same validator spectator clocks, and
unrelated fresh main clocks. Independence of the main labels in (4e) is
what makes that permissible. In contrast, allowing the outside shift to
depend on a moving main label $`u`$ would break reversibility. On a
successful path, weights zero at $`u=0`$ and one at $`u=1`$ would send both
labels to zero under $`u\mapsto u-|x(u)|`$.

<a id="count-resources"></a>

## 5. Failure fraction and resource bounds

All probability estimates in this section count independent uniform
computational values, conditional on fixed spectator labels, in the
**disjoint** mask registers of the physical construction. Repeated
observers use the same values, as required by (3).

Take an absolute $`A_0\ge2`$ large enough that the clean-slot key length
$`K\le C_0k^{A_0}`$. This length is determined by the classical and quantum
payloads and clean records in Sections 3–4.1. The individual $`S_r`$ gates
use arbitrary masks and scratch. Padded input copies and intermediate
comparison outputs use returned shifts on arbitrary targets. Thus one can
fix the key bound before choosing the padding exponent. Set
$`s=\lceil k^{A_0+3}\rceil`$. Choose $`D`$ in (2) large enough that
$`r\ge s,K`$ and each validation tests at most $`r`$ primitive gates,
including the polynomially many arithmetic gates and their comparison
circuits. The number of elementary threshold tests needed by the arithmetic
prior to padding is a fixed polynomial in $`k`$ and the overhead for
comparing an $`r`$-count with a constant is polynomial in $`\log r`$. Each
validator handles a single slot or one path circuit. This also lets $`r`$
dominate the input counts for all individual threshold gates. Increase the
lower cutoff for $`t`$ so these inequalities and $`r_t,r_{Q_t}\lt t`$ hold.

A slot's validator $`\lambda_b`$ succeeds with probability at least
$`1-(r+1)r^{-2}`$. A separate zero test has success at least $`1-r^{-2}`$.
Since both are independent of the raw key, for $`r`$ large the probability
of $`h_b=1`$ lies between $`2^{-K-1}`$ and $`2^{-K}`$. The $`h_b`$ use
disjoint mask sets within the group. Therefore the probability of exactly
one active $`h_b`$ is at least

```math
 \tfrac12(1-2^{-K})^{2^K-1}\ge1/(2e).
```

In that event the independent guarded test $`\xi'_b`$ accepts that
candidate with probability at least $`1-r^{-2}`$. The independent path
validator and prefix success also each have probability at least $`1/2`$.
Hence each $`e_l`$ in (3) equals one with probability at least $`1/64`$.
The $`e_l`$ are independent across the $`s`$ groups, since $`\omega_l`$
depends only on the masks of its own prefix gate, even though $`p_l`$ reads
other groups. Thus the probability of a given vertex failing is at most
$`\exp(-s/64)`$. The final bank coordinate selections obey the same
estimate.

Uniformly for every fixed spectator tuple the probability of failure of
(4e) is at most

```math
 (t+Q_t)\exp(-s_t/64)+(Q_t+1)\exp(-s_{Q_t}/64).\qquad\text{(4)}
```

The first term covers the $`t`$ main vertices and all $`Q_t`$ bank
coordinates. The second covers the validator vertices and its one required
coordinate, since $`z`$ is fixed. This is $`\exp(-\Omega(k_t^{A_0+3}))`$,
and in particular at most $`t^{-2}`$ above the base cutoff. No independence
between the two tests is needed for this union bound. All group reliability
estimates at lower arities apply for the fixed tuple by induction.

Let $`V_t`$ bound each gate count and width of $`S_t`$ with one unit
charged per outside call. Let $`w_t`$ be the total mask length, including
all spectator clocks. Write $`V_{\mathrm{sub}}=\max(V_{r_t},V_{r_{Q_t}})`$
and similarly $`w_{\mathrm{sub}}`$. For a fixed absolute $`C_2`$ we have

```math
 1+w_t\le 2^{C_2 k_t^{A_0}}(1+w_{\mathrm{sub}}),\qquad
 1+V_t\le 2^{C_2 k_t^{A_0}}(1+V_{\mathrm{sub}})^{C_2}.\qquad\text{(5)}
```

At provisional arity $`h`$ there are $`h s_h 2^{K_h}`$ slots with
polynomial overhead in $`k_h,r_h`$ per slot. Fan-out into the $`2^{K_h}`$
slots and parallel sweeps over them use explicit CNOTs and the
shared-control construction in Section 1. All banks and their dense
bilinear matrices have polynomial size in $`h`$ and $`s_h`$. The number of
successive logical layers is fixed, including the classical modules, one
prefix computation with hardwired observers, the three edge colors, the
four corners, the arithmetic echoes and the validation of the main bank.
Each layer can multiply volume by its number of lanes and the number of
lower-level gate requests. The validator observes the masks of the main
bank directly and never requests the main word. All recursive calls are at
one of the two smaller arities. Reusing an observer adds fresh private work
with the original masks. Each layer uses at most a fixed power of the
smaller volume per lane, and masks are the union of the actual lanes’ masks
and the local keys and spectators. Since $`k_{Q_t}=O(k_t)`$ and
$`(\log r_{Q_t})^{A_0}=o(k_t^{A_0})`$, strong induction gives
$`\log_2(1+V_t),\log_2(1+w_t)=O(k_t^{A_0})=o(s_t)`$.

<a id="outside-visits"></a>

### Visits to the input XOR

Count visits to $`E`$ in either orientation for a non-base size. In the
last two products, use the returned fields directly in the bilinear center
and reverse the whole supplying word. The second provisional word only
needs the main availability bits.

| Completed word | Visits including inverses |
| --- | ---: |
| Exponent options, selectors, observers, root readout, bank availability and second provisional word | 0 |
| Interpolated exponent XOR $`U`$ | 2 |
| Controlled increments $`J`$ | 4 |
| Exponent additions $`B`$ | 8 |
| Relative label translation $`V_m`$ | 16 |
| Translated bank toggle | 32 |
| Four corners for both banks | 64 |
| Provisional count $`P_t`$ with root factor | 128 |
| Guarded count $`S_t`$ with validation | 256 |

This upper bound is independent of lower gate visits. The translation
surrounds the **whole** second bank toggle, and both path options are
computed before the input-dependent product. Any wrapping copy echo adds a
constant factor. The finitely many base cases have their own finite
maximum.

### Depth recurrence

An internal layer of smaller calls supplied by a shift of depth $`D'`$ now
has depth

```math
 O\big(1+\max_{h\in\{t,Q_t\}}D(r_h)+D'\big).
```

There are only constantly many such nests, including observers and all the
echoes. In the validator the hardware computing $`1-\eta_v`$ for all main
coordinates has depth $`O(1+D(r_t))`$ by the same estimate, and it is
requested only a constant number of times by $`P_{Q_t}`$. Consequently

```math
 1+D(t)\le C_3\left(1+\max\{D(r_t),D(r_{Q_t})\}\right).
```

Here $`D(t)`$ denotes internal T-depth with outside calls counted at unit
depth. A joint input difference requires only two visits to the supplying
word, one in each orientation. A layer of synchronized children has the
maximum child depth plus at most a constant multiple of the supplying
depth, regardless of how many children share the shift. Both child arities
are bounded by a fixed polynomial in $`\log t`$. Two iterations eventually
give arity at most $`\log_2 t`$, so the number of levels on any path is
$`O(1+\log^*t)`$. The exact guarded primitive therefore has depth
$`2^{O(1+\log^*t)}`$. This closes the simultaneous induction on all sizes.
