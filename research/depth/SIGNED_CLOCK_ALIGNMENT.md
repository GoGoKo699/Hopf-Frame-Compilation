# From signed-clock ratios to a complete frame

[Signed cycles](COHERENT_COUNTER_SOURCE.md#signed-clock-translates) ·
[Polynomial decoding](POLYNOMIAL_OVERHEAD_INDICATOR_FUSION.md#a-polynomial-of-a-returned-shift-in-four-visits) ·
[Relative clock readout](RELATIVE_CLOCK_WINDOWS.md)

For both complete frame families, Section 5 proves a T-depth upper
bound $`O(\sqrt{\log(n+2)}\,(\log\log(n+4))^4)=o(\log n)`$ at
full error $`1/64`$, one clean qubit, square-root T-count and dirty
width and $`O(2^n/n)`$ elementary Cliffords. A separate
[recursive refinement](SHIFTED_KEY_ROUTING.md) improves the bound to
$`2^{O(\sqrt{\log\log(n+4)})}`$. This proof needs no such recursion.

An exact readout of the ratio of two odd clock keys suffices to align p
arbitrary signed clocks. Put the clocks on a binary tree, query its edges
in three matchings and evaluate all path products in a single polynomial
decoding step. The clocks keep their original keys. The powers applied to
them compensate the differences, so an arbitrary counter sees one common
odd multiple of the Hamming weight. Comparing two readings of that
counter eliminates its unknown origin. All rows can then run on
disjoint clocks, without any initialized work.

## 1. Input contract and conclusion

For an address of length $`p\ge1`$ put $`k=\lceil\log_2(p+1)\rceil`$,
$`Q=2^k`$, $`q=Q/2`$ and $`\zeta=\exp(2\pi i/Q)`$. A signed clock has q
computational labels and the orthonormal eigenbasis

```math
 |\xi_a\rangle=q^{-1/2}\sum_{z=0}^{q-1}\zeta^{-az}|z\rangle,
 \qquad a\text{ odd modulo }Q.
```

The signed cycle $`T|z\rangle=(-1)^{[z=q-1]}|z+1\bmod q\rangle`$
has eigenvalue $`\zeta^a`$ on this vector. In particular $`T^q=-I`$
and $`T^Q=I`$. The basis is used to prove identities on the full space.
The circuit requires no supplied eigenstate.

The [relative clock readout](RELATIVE_CLOCK_WINDOWS.md) supplies a
zero-clean exact word $`D_k`$ with action

```math
 |\xi_a,\xi_b,t,w\rangle
 \longmapsto
 |\xi_a,\xi_b,t\oplus (a b^{-1}\bmod Q),w\rangle .
```

It also supplies the same XOR when the first clock is an ordinary
k-bit clock in $`|\chi_a\rangle=Q^{-1/2}\sum_{j=0}^{Q-1}\zeta^{-aj}|j\rangle`$
for any a modulo Q. The denominator key b is always odd. Here t is an
arbitrary k-bit target, and w comprises every private helper. Write
$`d(k)=O(\sqrt{k}\log^4(k+2))`$ for a common forward and actual-inverse
depth bound for both versions. Each uses at most $`2^{O(k)}`$ T gates,
elementary Cliffords and dirty wires. All identities include literal
phases and arbitrary reference extensions.

For each fixed row $`v\in\mathbb F_2^p`$ the resulting circuit toggles
an arbitrary bit by $`[x=v]`$ exactly, returns all arbitrary work and
uses x only as read-only Clifford controls. Its native T-depth is at most

```math
 776d(k)+O(\log^3(k+2)),
```

with $`2^{O(k^2)}`$ volume, where volume bounds each gate count and
simultaneous dirty width. Sections 4–5 give the exact indicator and
the fixed-accuracy frame consequence.

## 2. Align the powers using one tree

Number the p clocks from 1 to p, with arbitrary odd keys
$`\beta_1,\ldots,\beta_p`$. The parent of clock i for $`i\ge2`$ is
$`\lfloor i/2\rfloor`$. The tree has height at most k and maximum degree
at most three. Color the two outgoing edges at a vertex distinctly,
avoiding the color of its incoming edge. Three colors suffice.
For each edge into i, use its own arbitrary output word and query

```math
 r_i=\beta_{\lfloor i/2\rfloor}\beta_i^{-1}\pmod Q.
```

Each color is a disjoint matching. Even if a call moves its clocks
internally, both keys return at the completed boundary before either
clock is used again. Thus three stages add all edge ratios by XOR.

Let $`e_i=x_i\oplus v_i`$ and let j be an arbitrary k-bit computational
label on a counter C. Include in the same shift an XOR of e and j into
separate arbitrary fields by CNOTs and fixed X gates. Denote this
joint shift by E. For the path from the root to i let $`P_i`$ list the
child endpoints of its edges. Define

```math
 R_i=\prod_{u\in P_i}r_u=\beta_1\beta_i^{-1}\pmod Q,
 \qquad g_i=j e_i R_i\pmod Q .
```

The root has $`R_1=1`$. Each output bit of each $`g_i`$ is a Boolean
function of at most $`s=k^2+k+1`$ shift bits. The exhaustive truth
table on those bits defines its multilinear polynomial over the binary
field, including arbitrary unused input patterns. The degree is at most s
and there are at most $`pk2^s`$ monomial occurrences in total.

Apply the [four-visit polynomial construction](POLYNOMIAL_OVERHEAD_INDICATOR_FUSION.md#a-polynomial-of-a-returned-shift-in-four-visits)
to E. It compares the old and displaced fields on each monomial's
variables with two private dirty indicator banks and a complemented
inner product. These comparisons share the same displaced fields
through read-only controls. The four visits to E and its actual inverse
serve **all** path products and output bits. The result, denoted by U,
adds all $`g_i`$ by XOR to arbitrary binary targets in depth

```math
 D_T(U)\le12d(k)+O(\log(k+2)).
```

The additional volume $`pk2^{O(s)}`$ fits the stated bound. The proof
applies on every clock sector because the completed E is a shift
controlled by that sector, and all other operations of the decoder
act off the clocks. No path product is taken on a dirty word as if it
contained the unmasked edge data.

## 3. Apply all signed powers and return the arithmetic work

All additions in this section are modulo Q unless a shorter word is
specified. We first turn U into an addition of $`g_i`$ to an arbitrary
private word $`A_i`$ for every i. This conversion keeps the original
clock sectors at each completed U boundary.

For each bit $`g_{ir}`$ of $`g_i`$, starting at $`r=0`$, allocate an
arbitrary k-bit addend $`B_{ir}`$ and an arbitrary $`(k-r)`$-bit helper
$`F_{ir}`$. Let b be the high $`k-r`$ bits of this addend, let f be the
helper and let u be its low bit. Let P add f to b modulo $`2^{k-r}`$.
Let K complement every bit of b when u is one. Use P and K in parallel
over all pairs $`(i,r)`$, and direct the entire output of U to the low
helper bits. Run the following operations in chronological order.

```math
 K,\quad P^\dagger,\quad U,\quad P,\quad U^\dagger,\quad K .
```

Between the complements, the helper returns and the change in b is
$`(f\oplus g_{ir})-f=(-1)^u g_{ir}`$, with the XOR acting on the low
bit. The complement acts by $`b\mapsto(-1)^u b-u`$. Its second
appearance cancels the sign and the two offsets. Thus this batch J adds
$`2^r g_{ir}`$ to every $`B_{ir}`$ and returns every helper. This is the
[controlled increment echo](../../docs/PARALLEL_DIRTY_LOOKUP.md#a-read-only-controlled-increment-using-two-additions)
with a joint XOR and the [fast private adders](../../docs/PARALLEL_DIRTY_LOOKUP.md#exact-modular-adders).

Let L add $`\sum_r B_{ir}`$ to $`A_i`$ and restore all addends. Reduce
the k addends by a balanced tree of private adders, add the root into
$`A_i`$ and reverse the tree. Distinct i use disjoint trees. Each level
has depth $`O(\log^2(k+2))`$, giving $`O(\log^3(k+2))`$ overall. The
chronological word

```math
 L^\dagger,\quad J,\quad L,\quad J^\dagger
```

subtracts the original sum and adds the displaced sum. Call this word
B. It adds $`g_i`$ to every $`A_i`$ with all addends returned, in depth
$`48d(k)+O(\log^3(k+2))`$.

Let W apply $`T_i^{A_i}`$ on each clock, restoring the exponents.
On a clock label z append an arbitrary high bit h, apply Z there,
add $`A_i`$ to the extended clock, apply Z there and actually reverse
the addition. For either h the resulting sign is
$`(-1)^{\lfloor(z+A_i)/q\rfloor}`$. Add $`A_i\bmod q`$ to z modulo q.
This is the [literal signed power](COHERENT_COUNTER_SOURCE.md#signed-clock-translates)
including every wrap, using disjoint private adders. At $`q=1`$ use
just the phase $`(-1)^{A_i}`$.

On a clock eigenvector W acts by a phase and leaves its key in place.
The chronological word

```math
 W^\dagger,\quad B,\quad W,\quad B^\dagger
```

therefore has phase

```math
 \zeta^{\sum_i\beta_i g_i}
   =\zeta^{\beta_1 j\sum_i e_i}
```

on every j and every key tuple. The old exponents cancel modulo Q and
are restored. Denote this operation by V. Its depth is at most
$`96d(k)+O(\log^3(k+2))`$. Each balanced sum has just k addends.
The p clock keys enter through the three edge matchings and the
parallel signed powers.

## 4. Eliminate the counter origin and run every row

Use the ordinary clock basis on the same counter C, with arbitrary
key c. Put $`m=|x\oplus v|`$. By the sign in the definition of
$`|\chi_c\rangle`$, the phase of V in Section 3 sends

```math
 |\chi_c\rangle\longmapsto|\chi_{c-\beta_1 m}\rangle .
```

Let R be the ordinary-numerator version of $`D_k`$ on C and the root
clock with an arbitrary k-bit output z. Use this chronological word.

```math
 R,\quad V,\quad R^\dagger,\quad V^\dagger .
```

The first XOR adds $`u=c\beta_1^{-1}\bmod Q`$ to z. The actual inverse
readout is also an XOR, now by $`u-m\bmod Q`$. The final inverse V
restores c. Thus on each joint clock eigenvector E' adds by XOR
the bit string

```math
 F=u\oplus ((u-m)\bmod Q).
```

For every c and every odd root key, $`F=0`$ if and only if $`m=0`$,
since $`0\le m\le p\lt Q`$. The displacement can depend on the keys.
This intermediate word can entangle the clocks with z. The zero
test is independent of the keys. The [operator check](#6-computational-basis-check)
below shows where the clocks factor out.
The bound for E' is $`194d(k)+O(\log^3(k+2))`$.

Apply the [exact displaced-indicator test](INDICATOR_PRECISION_AMPLIFICATION.md#exact-tests-of-supplied-returned-boolean-xors)
to this shift. In detail, use two arbitrary Q-bit banks $`Y_0,Y_1`$.
Operation $`A_0`$ adds $`e_z`$ into $`Y_0`$. Operation $`A_1`$ runs E', adds
the indicator of its current z into $`Y_1`$ and actually reverses E', so its net addition
is $`e_{z\oplus F}`$. Here $`e_z`$ denotes a standard basis vector.
These [small indicators](../../docs/DIRTY_SUM_COMPRESSION.md#6-indicator-and-complete-frame-consequences)
are the already proved exact k-bit construction. Let P toggle the
arbitrary row target by $`Y_0\cdot Y_1`$ over the binary field. This is a
single batch of cubic signs between target Hadamards, using
[private dirty masks](NORMALIZED_INDICATOR_TRANSFER.md#four-corners-of-a-convolution).
Run the four corners chronologically.

```math
 P,\quad A_0,\quad P,\quad A_1,\quad P,\quad A_0^\dagger,\quad
 P,\quad A_1^\dagger .
```

The old-bank contributions cancel. The only toggle is
$`e_z\cdot e_{z\oplus F}=[F=0]=[x=v]`$. Both banks, z, C, the signed
clocks and all private helpers return. The four visits to E' or its
actual inverse give the stated factor 776. The small indicators add
$`O(\log(k+2))`$ depth and $`2^{O(k)}`$ volume. At $`p=1`$ the row can
also be implemented directly by Cliffords.

This identity holds on a complete orthonormal basis of the arbitrary
clock inputs. Its final action is independent of every key and has
literal phase one, so it also holds on arbitrary superpositions and
joint states with external references.

Use separate clocks, counters, targets and helpers for all $`2^p`$ rows.
Their only shared wires are the original address bits x, which appear
only as CNOT controls in the joint shift E and its actual inverse.
Consequently all T bands can be aligned across rows. This gives the
literal zero-clean complete indicator on every bank input Y,

```math
 |x,Y,w\rangle\longmapsto |x,Y\oplus e_x,w\rangle ,
```

with common forward and actual-inverse bounds

```math
 \begin{aligned}
 T,G,w_{\rm dirty}&\le 2^{p+O(k^2)},\\
 D_T&=O\bigl(\sqrt{k}\log^4(k+2)\bigr)=o(\log p).
 \end{aligned}
```

The [finite replay](../../scripts/certificates/indicator_transfer/verify_signed_clock_alignment.py)
checks the alignment arithmetic and sector comparison. The all-size
conclusion uses the identities above.

## 5. Normalization and fixed-accuracy frames

Set $`\ell(a)=\log_2(a+2)`$ and
$`f(a)=\sqrt{\ell(a)}\log_2^4(\ell(a)+2)`$. Since $`k^2=o(p)`$,
the bounds of Section 4 admit a uniform majorant $`O(2^{2p})`$ in
all three volume measures. Apply
[shared-layer fusion](POLYNOMIAL_OVERHEAD_INDICATOR_FUSION.md#fixed-singly-exponential-source-overhead)
at zero source error with three balanced blocks. Each complete source
and its actual inverse serve an entire layer. In each volume measure
the three sources and all their visits cost $`O(2^{2\lceil p/3\rceil})`$.
The layer recurrence adds $`O(2^p)`$ gates and wires, including elementary
Cliffords. All added arithmetic is exact. Bounded arities use the
retained exact dirty indicator. This gives exact indicators with

```math
 T,G,w_{\rm dirty}=O(2^p),\qquad D_T=O(f(p)).
```

Use these indicators in the
[R91 allocation](PARALLEL_BILINEAR_WORD_QUERY.md#4-an-allocation-at-every-sufficient-dirty-width).
For an a-bit address, $`M=2^a`$ rows and s output bits, the direct
branch has $`s\ge M`$, so its indicator length satisfies $`M\le\sqrt{Ms}`$.
In the remaining branches the two indicator lengths H,J from (11)
are each $`O(\sqrt{Ms})`$. Indeed $`J\le\sqrt{Ms}`$, and if the rounded
budget t is below $`\sqrt{Ms}`$, then $`H\le t`$. Otherwise the remaining
branch has $`s\lt M`$, so $`J\gt\sqrt{Ms}/2`$ and $`H\le M/J\lt2\sqrt{M/s}`$.
The indicator counts and widths are linear in these lengths. Increase the
absolute indicator constant in (9) to include the full simultaneous
width. There are at most four indicator occurrences, outside the
traversals and output batches. The original selected bilinear word
and its inverse keep their bounds. Thus every sufficiently large
dirty allocation $`B\ge C_Q(a+2)`$ gives an exact zero-clean query
within B borrowed wires and with

```math
 \begin{aligned}
 T&=O(\sqrt{Ms}+Ms/B),\qquad G=O(Ms),\\
 D_T&=O(f(a)+Ms/B^2).
 \end{aligned}
```

This supplies the [exact R98 hypothesis](QUERY_DEPTH_FRAME_TRANSFER.md#1-a-precise-query-hypothesis-and-conditional-theorem)
with a nondecreasing depth majorant. Take $`L=6`$, $`N=2^n`$ and
$`b=\Theta(\sqrt N)`$ large enough for the real and complex thresholds.
The complete frame compiler has one clean input, $`O(\sqrt N)`$
T gates, $`O(N)`$ elementary Cliffords and

```math
 D_T=O\!\left(\frac{N}{b^2}+f(2n+10)+\log_2\log_2(n+4)\right)
     =O(f(n))=o(\log n).
```

The [exact Clifford resynthesis](CLIFFORD_COUNT_AT_SQUARE_ROOT_WIDTH.md#claim)
reduces the Clifford count to $`O(N/n)`$ on the same wires with identical
T-count and nonincreasing T-depth. All query steps here are exact, so
the frame approximation uses just the R98 error ledger.

These bounds apply to each prescribed real and phase-dressed complex
magnitude frame W. With $`J_1`$ inserting the one clean bit, the final
circuit U satisfies

```math
 \|U J_1-J_1(W\otimes I_b)\|_{\mathrm{op}}\le1/64 .
```

The norm covers all logical columns, literal phases, clean leakage
and arbitrary entangled dirty inputs, including return of the work.

## 6. Computational-basis check

The following calculation checks the connection between a completed
relative XOR, the aligned power and the equality test. The native
costs come from Sections 1–5, including the circuit for the relative
XOR.

Let A be an ordinary or signed cycle and B a signed cycle on a
separate register. For $`u\in\mathbb Z_Q`$ set

```math
 P_u(A,B)=\frac1Q\sum_{j=0}^{Q-1} A^j B^{-uj}.
```

This group average projects onto the fixed space of $`AB^{-u}`$,
so $`AP_u=B^uP_u`$. The projectors commute. Different u cannot
share a nonzero vector in their ranges. Indeed, for nonzero
$`d=u-v\bmod Q`$, some multiple of d equals q modulo Q because Q
is a power of two. A vector fixed by $`B^d`$ would be fixed by
$`B^q=-I`$. Similarly $`\sum_u B^{-uj}=0`$ for nonzero j by
translating u by a value that negates every summand. Hence
$`\sum_u P_u=I`$. For signed A, even u give zero by pairing j with
$`j+q`$. On the eigenvectors of Section 1 the surviving u is the
relative label. Thus

```math
 D_k=\sum_u P_u(A,B)\otimes X^{[u]},\qquad
 X^{[u]}|z\rangle=|z\oplus u\rangle .
```

In particular every computational entry is real and dyadic. Only
signed permutations enter the sum. This identity requires no physical
implementation of a Fourier transform or a free sum of unitaries.

For the tree, multiply the commuting edge projectors for one tuple
of ratios and call the product P. Along every path the edge
identities give $`T_i^{R_i}P=T_1P`$. Summing over all tuples
therefore gives the following form of the aligned power on the full
space, with identities on the other clocks understood.

```math
 V_m=\sum_{j=0}^{Q-1}|j\rangle\langle j|_C\otimes T_1^{jm}.
```

Let U increment C. Then $`V_m U V_m^\dagger=U T_1^m`$, including
the wrap at Q since $`T_1^Q=I`$. Consequently
$`V_m P_u(U,T_1)V_m^\dagger=P_{u-m}(U,T_1)`$.
The comparison of Section 4 is

```math
 E'=V_m^\dagger R^\dagger V_m R
   =\sum_u P_u(U,T_1)\otimes X^{[u\oplus((u-m)\bmod Q)]}.
```

In the four corners every term with a fixed u toggles the same
equality bit and returns z and both banks. Summing the projectors
then leaves identity on both clocks, even with a reference. The
[integer replay](../../scripts/certificates/indicator_transfer/verify_clock_projectors.py)
checks the projector identities, a two-edge path and all comparison
columns for $`Q=2,4,8`$.

## 7. Independent arithmetic bound for the clocks

Both final depth bounds survive a slower implementation of the
intermediate tables. Here is a check using only the
[binary counter tree](../../docs/PARALLEL_DIRTY_LOOKUP.md#6-a-polylogarithmic-depth-indicator-using-dirty-counters)
and a direct schedule for the
[reduced Remaud–Vandaele adder](../../docs/PARALLEL_DIRTY_LOOKUP.md#exact-modular-adders).
It avoids using optimized ladder depths or pipelined sum compression
in the new raw indicator.

Write a,b for the original m-bit addends in A,B, and c for the carries
with $`c_0=0`$. The following word adds A into B modulo $`2^m`$.

1. XOR $`A_i`$ into $`B_i`$ for positive i. In descending order
   XOR $`A_{i-1}`$ into $`A_i`$ for $`i\ge2`$.
2. In ascending order from i=0 to $`m-2`$ perform
   $`A_{i+1}\gets A_{i+1}\oplus A_iB_i`$.
3. Repeat the first B update. Complement $`B_i`$ for
   $`1\le i\le m-2`$, apply the inverse of step 2 with the current
   controls, then undo the complements.
4. Reverse the descending A updates and XOR every $`A_i`$ into $`B_i`$.

After step 2, $`A_i=a_i\oplus c_i`$. The first edge uses
$`c_1=a_0 b_0`$, and the later edges use
$`c_{i+1}=a_i\oplus(a_i\oplus c_i)(a_i\oplus b_i)`$.
After the second B update $`B_i=b_i\oplus c_i`$ for every i.
On the interior edges,

```math
 (a_i\oplus c_i)(1\oplus b_i\oplus c_i)
 =(a_i\oplus c_i)(a_i\oplus b_i).
```

Thus the descending nonlinear gates restore exactly the former A
differences. The bottom edge has unchanged controls. Step 4 returns A
and finishes the sum. At one bit only the final CNOT is needed.

First use the serial word with linear T-depth in the binary counter
tree, including its [two-addition increments](../../docs/PARALLEL_DIRTY_LOOKUP.md#a-read-only-controlled-increment-using-two-additions).
A t-input table needs only $`O(\log(t+2))`$ stages of additions on
$`O(\log(t+2))`$ bits, plus cyclic routing and the output echo. This
gives $`O(\log^2(t+2))`$ depth and $`2^{O(t)}`$ volume for a Boolean
table, retaining read-only shared controls.

Now accelerate step 2 on m-bit **private** operands. Split the
A sequence at an edge after index h. Run the left and right internal
ladders in parallel. For every $`j\gt h`$ in the right part, XOR

```math
 A_h\prod_{i=h}^{j-1} B_i
```

into $`A_j`$ in one parallel table batch. This is the missing term
from the left part by expansion of the ascending recurrence. The
controls remain fixed throughout that batch. Halve recursively and
use actual adjoints for the descending ladder. The serial counter
tables just proved give $`O(\log^3(m+2))`$ depth and $`2^{O(m)}`$
volume for the private adder. There is no call from the serial
adder back to the accelerated one.

For the functional addition in each window, use the same balanced
split as in [virtual addition](VIRTUAL_FUNCTION_ARITHMETIC.md#3-functional-addition-into-an-arbitrary-register).
Implement each carry increment by two private additions with the
low helper bit toggled by the carry table, as in Section 3. This
costs $`O(\log^4(k+2))`$ depth across all split levels. Section 3's
sum trees also cost $`O(\log^4(k+2))`$ with this adder. Short probes
and path tables now cost $`O(\log^2(k+2))`$ depth, and ternary
routing costs $`O(K\log^2(K+2))`$. These changes fit both the direct
bound and the [recursive depth recurrence](SHIFTED_KEY_ROUTING.md#4-the-decreasing-recursion).
This substitution concerns only the raw indicator. The later word
allocation, frame transfer and Clifford counts use their original
proofs.

The [ladder replay](../../scripts/certificates/indicator_transfer/verify_clock_ladders.py)
checks both directions of the split schedule, its controls and its
sum against integer addition.
