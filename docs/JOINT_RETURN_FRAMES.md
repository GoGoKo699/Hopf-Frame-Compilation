# Sublogarithmic frame depth without initialized helpers

[Theorem 2](../manuscript/PUBLICATION_SCOPE.md#theorem-2) · [Exact borrowed return](ZERO_CLEAN_FRAMES.md) · [Finite checks](../tests/test_joint_return_frames.py)

## Fixed-precision corollary

Fix an integer $`L\ge6`$ and put $`\delta=2^{-L}`$, $`N=2^n`$.
For every prescribed real or phase-dressed complex magnitude frame
$`W`$ on $`n\ge1`$ qubits, a measurement-free Clifford+T circuit
$`\widehat W`$ uses **zero initialized helpers** and achieves

```math
\begin{aligned}
\|\widehat W-W\otimes I_b\|_{\rm op}&\lt\delta,\\
T,\ b&=O_L(\sqrt N),\\
G+T&=O_L(N/n),\\
D_T&=O_L(d(n)).
\end{aligned}
```

Here $`b`$ counts borrowed qubits, $`G`$ counts elementary Cliffords and
$`d(n)=2^{C\sqrt{\log_2\log_2(n+4)}}`$ for a sufficiently large absolute
$`C`$. The error covers every column, literal phases and arbitrary joint
inputs with a reference. It allows a small error in returning the work.
The [determinant threshold](ZERO_CLEAN_FRAMES.md) assumes the stronger
identity $`\widehat W=U\otimes I_b`$ exactly. This proof gives no uniform
bound as $`L`$ grows.

A high tree layer acts only when its trailing data bits are zero.
We use those bits as a clock and a temporary helper. The main issue is
to undo the action on **every other** suffix, since all of them can occur
in the same input. Matrix products below act from right to left.

## 1. Using an uninitialized bit

Let $`J`$ insert zero on a bit $`h`$. Suppose a unitary $`U`$ satisfies
$`\|UJ-JV\|\le\nu`$, with all borrowed identities included in $`V`$.
For a unitary $`S`$ equal to identity off that sector, write
$`S-I=J(S_0-I)J^\dagger`$. Then

```math
\begin{aligned}
USU^\dagger-I&=(UJ)(S_0-I)(UJ)^\dagger,\\
\|USU^\dagger-\bar V S\bar V^\dagger\|&\le4\nu,
\qquad \bar VJ=JV .
\end{aligned}
```

Replace the two isometries in turn and use $`\|S_0-I\|\le2`$.
Any unitary completion $`\bar V`$ works. We use the actual adjoint of
$`U`$, so the bound holds on the full space even if $`U`$ leaks out of
the zero sector. It requires no controlled version of $`U`$.

## 2. Compiling many real layers at once

With $`m`$ levels left, the first $`p=n-m`$ data bits select the
remaining subtree. Set $`c=\lceil\log_2(m+1)\rceil`$ and $`t=m-c-1`$.
If $`t\le0`$, go to Section 3. Otherwise use the last $`c+1`$ **data**
bits as a clock and $`h`$. The next $`t`$ [addressed layers](HOPF_INTERFACE.md#4-complete-addressed-depth-operator)
are identity outside the all-zero suffix. On it they are
$`G_1,\ldots,G_t`$ in time order on $`p+t`$ bits. In particular,
$`G_j`$ still tests the last $`t-j`$ of these bits for zero and uses
all the prescribed prefix angles, even at singular nodes.

**Clock shift.** Choose an affine permutation $`A`$ with a cycle of
$`M=2^c-1\ge m`$ words starting at zero and one fixed word.
Multiplication by a primitive element of $`\mathbb F_{2^c}`$ cycles
the nonzero words. Conjugate by XOR with a nonzero word. This gives
a Clifford permutation and can be found by finite search.

Borrow a separate $`c`$-bit word $`w`$. Let $`F`$ swap the clock with
$`w`$ on $`h=0`$. Then $`S=F A_w F A_w^\dagger`$ applies
$`A\otimes A^\dagger`$ on that sector and identity elsewhere.
The inverse shift on $`w`$ will cancel. The swaps take $`O(c)`$ T gates
at constant T-depth. Surround a batch of shared-control Toffolis by
CNOTs, and convert the Toffolis to controlled-controlled Z by Hadamards.
For control $`u`$ and pairs $`v,z`$ use

```math
\begin{aligned}
4uvz={}&u+v+z-(u\oplus v)-(u\oplus z)\\
       &-(v\oplus z)+(u\oplus v\oplus z).
\end{aligned}
```

For each parity type, the forms across pairs are independent except
for repeated $`u`$, whose phases combine. A reversible linear basis
change, one parallel phase layer and the inverse suffice for each type.

**Two prescribed frames.** Index the cycle by $`j=0,\ldots,M-1`$.
On all bits except $`h`$ order the clock first, then the $`p`$ prefix
bits and the $`t`$ remaining bits. Zero the first $`c+p`$ levels.
For clock position $`j`$ use the following conditional subtrees.

```math
\begin{aligned}
V_j&=G_{\min(j,t)}\cdots G_1,\\
R_j&=\begin{cases}
G_j^{1/2}&1\le j\le t,\\
I&\text{otherwise}.
\end{cases}
\end{aligned}
```

Use $`V_0=I`$ and both identities at the fixed word. The square root
halves each prescribed angle of that layer. Unused layers have zero
angles. Thus $`V,R`$ really are complete real frames on $`n-1`$ bits.

Let $`D`$ negate a basis vector precisely when $`h=0`$, $`1\le j\le t`$
and data bit $`p+j`$ is one (one-based, in the original order).
An exact XOR of this Boolean predicate into a borrowed bit, followed
by Z, the same XOR and Z again, gives the sign for either initial bit.

**Cancellation.** On $`h=0`$ let $`C_0=VSV^\dagger S^\dagger`$.
The inverse shifts on $`w`$ cancel since the ideal frames ignore it.
The block at position $`j`$ is $`V_j V_{j-1}^\dagger`$ with cyclic
predecessor. This is $`V_t^\dagger`$ at zero, $`G_j`$ for
$`1\le j\le t`$ and identity elsewhere. At those nonzero active
positions the sign on the target reverses the rotation, so
$`RDR^\dagger D`$ gives $`G_j`$. At zero it gives identity.
Extend $`C_0`$ by identity on $`h=1`$. Both products are identity there
and at the fixed word. Consequently,

```math
 C_0^\dagger RDR^\dagger D
```

acts as $`G_t\cdots G_1`$ on the all-zero suffix and as identity
everywhere else. Use the [one-helper transfer](../research/depth/QUERY_DEPTH_FRAME_TRANSFER.md#1-a-precise-query-hypothesis-and-conditional-theorem)
at precision $`L+6`$ for each conjugation, with $`h`$ itself as helper.
Section 1 bounds the total error by $`8\nu`$ for $`\nu=\delta/64`$.

## 3. Finishing the real frame

Start at $`m=n`$. Replace $`m`$ by $`c+1`$ after each application of
Section 2, at most twice. The remaining height is
$`O(\log\log(n+4))`$. Process these layers in order for all prefixes.

With $`j`$ trailing bits, approximate each angle modulo a turn to
within one grid spacing using $`k=L+j+6`$ binary digits of a turn.
For each digit let $`f`$ be its Boolean table on the prefix. To flip
the target when $`f=1`$ and the suffix is zero, XOR $`f`$ into a
borrowed bit, flip the target if that bit is one and the suffix is
zero, then repeat both operations. The unknown bit cancels.
Both operations are exact Boolean queries.

Write $`X_*`$ for this selected flip and $`R(\alpha)=e^{-i\alpha Y}`$
for the desired digit rotation. Use

```math
 X_* U^\dagger X_* U,\qquad U\simeq R(\alpha/2).
```

The disabled block is exactly identity. On the enabled block X reverses
the rotation. Any common synthesis phase cancels against the actual
inverse. Use tolerance $`2^{-L-j}/(32k)`$ for the half rotation up to
phase. [Solovay–Kitaev synthesis](https://arxiv.org/abs/quant-ph/0505030)
over the inverse-closed Clifford+T set costs $`\mathrm{poly}(k)`$ gates.
Rounding takes the maximum over disjoint pairs in a layer. Telescoping
over layers and both earlier steps bounds the real-frame error by

```math
\begin{aligned}
&16\nu+\sum_{j\ge0}
  \left(2\pi\,2^{-L-j-6}+2^{-L-j}/16\right)\\
&\qquad=(3/8+\pi/16)\delta .
\end{aligned}
```

## 4. Adding arbitrary leaf phases

Borrow a $`q=L+6`$ bit word $`y`$ and put $`H=2^q`$,
$`\zeta=e^{2\pi i/H}`$. Round the phase on leaf $`x`$ to
$`\zeta^{k(x)}`$ within one grid spacing. Let $`S`$ add $`k(x)`$ to
$`y`$ modulo $`H`$. Process bits from most to least significant,
numbered from zero at the low end. Into bit $`a`$ XOR bit $`a`$ of
$`k(x)+(y\bmod 2^a)`$. Each lookup sees the original low bits.

With $`P|y\rangle=\zeta^y|y\rangle`$, including wraparound,

```math
 PSP^\dagger S^\dagger |x,y\rangle
 =\zeta^{k(x)}|x,y\rangle .
```

This holds on every borrowed value. Synthesize the $`q`$ one-qubit
factors of $`P`$ up to scalar to accuracy $`\nu/q`$ each. The actual
inverse cancels the scalar. The diagonal error is at most
$`2\pi/H+2\nu`$. The full error is therefore at most
$`(13+3\pi)\delta/32\lt\delta`$. The implemented commutator may
still act slightly on the borrowed word. Exact factorization would
require each leaf block to be exactly scalar on that word.

## 5. Simultaneous resources

Use the [exact lookup bound](../manuscript/PUBLICATION_SCOPE.md#theorem-3)
on each $`r`$-bit address at borrowed width $`K2^{r/2}`$, rounded up.
Choose $`K`$ large enough to cover the linear minimum for every $`r`$.
The full signs have $`r=n`$ and the phase additions have $`r=n+a`$.
Each costs $`O_L(\sqrt N)`$ T gates, $`O_L(N)`$ Cliffords and
$`O_L(d(n))`$ T layers. There are only $`O_L(1)`$ such queries
and one-helper frame calls, including inverses. For the latter take
$`\Theta_L(\sqrt N)`$ borrowed wires, at least $`17(L+n+12)`$.

Each terminal digit uses addresses of lengths $`n-j-1`$ and $`j+1`$.
Its T-count and borrowed width are bounded by

```math
 O\left(\sqrt{N/2^j}+2^{j/2}+\mathrm{poly}(k)\right).
```

The $`k`$ digits per layer cost $`O_L(\sqrt N)`$ T gates in total,
since $`\sum_{j\ge0}(L+j+6)2^{-j/2}`$ converges and the suffix
length is only $`O(\log\log(n+4))`$. The same sum with $`2^{-j}`$
gives $`O_L(N)`$ raw Cliffords. The extra polynomial in
$`\log\log(n+4)`$ multiplying $`d(n)`$ is absorbed by increasing
its absolute exponent constant. Use disjoint registers for concurrent
work and reuse them between steps under the full-space error bound.

Finally [exact Clifford resynthesis](../research/depth/CLIFFORD_COUNT_AT_SQUARE_ROOT_WIDTH.md#claim)
at width $`\Theta_L(\sqrt N)`$ gives the stated total gate count,
preserving literal phase, T-count and width without increasing T-depth.
All rounding can use certified approximations with slack inside one
grid spacing. Classical preprocessing need only terminate.
