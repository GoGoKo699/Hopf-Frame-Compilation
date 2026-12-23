# Complete Hopf frames without initialized helpers

[Frame definition](HOPF_INTERFACE.md#4-complete-addressed-depth-operator) · [Main theorem](../manuscript/PUBLICATION_SCOPE.md#theorem-2) · [Finite checks](../tests/test_zero_clean_frames.py)

<a id="fixed-accuracy-corollary"></a>

## How many borrowed qubits can compensate for a missing clean qubit?

At error $`1/64`$ every phase-dressed frame on eight qubits can be
compiled on its logical wires alone. At seven qubits one borrowed wire
suffices, at six it takes two, and at five it takes three. Below five
even unlimited borrowing cannot guarantee this error. The obstruction
is the determinant of the logical unitary when all borrowed wires must
return exactly.

### Theorem

Fix the number of logical qubits $`n\ge1`$, the borrowed budget
$`B\ge0`$ and the precision $`L\ge6`$, all integers. Put $`N=2^n`$
and $`\eta=2^{-L}`$. All logarithms are base two.
With no initialized helpers, every phase-dressed complex magnitude frame
$`F`$ admits a measurement-free Clifford+T circuit satisfying

```math
V=U\otimes I_b,\quad b\le B,\qquad \|U-F\|_{\rm op}\lt\eta
```

**if and only if**

```math
 n+\min\{B,3\}\ge L+2 .
```

The sufficient direction also covers every real frame, including all
prescribed continuations at singular parameters. The obstruction uses
a common phase and makes no necessity claim for the real family alone.
The tensor identity is exact on all inputs, including those entangled
with references. The error compares literal phases.

Put $`q=n+B`$, $`W=\min\{q,\sqrt{NL}\}`$ and
$`d(n)=2^{C\sqrt{\log\log(n+4)}}`$ for sufficiently large absolute
$`C`$. Throughout the feasible range one circuit achieves

```math
\begin{aligned}
 T&=O(NL/W),\\
 S&=O(NL/\log(W+2)),\\
 D_T&=O\bigl(NL/q^2+n(L+\log(n+2)+d(n))\bigr).
\end{aligned}
```

Here $`T`$ counts T and inverse T, $`S`$ also counts H, S and CNOT,
and $`D_T`$ counts native T layers. Both counts are worst-case optimal
in each family. Depth is optimal at order $`NL/q^2`$ whenever that term
dominates the other summand, including $`B=0`$. The construction takes
$`O(NL)`$ input bits and $`N\,\mathrm{poly}(n)`$ classical bit operations
under the sampling guarantee in Section 3.

The price is a sequential pass over the levels. At fixed accuracy and
square-root width, [sublogarithmic depth](JOINT_RETURN_FRAMES.md) also
uses zero initialized helpers if the joint error can include borrowed
return. That proof is independent of the exact factorization here.

## 1. Two ingredients that act on arbitrary inputs

We use two operations from [The Cost of Initialization in Quantum State Preparation](https://github.com/GoGoKo699/Borrowed-Qubit-State-Preparation/tree/2ce466285f4e5f46c69b4c006c77a3fa5997fba4).
Both act on an arbitrary target and restore every borrowed wire.
Neither uses the initial zeros of a state preparation problem.

**Scalar XOR.** An exact query adds a Boolean function of $`r`$ address
bits to a target bit with phase one. The [one-spare construction](https://github.com/GoGoKo699/Borrowed-Qubit-State-Preparation/blob/2ce466285f4e5f46c69b4c006c77a3fa5997fba4/paper/08-counts.md#87-exact-lookup-with-one-borrowed-bit)
can change the address internally. Each call finishes before any affected
bit is reused.

**Rotation table.** Write $`R_P(t)=e^{-itP}`$ for $`P=Y,Z`$.
Supply argument $`2t`$ in the [companion paper's convention](https://github.com/GoGoKo699/Borrowed-Qubit-State-Preparation/blob/2ce466285f4e5f46c69b4c006c77a3fa5997fba4/paper/11-rotations.md).
At precision parameter $`k\ge6`$ its §§11.1–11.2 select a word of
$`O(k)`$ letters per row. Each position needs at most eight scalar XORs
and constant local work. A row prescribed to be identity can use the
empty word. For wide registers §§11.3–11.7 instead synthesize a word
$`A_x`$ for the half angle and realize $`A_x X A_x^\dagger X`$ on row
$`x`$. Translating the eight key bits through all their values removes
their initialization. In either case the implemented operator is a direct
sum tensored with identity on the work. The maximum row error is at most
$`2^{-k-16}`$, including numerical evaluation.

## 2. Preserve every column of the real frame

Level $`p`$ has a prefix $`x`$ of length $`p`$, a target and a suffix
$`z`$ of length $`s=n-p-1`$. It must apply $`R_Y(\theta_x)`$ if and
only if the suffix is zero. The supplied angle for each row is used
even if that row has zero weight in the state column.

**Interior levels.** For $`p,s\ge1`$, put $`Q_x=R_Y(\theta_x/2)`$ and
let $`C_z`$ be the scalar XOR into the target for $`[z=0^s]`$. Since
$`XYX=-Y`$, in matrix order

```math
Q_x C_z Q_x^\dagger C_z =
\begin{cases}
R_Y(\theta_x) & z=0^s,\\
I & z\ne 0^s .
\end{cases}
```

Use a table $`\widetilde Q`$ accurate to $`\delta_s`$ and its actual
adjoint. The active error is at most $`2\delta_s`$ by telescoping.
On every inactive sector the two words cancel exactly, even if the
approximant rotates about a different axis. A prefix query can borrow
one suffix bit. A suffix query can borrow one prefix bit. The restored
bits may be entangled with each other, the target and a reference.

**Root.** With no prefix to lend, write $`z=hz'`$ and let the XOR test
only $`z'=0`$, using $`h`$ as its spare. Address the half-angle table by
$`h`$. Use scalar letters at this root, with the desired word on
$`h=0`$ and the exact empty word on
$`h=1`$. The one-bit letter predicates are affine and need no helper.
On $`h=1`$ even a firing XOR is canceled by its second visit.

**Final level.** With no suffix to lend, split off the last prefix bit
$`h`$. For the angles $`t_0,t_1`$ at each shorter prefix, set
$`\sigma=(t_0+t_1)/2`$ and $`\Delta=(t_0-t_1)/2`$. In chronological order
use the [split of §10.4](https://github.com/GoGoKo699/Borrowed-Qubit-State-Preparation/blob/2ce466285f4e5f46c69b4c006c77a3fa5997fba4/paper/10-precision.md#keeping-one-helper-free),

```math
 R_P(\sigma),\quad {\rm CNOT}_{h,t},\quad
 R_P(\Delta),\quad {\rm CNOT}_{h,t} .
```

Here $`t`$ denotes the target wire. For either axis $`XPX=-P`$, so the
net angle is $`\sigma+(-1)^h\Delta=t_h`$. Both tables can borrow $`h`$
and restore it before the next CNOT. The two errors total at most
$`2\delta_0`$. Composing the levels from root to leaves gives the
prescribed real operator to within $`2\sum_s\delta_s`$.

## 3. Charge the common phase

**Finite input.** Measure angles in turns modulo one. For suffix length
$`s`$ set $`k_s=L+2\lceil\log(s+1)\rceil`$. Supply each magnitude angle
with $`k_s+9`$ fractional bits and each leaf phase with $`L+9`$ bits,
within one last unit in circular distance. A rotation changes in operator
norm by at most the change of its angle in radians. At each level the
error is a maximum over rows. The phase diagonal costs one more maximum.
Thus the cost of replacing the input by the supplied dyadics is at most

```math
 2\pi\,\eta\,2^{-9}\left(1+\sum_{j=1}^\infty j^{-2}\right)
 \lt 6\pi\,\eta/512 .
```

There are $`N/2^{s+1}`$ samples at each level and at most $`N`$ leaf
phases, hence $`O(NL)`$ bits in total.

**A finer phase grid.** Put $`h=\min\{B,3\}`$ and let $`t_j`$ denote
the sampled phases in turns. Round $`2^h\sum_j t_j`$ to a nearest integer
$`m`$ by exact dyadic arithmetic, breaking ties either way. Subtract
$`m/2^h`$ from the first leaf. The new mean has magnitude at most
$`1/(2^{h+1}N)`$ turns. Section 4 restores the subtracted phase exactly.
Only for that restoration may one reduce $`m`$ modulo $`2^h`$.

Let $`\mu_x`$ be the mean **in radians** of the adjusted leaf phases
below prefix $`x`$. At each level apply a prefix table with no suffix test,

```math
 R_Z\bigl((\mu_{x1}-\mu_{x0})/2\bigr).
```

The phase on child $`j`$ is $`\mu_{xj}-\mu_x`$. The sum down a path
is the desired adjusted leaf angle minus the common mean. Omitting this
mean costs at most $`\pi/(2^h N)`$. Form the means before any periodic
reduction. Use a local word at the empty prefix, a suffix spare at
interior levels and the split of Section 2 at the last level.

**Total error.** Use Section 1 with $`k=k_s`$ so each table error is
at most $`\delta_s=\eta/(64(s+1)^2)`$. There are at most two visits
per level for the real factor and two for the diagonal. Telescope the
full products, allowing noncommuting errors. For $`n+h\ge L+2`$,

```math
\begin{aligned}
\|U-F\|_{\rm op}
&\le 4\sum_s\delta_s+\frac{\pi}{2^h N}+\frac{6\pi\eta}{512}\\
&\lt \eta\left(\frac18+\frac\pi4+\frac{6\pi}{512}\right)\lt\eta.
\end{aligned}
```

<a id="4-why-seven-qubits-do-not-suffice-uniformly"></a>

## 4. Why three borrowed wires are enough for the phase

**Construction.** After the rotation tables apply $`\zeta_h^f`$ for
$`\zeta_h=e^{2\pi i/2^h}`$ and $`f=[x=0^n]`$ exactly $`m\bmod 2^h`$ times.
Complement the logical controls to turn $`f`$ into a conjunction.
For $`h=0`$ there is nothing to apply. For $`h=1`$ use H on one
conjunct, an X on that bit controlled by all the others, then H again.
The controlled X has one spare.

For $`h=2,3`$ XOR $`f`$ into one unknown bit $`d`$, using another as a
spare. Apply S or T respectively, undo the XOR and apply the inverse
phase gate to $`d`$. The phase acquired is

```math
 \zeta_h^{(d\oplus f)-d}=\zeta_h^f\,\zeta_{h-1}^{-df}.
```

Recurse on the conjunction $`df`$ using the remaining $`h-1`$ borrowed
wires. This cancels exactly the unwanted factor. Undo the complements.
The basis identity, including all phases, implies the operator identity
even on a superposition of borrowed values.

**Necessity.** For $`n\ge4`$ every native generator has determinant
one on $`n+b`$ wires. The single-qubit determinant is an eighth root
raised to $`2^{n+b-1}`$, and the CNOT determinant is a sign raised to
$`2^{n+b-2}`$. Thus $`(\det U)^{2^b}=1`$. Even at smaller widths
$`\det V`$ is an eighth root, so $`\det U`$ always has power-of-two
order. The entries of $`U`$ come from the circuit since $`V=U\otimes I_b`$,
hence $`\det U\in\mathbb Q(e^{i\pi/4})`$, a field of degree four.
A primitive $`2^j`$-th root for $`j\ge1`$ has degree $`2^{j-1}`$,
by Eisenstein at two after translating $`X^{2^{j-1}}+1`$ by one.
Consequently the order is at most eight, however many wires one borrows.

Take $`g=h`$ for $`n\ge4`$ and $`g=3`$ otherwise. All allowed logical
determinants are $`2^g`$-th roots of unity. Set all magnitude angles to
zero and take the legal target $`F=e^{i\pi/(N2^g)}I_N`$. Its determinant
lies halfway between neighboring grid points. The principal eigenangles
of $`F^\dagger U`$ sum to an odd multiple of $`\pi/2^g`$, so at least
one has magnitude at least $`\pi/(N2^g)`$. If the stated condition
fails then $`n+g\le L+1`$, also for $`n\lt 4`$. Strict concavity gives

```math
 \|U-F\|_{\rm op}\ge 2\sin\!\left(\frac{\pi}{2N2^g}\right)
 \gt 2^{1-n-g}\ge\eta .
```

**Exact error floor.** More generally, for $`n\ge4`$ let $`\Delta`$ be
the angular distance of $`\det F`$ to the nearest $`2^h`$-th root of
unity. Over all allowed finite circuits, without a gate cap,

```math
 \inf_U \|U-F\|_{\rm op}=2\sin\bigl(\Delta/(2N)\bigr).
```

The eigenangle argument gives the lower bound. For the reverse inequality
use successively finer samples and scalar words in Sections 1–3. Each
real layer has determinant one. Thus the omitted mean for a sampled frame
has absolute value equal to its determinant distance in radians divided by
$`N`$. Section 4 restores the chosen grid phase exactly. The sample and
word errors tend to zero and the distance to the grid is continuous,
including at ties. The infimum need not be attained. In particular it
is zero for real frames.

## 5. Sum the costs at the actual query widths

Let $`r`$ be the address length of a rotation table and $`M=2^r`$.
Each arity occurs a bounded number of times. The endpoint splits change
it by at most one. For a table take $`k=k_s=O(L+\log(n-r+2))`$.
The suffix XORs occur twice per suffix length. The phase correction
adds constantly many XORs with at most $`n+2`$ controls. Count these
Boolean queries with $`k=1`$ in the cost sums.

**Narrow registers.** For $`B\lt C_0(n+2)`$ use the logical spares in
Section 2 and the designated phase spares in Section 4. By the
[one-spare bounds](https://github.com/GoGoKo699/Borrowed-Qubit-State-Preparation/blob/2ce466285f4e5f46c69b4c006c77a3fa5997fba4/paper/08-counts.md#87-exact-lookup-with-one-borrowed-bit),
the costs including the $`O(k)`$ letters are

```math
 T_r=O(Mk/(r+1)),\quad S_r=O(Mk/\log(r+2)),\quad
 D_r=O(Mk/(r+1)^2).
```

Use direct local gates for bounded arity. Here $`W=\Theta(n)`$.

**Wide registers.** For $`B\ge C_0(n+2)`$, feasibility gives
$`L\le n+1`$ and $`k=O(n)`$. Thus the [allocation in §§12.1–12.4](https://github.com/GoGoKo699/Borrowed-Qubit-State-Preparation/blob/2ce466285f4e5f46c69b4c006c77a3fa5997fba4/paper/12-word-lookup.md#124-fitting-the-rotation-words-at-every-width)
works with a sufficiently large absolute $`C_0`$. Give half the bank to
queries. Use chunk capacity $`k`$, hence a constant number of chunks.
A mask query has $`r+O(1)`$ address bits including the lanes and
$`\Theta(k)`$ target bits including padding. The remaining bank covers
the core, key, spare and padding. For the suffix and phase XORs use
banked scalar queries, keeping live controls and targets outside the
pool. With $`W_r=\min\{B,\sqrt{Mk}\}`$ the resulting bounds are

```math
\begin{aligned}
 T_r&=O(k+\sqrt{Mk}+Mk/B),\\
 S_r&=O(k+Mk/\log(W_r+2)),\\
 D_r&=O(k+d(n)+Mk/B^2).
\end{aligned}
```

The scalar root words also fit these bounds. For $`r\ge n/2`$ the
arity-dependent denominators in both cases are comparable to their
values at full width. In particular $`\log(W_r+2)=\Theta(\log(W+2))`$
in the wide case. Sum from the deepest level using
$`\sum_{j\ge0}2^{-j/2}(1+\log(j+2))\lt \infty`$. For $`r\lt n/2`$ the
exponential numerators save more than any polynomial loss. The additive
terms sum to $`O(n(L+\log(n+2)+d(n)))`$, absorbed by both count bounds.
This gives the three stated estimates on the same circuit.

### Deterministic compilation

Supply $`B`$ capped at $`\lceil\sqrt{NL}\rceil`$, which preserves
$`h,W`$ and the depth order. Compute all means in turns with $`O(n)`$-bit
dyadics. For each table use the [shared synthesis net of §12.6](https://github.com/GoGoKo699/Borrowed-Qubit-State-Preparation/blob/2ce466285f4e5f46c69b4c006c77a3fa5997fba4/paper/12-word-lookup.md#126-deterministic-synthesis-time)
with budget $`2^n`$ for constructing the net, even at short addresses.
Since $`k_s=O(n)`$, boundedly many refinements give $`O(k_s)`$ letters
per row in polynomial time after this preparation. Apply the actual
layout search and native scheduling of §§8.10 and 12.5 separately to
each arity. For $`B\ge4(n+2)`$ try the full capacity and descending bank
sizes. If it fails use the scalar method, in which case $`B=O(n)`$.
The search and scheduling cost $`2^r\,\mathrm{poly}(n)`$ per table,
including the actual adjoints. The total is $`N\,\mathrm{poly}(n)`$
bit operations, charging addresses, operands and output. This is an
algorithmic bound for the layerwise proof.

## 6. Matching lower bounds for each family

One packing works for both charts. Use $`\pi/4`$ up to the last level
and zero leaf phases. Independently choose each final angle from

```math
 \{16\eta j:0\le j\lt 2^{L-4}\}.
```

All angles lie in $`[0,1)`$ radians. For $`m=N/2`$ and alphabet size
$`a=2^{L-4}`$, greedily delete balls of Hamming radius
$`\lceil m/4\rceil-1`$. Each ball has at most $`2^m a^{m/4}`$ words,
so at least $`2^{m(3(L-4)/4-1)}\ge2^{NL/24}`$ words are selected.
The first-column overlap is an average of cosines of the angle differences.
It lies between zero and $`1-(1-\cos(16\eta))/4`$. Thus the trace
distance is at least $`\sin(8\eta)/\sqrt2>2\eta`$. One output density
matrix on the all-zero input, even after discarding work, covers at most
one word. This also proves the $`\Omega(NL)`$ worst-case description bound.

Apply the [Pauli records of §8.9](https://github.com/GoGoKo699/Borrowed-Qubit-State-Preparation/blob/2ce466285f4e5f46c69b4c006c77a3fa5997fba4/paper/08-counts.md#89-a-common-hard-target-across-budgets)
to that input. Moving Cliffords to the end, record the signed rotation
Paulis and the inverse images of the $`2n`$ output generators. This costs
$`O(q(T+2n))`$ bits. At unrestricted width, pairwise commutation, the
kernel of the X masks and the phases of its basis products cost
$`O((T+2n)^2)`$ bits. An elementary word costs
$`O((S+1)\log(2+\min\{q,n+2S\}))`$ bits after relabeling helpers by first use.

For $`q\le\sqrt{NL}`$ use the width bounds, and for all larger widths
use the two width-independent records, taking $`S\le NL`$ without loss
in counting short words. With sufficiently small absolute constants,
each count below its claimed order gives a record shorter than $`NL/48`$ bits for
large $`n`$. A union over both counts, the at most $`\sqrt{NL}`$
narrow widths and one unrestricted class leaves a common hard frame
at each precision for **all** feasible budgets. Finally $`T\le qD_T`$
gives the matching depth range. At square-root width and fixed accuracy
the [optimal depth](OPEN_PROBLEM.md) remains open.
