# Complete Hopf frames without initialized helpers

[Frame definition](HOPF_INTERFACE.md#4-complete-addressed-depth-operator) · [Main theorem](../manuscript/PUBLICATION_SCOPE.md#theorem-2) · [Finite checks](../tests/test_zero_clean_frames.py)

## Fixed-accuracy corollary

How much workspace is needed to attain both optimal gate counts if every
logical input is arbitrary? A layerwise construction works even on the
logical wires alone. It gives up the shallow schedule of Theorem 2.

Let $`n\ge8`$, $`N=2^n`$ and let $`B\ge0`$ be any integer budget of borrowed
qubits. Write $`q=n+B`$, $`W=\min\{q,\sqrt N\}`$ and use base-two logarithms.
Let $`F`$ be any prescribed real frame or phase-dressed complex magnitude
frame, including the continuations and leaf phases at singular parameters.
There is a measurement-free Clifford+T circuit with **zero initialized
ancillas** and $`b\le B`$ such that

```math
V=U\otimes I_b,\qquad \|U-F\|_{\rm op}\lt 1/64 .
```

This is an exact tensor factorization of the implemented circuit.
Approximation occurs only in the logical unitary. The estimate includes
literal phase and holds with any reference. In particular, the adjoint
has the same guarantee for the inverse. On this same circuit,

```math
\begin{aligned}
T&=O(N/W),\\
S&=O\bigl(N/\log(W+2)\bigr),\\
D_T&=O\bigl(N/W^2+n\log(n+2)\,d(n)\bigr),\\
d(n)&=2^{C\sqrt{\log\log(n+4)}} .
\end{aligned}
```

Here $`C`$ is a sufficiently large absolute constant, $`T`$ counts T and
inverse T, and $`S`$ adds all elementary H, S and CNOT gates. Native T
layers act on distinct physical sites with arbitrary Clifford interlayers.
The two counts are worst-case optimal for each family, uniformly in $`B`$.

* With $`B=0`$, the optimal worst-case T-depth is $`\Theta(N/n^2)`$.
* With $`B=\lceil\sqrt N\rceil`$, the same count orders as Theorem 2 hold
  with exact borrowed return. This proof processes the levels in sequence.
  The sublogarithmic depth in Theorem 2 still uses one clean qubit and a
  joint approximation guarantee.

The threshold $`n=8`$ is sharp for a statement covering both families
and every budget at this literal accuracy. Section 4 gives the obstruction.

## 1. Two ingredients that act on arbitrary inputs

We use the scalar lookup and word synthesis arguments in Ruge Lin,
[The Cost of Initialization in Quantum State Preparation](https://github.com/GoGoKo699/Borrowed-Qubit-State-Preparation/tree/2ce466285f4e5f46c69b4c006c77a3fa5997fba4).
Its [provenance map](https://github.com/GoGoKo699/Borrowed-Qubit-State-Preparation/blob/2ce466285f4e5f46c69b4c006c77a3fa5997fba4/PROVENANCE.md)
traces the signed clocks to the earlier Hopf construction. Only the
following components enter here. No state-preparation input promise
or initialized output register is used.

**Exact scalar XOR.** On $`r`$ address bits, one target and arbitrary
work, a query implements

```math
 |x,y,w\rangle\longmapsto |x,y\oplus f(x),w\rangle
```

with phase one. The address may change internally. Each call finishes
before a dependent wire is reused. We use the
[one-spare and banked costs of §§8.5–8.7](https://github.com/GoGoKo699/Borrowed-Qubit-State-Preparation/blob/2ce466285f4e5f46c69b4c006c77a3fa5997fba4/paper/08-counts.md#85-selecting-a-block-of-a-truth-table)
as detailed in Section 5. A general scalar query may need a spare wire.
We exhibit it even for $`B=0`$.

**Rotation table.** Write $`R_P(t)=e^{-itP}`$ for $`P=Y,Z`$. This takes
argument $`2t`$ in the half-angle convention of
[§§11.1–11.2](https://github.com/GoGoKo699/Borrowed-Qubit-State-Preparation/blob/2ce466285f4e5f46c69b4c006c77a3fa5997fba4/paper/11-rotations.md#111-a-fixed-alphabet).
For each address choose an approximating word in the fixed alphabet
there at error at most $`\delta`$. The spectral-gap covering bound gives
length $`O(1+\log(1/\delta))`$ in the literal operator metric. For certified
angles, one can search by increasing length, evaluating every distance
to additive accuracy $`\delta/8`$ and accepting estimates at most
$`3\delta/4`$. A word within $`\delta/2`$ ensures termination at the
claimed length. This is a circuit bound with no preprocessing time claim.

Pad the words with identities. With $`A=THT`$, the matrix product
$`A X_f A^\dagger X_f`$ implements $`AXA^\dagger X`$ on true rows and
identity elsewhere. Hadamard conjugation and actual adjoints supply
the other letters. The four nonidentity predicates per position require
at most eight exact scalar queries plus a constant number of local gates.
The result is an exact direct sum of the chosen words, tensored with
identity on every helper. The maximum row error bounds the whole table.
Rows fixed to identity by design use the empty word. This requires no
equality test on the supplied angles.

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
$`h`$. Use the desired word on $`h=0`$ and the exact empty word on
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

For $`D=\mathrm{diag}(e^{i\phi_j})`$, take a rational approximation to
$`\sum_j\phi_j/(2\pi)`$ within $`1/64`$ and round it to a nearest integer
$`m`$, breaking ties either way. Subtract $`2\pi m`$ from **one** leaf
phase. This leaves the exact diagonal unchanged. The adjusted sum has
magnitude at most $`2\pi(1/2+1/64)=33\pi/32`$. No exact comparison of
real inputs is required.

Let $`\mu_x`$ be the mean of the adjusted phases below prefix $`x`$.
At each level use a prefix table on the next bit with no suffix test,

```math
 R_Z\bigl((\mu_{x1}-\mu_{x0})/2\bigr).
```

On child $`j`$ the phase angle is $`\mu_{xj}-\mu_x`$. These differences
telescope along every path. The ideal product equals
$`e^{-i\mu_{\emptyset}}D`$, at literal operator distance at most
$`33\pi/(32N)`$ from $`D`$. The empty-prefix operation is local. At
intermediate levels borrow a suffix bit and at the last level use the
split above. Form all means and differences before any periodic reduction.

Each synthesized table approximates the entire intended operator. We
telescope the product even when the approximate tables are not diagonal.
With $`\delta_s=2^{-12}/(s+1)^2`$, including numerical evaluation, there
are at most two rotation visits for each family of layers at each $`s`$.
For $`N\ge256`$ this gives

```math
\begin{aligned}
\|U-F\|_{\rm op}
&\le 4\sum_{s=0}^{n-1}\delta_s+\frac{33\pi}{32N}\\
&\lt \frac{8}{4096}+\frac{33\cdot22}{32\cdot256\cdot7}
\lt \frac1{64}.
\end{aligned}
```

We used $`\sum_{j\ge1}j^{-2}\lt2`$ and $`\pi\lt22/7`$. Each completed
operation factors exactly on its external work. Sequential reuse gives
$`V=U\otimes I_b`$ with no leakage term.

## 4. Why seven qubits do not suffice uniformly

At $`n=7`$ and $`B=0`$, take all magnitude angles zero and every leaf
phase equal to $`\pi/N`$. The legal target is $`F=e^{i\pi/N}I_N`$, with
determinant $`-1`$. Every native generator on seven wires has determinant
one. Single-qubit determinants are eighth roots raised to $`2^6`$ and
the two-qubit CNOT determinant is $`-1`$ raised to $`2^5`$.

The principal eigenangles of $`F^\dagger V`$ sum to an odd multiple of
$`\pi`$, so at least one has magnitude at least $`\pi/N`$. Hence

```math
 \|V-F\|_{\rm op}\ge 2\sin(\pi/256)\gt 1/64 .
```

The last inequality follows from strict concavity of sine on the first
quadrant. This is a literal-phase obstruction at zero spare wires.
It suffices for sharpness of the common threshold. It gives no lower
bound for a phase-insensitive task or for real frames alone.

## 5. Sum the costs at the actual query widths

Use $`M=2^r`$ for one query. If $`B\lt C_0(n+2)`$, use the single logical
spare identified in Section 2. The [one-spare theorem](https://github.com/GoGoKo699/Borrowed-Qubit-State-Preparation/blob/2ce466285f4e5f46c69b4c006c77a3fa5997fba4/paper/08-counts.md#87-exact-lookup-with-one-borrowed-bit)
gives the following orders, including the affine cases by adjusting constants.

```math
 T_r=O(M/(r+1)),\quad S_r=O(M/\log(r+2)),\quad
 D_r=O(M/(r+1)^2).
```

Otherwise reuse the external bank of $`B`$ wires for **every** query,
including both suffix tests. The absolute $`C_0`$ is chosen as in
[§8.6](https://github.com/GoGoKo699/Borrowed-Qubit-State-Preparation/blob/2ce466285f4e5f46c69b4c006c77a3fa5997fba4/paper/08-counts.md#86-fitting-a-specified-budget).
Its indicator size is of order $`\min\{\sqrt M,B\}`$. The two cases of
that bound give

```math
\begin{aligned}
 T_r&=O(\sqrt M+M/B),\\
 S_r&=O(M/(r+1)+M/\log(B+2)),\\
 D_r&=O(d(n)+M/B^2).
\end{aligned}
```

There are $`O(\log(n-r+2))`$ calls at each arity $`r`$. Prefix words have
$`O(\log(s+2))`$ positions, and each suffix length occurs at only one
level with two XOR visits. The shifted root and terminal arities change
only constant multiplicities. Local gates outside the queries cost
$`O(n\log(n+2))`$ in total.

For each exponential numerator $`2^{\alpha r}`$ above, put $`j=n-r`$.
On $`r\ge n/2`$ the denominators depending on $`r`$ are comparable to
their values at $`n`$, and the series
$`\sum_{j\ge0}2^{-\alpha j}\log(j+2)`$ converges. Smaller arities
are exponentially cheaper even after polynomial factors. Thus the
narrow sums are $`O(N/n)`$, $`O(N/\log(n+2))`$ and $`O(N/n^2)`$.
In this range $`W=\Theta(n)`$. The wide sums are

```math
\begin{aligned}
 T&=O(\sqrt N+N/B),\\
 S&=O(N/n+N/\log(B+2)),\\
 D_T&=O(N/B^2+n\log(n+2)d(n)).
\end{aligned}
```

Here $`q=\Theta(B)`$. The local costs fit in these estimates, which give
the stated bounds. Counting calls at the full $`n`$-bit price at every
level would lose the geometric saving.

## 6. Matching lower bounds for each family

Choose equal magnitudes, with positive signs on even leaves and arbitrary
signs on odd leaves. The real chart realizes them with earlier angles
$`\pi/4`$ and final angles $`\pi/4`$ or $`7\pi/4`$. The complex chart
uses all angles $`\pi/4`$ and phases zero or $`\pi`$. Greedily select
binary strings of length $`N/2`$, deleting Hamming balls of radius
$`\lceil N/8\rceil-1`$. Their volumes are at most
$`2^{(N/2)h_2(1/4)}`$, with $`h_2`$ the binary entropy. This leaves at
least $`2^{cN}`$ selected strings for an absolute $`c\gt0`$.
At Hamming distance $`h`$ the state-column overlap is
$`1-2h/N\in[0,3/4]`$. Their trace distances exceed $`2/64`$.
Thus even after discarding work a single output density matrix on the
all-zero input cannot approximate two of these targets.

Apply the [Pauli records of §8.9](https://github.com/GoGoKo699/Borrowed-Qubit-State-Preparation/blob/2ce466285f4e5f46c69b4c006c77a3fa5997fba4/paper/08-counts.md#89-a-common-hard-target-across-budgets)
to that input. Only the record lengths are needed. The packing here
replaces the complex Haar measure argument there.

* Move Cliffords to the end. Record the signed rotation Paulis and
  the inverse images of the $`2n`$ output generators. These determine
  the output density matrix with $`O(q(T+2n))`$ bits. Alternatively
  record pairwise commutation, a basis of the kernel of the X masks
  and the phases of those basis products on zero. These determine
  every ordered product expectation in $`O((T+2n)^2)`$ bits at any width.
  Comparing the shorter description to $`cN`$ forces worst-case
  $`T=\Omega(N/W)`$, since $`n=o(\sqrt N)`$.
* For at most $`S`$ gates relabel auxiliary wires by first use. At most
  $`2S`$ are touched. The description takes
  $`O((S+1)\log(2+\min\{q,n+2S\}))`$ bits. When $`q\le\sqrt N`$ use
  the $`q`$ cap. Otherwise assume $`S\le N`$ since larger sizes already
  suffice for the lower bound. Then the logarithm is $`O(n)`$.
  This yields worst-case $`S=\Omega(N/\log(W+2))`$.

These are asymptotic bounds with absolute constants. Finally
$`T\le qD_T`$ gives the matching worst-case depth for $`B=0`$.
At square-root width it leaves the [depth question](OPEN_PROBLEM.md) open.
