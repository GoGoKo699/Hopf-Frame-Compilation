# Recursive depth improvement using shifts of the clean keys

[Initial sublogarithmic bound](SIGNED_CLOCK_ALIGNMENT.md) ·
[Relative windows](RELATIVE_CLOCK_WINDOWS.md) ·
[Selective leaf echo](TERNARY_KEY_ROUTING.md#4-use-the-certificate-without-reading-any-unknown-label)

## 1. Stronger upper bound

For every p the exact zero-clean indicator on p address bits can be
compiled with $`O(2^p)`$ T gates, elementary Cliffords and borrowed
wires and with native T-depth

```math
 d(p)=2^{O(\sqrt{\log\log(p+4)})}=(\log p)^{o(1)}.
```

At error $`1/64`$, both complete frame families therefore admit

```math
 \begin{aligned}
 D_T&=2^{O(\sqrt{\log\log(n+4)})}=o(\log n),\\
 T,\ b_{\rm dirty}&=O(\sqrt N),\qquad G=O(N/n),\qquad N=2^n,
 \end{aligned}
```

with one clean input and the full initialized-isometry guarantee.
The [first construction](SIGNED_CLOCK_ALIGNMENT.md#5-normalization-and-fixed-accuracy-frames)
already answers the sublogarithmic question without recursion. Here
we change only the window length and the way the initialized workspace
is removed. This proof uses exact smaller indicator calls. It does
not assume a depth bound on the indicator at the current arity.

## 2. Moving a zero key to a designated payload

Use the exact XOR contract of [ternary routing](TERNARY_KEY_ROUTING.md).
Let K be the number of initialized input bits of an exact circuit V.
A **slot** contains a K-bit key in place of these inputs and an
arbitrary payload of w bits, including the data, internal target and
copy word y of the selective echo. Other private circuit scratch is
separate. We will remove all K initialized bits using a constant number
of Boolean table calls on at most $`O((K+w)2^{5K})`$ inputs. The case
$`K=0`$ needs no routing. Assume $`K\ge1`$ below.

Put $`M=2^K`$, $`r=4K+2`$ and $`L=2^{r+K-1}`$. Use L slots indexed by
binary strings i of length $`r+K-1`$. Define a binary Hankel matrix for each i,

```math
 (A_i)_{j,l}=i_{j+l},\qquad 0\le j\lt K,\quad 0\le l\lt r.
```

For any nonzero r-bit z, the vector $`A_i z`$ is uniform over K bits
as i runs over all indices. If l is the last nonzero position of z,
successive output bits have distinct last variables $`i_{j+l}`$
with coefficient one. In particular the linear map
$`t\mapsto(A_it)_i`$ is injective. Extend its columns to a binary
basis of all the keys by elimination. A fixed invertible CNOT circuit
therefore implements the coordinate change

```math
 (h,t)\longmapsto (X_i)_i,\qquad X_i=B_i h\oplus A_i t,
```

where h has $`KL-r`$ bits and the matrices $`B_i`$ are fixed.
For example, use output bit zero in slot $`i=e_l`$ for $`t_l`$.
Put zero at those positions in the h contribution and place the
other bits of h on the remaining positions. The reserved outputs
determine t, after which the others determine h.
At most $`O((KL)^2)`$ elementary Cliffords suffice.

For fixed h let S be the set of t for which **all** keys are nonzero.
Let $`n_y(i)`$ count the elements of S mapped to y by $`A_i`$. For
every i the value $`B_i h`$ is missing. Consequently

```math
 \frac{|S|^2}{M^2}
 \ \le\ \mathbb E_i\sum_y(n_y(i)-|S|/M)^2
 \ =\ |S|(1-1/M).
```

Indeed each distinct pair in S collides with probability $`1/M`$,
and identical pairs always coincide. Expanding the square gives
the equality. Thus $`|S|\lt M^2`$, and $`S\oplus S`$, the set of
pairwise XORs, has fewer than $`M^4`$ elements. There are
$`2^{r-1}=2M^4`$ vectors with first bit one. Choose a fixed
$`(1,d(h))`$ outside $`S\oplus S`$ by enumerating all the labels in
classical preprocessing.

Write the packed t as $`(b,u)`$. Perform the following two reversible
table XORs before the CNOT coordinate change.

```math
 b\gets b\oplus[(0,u)\in S],\qquad
 u\gets u\oplus b\,d(h).
```

Each function uses only unchanged controls during its call, and the
second uses the updated b. On an original input b=0 the resulting
t is outside S. If $`(0,u)`$ was bad, its partner
$`(1,u\oplus d(h))`$ must be good. Thus on the entire original
b=0 subspace the unpacked keys include a zero. This is a reversible
permutation on all inputs. The average over i was only a counting
argument. No random seed is used at run time.

## 3. Native cost of routing and return

Given the unpacked keys, exchange a designated root payload with the
first zero-key payload. Use the identity when no key is zero or when
the root is already selected. Three table XORs suffice.

1. XOR the root into the selected nonroot payload.
2. XOR the current selected nonroot payload into the root.
3. Repeat the first XOR.

The key test is recomputed as part of each table. The first and last
tables use the keys and the root as inputs and the nonroot words as
targets. The middle table reads the keys and the nonroot words only.
Thus all inputs to a table can be taken together, with no simultaneous
calls on shared data. Including all payload bits in the arity bound
is harmless. No private scratch used by V is a table input.

Call this whole unpacking and payload routing J. Apply the
[selective copy](TERNARY_KEY_ROUTING.md#4-use-the-certificate-without-reading-any-unknown-label)
in parallel at all leaves, between J and its actual inverse. Each
leaf with a zero key adds its function value to its copy word y.
All other leaves act as identity, even when V changes nonzero keys
internally. Thus the keys at the reverse routing call have their
original unpacked values. The root y receives the desired XOR on
the packed b=0 subspace. Copy it to the actual output conditioned
on b=0 before and after the routed operation, reverse the routed
operation and repeat this echo conjugated by X on b. As in the
ternary proof this gives the exact unconditional XOR, preserving
all keys, payloads and helpers. The two root sectors use the same
fixed layout.

For a table on m inputs and l targets a complete exact zero-clean
indicator on m bits suffices. Use a binary table shear before and
after its toggle of an arbitrary indicator bank, and reverse the
indicator. This costs two indicator visits and $`O(l2^m)`$ elementary
Cliffords. All routing tables have input and output lengths at most
$`a_*=(K+w)L=(K+w)2^{5K+1}`$ by counting the entire key and
payload layout. Each promoted XOR has two root sectors. Each uses
the routed operation and its inverse, both with one J and one inverse J.
Each J has two packing tables and three payload tables, so there are
at most $`2\cdot2\cdot2\cdot5\cdot2=80`$ sequential child indicator
visits, including the reverse calls. The several full sweeps of
V and its actual inverse run on disjoint leaves. The zero-key copy
tests use the [earlier dirty construction](../../docs/DIRTY_SUM_COMPRESSION.md#6-indicator-and-complete-frame-consequences)
with $`O(\log(K+2))`$ depth. Thus the combined depth is at most an
absolute constant times the sum of that depth, V's depth and the
largest indicator depth through arity $`a_*`$. No factor depending
on the number of slots multiplies any of those depths.

## 4. The decreasing recursion

Let $`k=\lceil\log_2(p+1)\rceil`$, $`u(k)=\sqrt{\log_2(k+2)}`$.
For large p take the window size in
[relative readout](RELATIVE_CLOCK_WINDOWS.md#2-the-window-identity) to be

```math
 s=\max\{1,\lfloor k\,2^{-\lceil u(k)\rceil}\rfloor\}.
```

The input V to Section 2 is the **complete** relative XOR, including
window reversal. It needs $`K=O(s)`$ initialized bits and a routed
payload of $`w=O(k)`$ bits. Its private volume is $`2^{O(k)}`$.
The $`\lceil k/s\rceil`$ windows use only the earlier logarithmic-depth
Boolean tables and the [functional adder](VIRTUAL_FUNCTION_ARITHMETIC.md#3-functional-addition-into-an-arbitrary-register).
They contribute $`O((1+k/s)\log^4(k+2))`$ depth. The routing in
Sections 2–3 is applied once outside this loop. Only the Boolean
tables of that routing use recursive calls.

Build the raw indicator of
[aligned clocks](SIGNED_CLOCK_ALIGNMENT.md#4-eliminate-the-counter-origin-and-run-every-row)
using this replacement for each relative XOR. Its public x bits still
enter only as CNOT controls. The routing tables act on private data.
All rows still run concurrently. Every other step in alignment uses
the previous, nonrecursive circuits. In particular the path products
use the old dirty indicators at arity $`O(k^2)`$. The recursive calls
to raw indicators have arities at most

```math
 a_*(p)\le 2^{O(s+\log(k+2))}=2^{O(s)}=p^{o(1)}.
```

For zero or one address bit use the direct Clifford word. Otherwise
count K and w for both completed relative XORs before emitting any
recursive table. Use their maximum $`a_*(p)`$ and fall back to the
original exact dirty indicator whenever $`a_*(p)\gt p/4`$. This
computable guard fires only finitely often by the preceding estimate.
All tables and finite searches terminate. No classical running-time
bound is needed.

For the maximum of the forward and actual-inverse depths D and an
upper bound $`V_0`$ on each volume measure the preceding schedules give
absolute constants A and B such that

```math
 \begin{aligned}
 D(p)&\le A\left[(1+k/s)\log^4(k+2)
                 +\max_{j\le a_*(p)}D(j)\right],\\
 V_0(p)&\le 2^{p+B(k^2+a_*(p)+1)}
           \left(1+\max_{j\le a_*(p)} V_0(j)\right).
 \end{aligned}
```

The volume bound charges all $`2^p`$ rows, all slots in each
promotion, both directions of every table and their dense Clifford
shears. It includes the $`2^{O(k^2)}`$ path arithmetic per row.
As $`k^2+a_*(p)=o(p)`$, strong induction gives
$`V_0(p)\le C_0 2^{2p}`$ with one fixed $`C_0`$. Indeed after
substitution the exponent is $`p+o(p)`$ and the finitely many smaller
arities can be absorbed by increasing $`C_0\ge1`$.

For every child arity j, let $`k'=\lceil\log_2(j+1)\rceil`$. Then
$`k'\le C_1 k\,2^{-u(k)}`$ for large k. Hence

```math
 u(k')^2\le u(k)^2-u(k)+O(1),\qquad u(k')\le u(k)-1/4
```

eventually. Every path thus has $`O(u(k)+1)`$ recursive levels.
The nonrecursive summand is $`2^{O(u(k))}`$ throughout and the
depth multiplier at every level is absolute. Unrolling the first
recurrence gives $`D(p)=2^{O(u(k))}`$. The decrease is essential.
A fixed fractional window would only subtract a constant from
$`\log k`$ per step.

## 5. Final normalization

Apply [three-block fusion and the word-query transfer](SIGNED_CLOCK_ALIGNMENT.md#5-normalization-and-fixed-accuracy-frames)
once to these raw indicators. The $`O(2^{2p})`$ volume majorant is the
one used there. The same proof gives $`O(2^p)`$ normalized indicator
volume in all three measures, now with the nondecreasing depth
majorant $`2^{C_2\sqrt{\log_2\log_2(p+4)}}`$ up to an absolute factor.
The R91 allocation keeps the exact word-query bounds with this new
depth term. R98 at fixed precision adds only the existing width term
and $`O(\log\log(n+4))`$, both absorbed at square-root width. Exact
Clifford resynthesis gives the simultaneous counts in Section 1.
All changes to the query are exact on arbitrary inputs. No extra
error is added to the frame comparison.

The [finite routing replay](../../scripts/certificates/indicator_transfer/verify_shifted_key_routing.py)
checks the binary maps, bad sets, reversible shifts and selection at
small sizes. The recurrence and its depth estimate are analytic.
