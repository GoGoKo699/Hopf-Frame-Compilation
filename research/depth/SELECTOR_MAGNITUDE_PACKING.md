# Optimal-size magnitude records already occur in small real frames

[Resource frontier](../../docs/OPEN_PROBLEM.md) · [Sign-table path records](SIGN_FRAME_PATH_RECORDS.md)

Let $`p\ge1`$, $`m=2^p`$, $`\ell\ge2p`$, and $`n\ge p+\ell+2`$. Choose $`m`$
distinct nonzero labels $`S\subset\mathbb F_2^\ell`$ and an enumeration
$`g\colon\mathbb F_2^p\to S`$. On logical coordinates
$`x\in\mathbb F_2^\ell,z\in\mathbb F_2^p,s\in\mathbb F_2`$ and one final idle
bit, take the exact sign

```math
 D_S=(-1)^{s\, x\cdot g(z)}.
```
Additional logical spectators are permitted. This is a complete real Hopf
frame: at the final tree level pick either the zero angle or the angle $`\pi`$
for each prefix according to the displayed Boolean sign, leaving all earlier
levels equal to identity. The $`\pi`$ rotation gives literal $`-I`$ on the last
two-dimensional block.

Consider any actual native word $`V`$ approximating this target on the
initialized clean code including all dirty inputs, with operator error at most
$`\epsilon=1/64`$. Define $`X_y`$, $`y\in\mathbb F_2^\ell`$, as stationary
shifts only on the $`\ell`$ logical address bits $`x`$, and

```math
 b(y)=|\tau(X_y V^\dagger X_y V)|.
```
The directions are the same for all $`S`$. There is no choice of adversarial random probes.

## Statement

Across the family of size $`\binom{2^\ell-1}{m}`$, any record estimating these
magnitudes with root-mean-square error $`1/(1024\sqrt m)`$ under uniform $`y`$
needs $`\Omega(m(\ell-\log_2 m))`$ bits in the worst case as $`m\to\infty`$.
This holds whatever the action at clean one. The statement applies to real and
phase-dressed frames.

## Packing proof

The commuting observables $`X_y^{\mathsf T}\otimes X_y`$ on a normalized
unitary Choi state define a probability law $`R`$ on $`\mathbb F_2^\ell`$.
Their expectation is the Fourier coefficient
$`\widehat R(y)=\tau(X_yV^\dagger X_yV)`$. Projecting the input Choi half on
clean zero or clean one commutes with these observables. The two outcomes have
probability one half, by the maximally mixed input marginal. Therefore
$`R=(P_++P_-)/2`$ for their conditional laws. The clean-zero normalized Choi
ket differs in norm by at most $`\epsilon`$ from the initialized target ket;
this follows directly by averaging the squared operator errors on an
orthonormal initialized basis with orthogonal reference labels. The two pure
states' trace distance is at most the ket norm difference, so $`P_+`$ is within
TV $`\epsilon`$ of the ideal conditional outcome law. The target has
characteristic function

```math
 \frac12+\frac1{2m}\sum_{v\in S}(-1)^{y\cdot v},
```
by averaging over the control $`s`$ and selector $`z`$ the sign difference
between $`x`$ and $`x+y`$. Its law is
$`(\delta_0+\mathrm{Uniform}(S))/2`$.

Consequently $`R(0)\ge1/8`$. Among the $`m`$ nonzero planted labels, at most
$`4\epsilon m=m/16`$ have $`P_+(v)\lt 1/(4m)`$, since each such deficit costs
$`1/(4m)`$ in the total negative mass of $`P_+`$ relative to the ideal law. All
remaining planted labels have $`R(v)\ge1/(8m)`$. Write $`Q=R*R`$ for
convolution on the binary group. On those good nonzero labels,

```math
 Q(v)\ge2R(0)R(v)\ge1/(32m).
```
Since $`\widehat Q(y)=|\widehat R(y)|^2`$, clip the supplied estimate of $`b`$
to $`[0,1]`$, square and invert Walsh to get $`\widetilde Q`$. Parseval with
normalized uniform Fourier-side average gives

```math
 \sum_v |\widetilde Q(v)-Q(v)|^2
 \le 4\,\mathbb E_y|\widetilde b(y)-b(y)|^2
 \le 4/(1024^2 m).
```
Build $`L=\{v:\widetilde Q(v)\ge1/(64m)\}`$. Losing a good label costs at least
$`(1/(64m))^2`$ in squared error, so at most $`m/64`$ good labels are lost. The
true distribution has at most $`128m`$ labels with $`Q(v)\ge1/(128m)`$. Any
further label in $`L`$ costs at least $`(1/(128m))^2`$, giving at most $`m/16`$
more labels. Thus $`|L|\le129m`$ and $`|L\cap S|\ge59m/64`$.

For each record this is one fixed list. Put $`K=2^\ell-1`$. The number of covered $`m`$-subsets is at most

```math
 2^{129m}\sum_{j\le5m/64}\binom Kj.
```
For large $`m`$, the log of this bound is at most
$`(5/64)m\log_2(K/m)+O(m+\log m)`$, by the standard binomial estimate and
monotonicity. The log of $`\binom Km`$ is at least $`m\log_2(K/m)`$. Since
$`\ell\ge2\log_2m`$, the ratio of the total number of tables to any one
record's coverage proves the asserted packing lower bound. Positive but
unrestricted contamination in $`P_-`$, leakage, and dirty entanglement were all
admitted.

## Depth consequence

<a id="fixed-depth-record-question"></a>

Set $`m=\Theta(n^A)`$ for any fixed $`A\gt 0`$ (round down to a power of two)
and $`\ell=2\log_2m`$. A universal RMS record of $`o(n^A\log n)`$ bits at
resolution $`1/(1024\sqrt m)`$ through $`c\log\log n`$ layers would force that
depth on a real worst-case target and hence on the complex family. A route
yielding records bounded by $`n^B`$ with $`B`$ independent of $`A`$ may select
$`A\gt B`$. If $`B`$ depends on $`A`$, that dependence must be charged. Proof
of any such general record remains open. The scaling $`O(\log\log n)`$ for this
family itself is consistent with applying the
[general R96](ALL_PRECISION_LINEAR_DEPTH.md) $`O(\log n')`$ compiler to the
$`n'=O(\log n)`$ active bits. Thus this distribution family by itself cannot
prove an asymptotic lower exceeding order $`\log\log n`$ at polynomial $`m`$.
The same theorem allows $`m=2^{\Theta(n)}`$ with more probes and exponentially
finer accuracy. No claim about the number of native layers follows from the
information packing without a bound on records for physical circuits.

## Matching RMS upper bound

Every unitary circuit induces a probability $`R`$ as above. Draw
$`k=\lceil\eta^{-2}\rceil`$ independent labels from $`R`$, producing the
empirical law $`R_k`$. Then
$`\mathbb E\|R_k-R\|_{\ell^2}^2=(1-\sum_v R(v)^2)/k\le1/k`$. Parseval and the
Lipschitz property of absolute value give expected squared RMS discrepancy of
$`|\widehat R_k|`$ from $`|\widehat R|`$ at most $`1/k`$. Some sample achieves
error at most $`\eta`$. Recording its labels uses $`k\ell`$ bits, independently
of the circuit and physical width. At $`\eta=(1024\sqrt m)^{-1}`$ and
$`\ell=2\log_2 m`$, the exhibited real family therefore saturates the order
$`\Theta(\ell/\eta^2)`$ of generic recording cost. The constant in this
$`\Theta`$ can absorb $`1024^2`$. This is an RMS statement; the elementary
proof gives no corresponding simultaneous uniform-in-$`y`$ error for that
sample size.

Taking $`m=\Theta(n^A)`$ gives $`O(\log n)`$ fixed logical shift probes and
inverse-polynomial RMS resolution. If for every fixed physical depth $`d`$ the
maximum record cost of all depth-$`d`$ circuits is $`o(\ell/\eta^2)`$ uniformly
over width along such a sequence, then some sufficiently large real target
defeats depth $`d`$. Applying this for each fixed $`d`$ yields unbounded
worst-case depth (and $`\omega(1)`$ if each fixed-depth estimate holds for all
sufficiently large $`n`$). No uniform control in $`d`$ is needed for
unboundedness; achieving a stated $`\Omega(\log\log n)`$ rate requires
uniformity through a fixed positive multiple of $`\log\log n`$. Conversely the
square-root budget compiler on the $`p+\ell+2`$ active bits implements every
target in this family in $`O(\log(p+\ell+2))=O(\log\log m)`$ native T layers.
Arbitrary logical spectators can be left intact. This gives an actual
circuit-family saturation of generic RMS recording cost by order $`\log\log n`$
depth in the polynomial-$`m`$ setting.

## Exact selector and the scope of simultaneous probes

An exact implementation uses the [returned dirty indicator](NONUNIFORM_DIRTY_INDICATOR.md)
on an $`r`$-bit selector $`z`$ and its arbitrary dirty output
bank $`Y`$. Write $`E:Y\mapsto Y+e_z`$ for this word. For any public
table $`g(z)`$, let $`L`$ multiply the basis state by
$`(-1)^{\sum_{j,t}x_jg(t)_jY_t}`$. This takes at most
$`|x|2^r`$ elementary CZ gates specified by the table. The
chronological word $`E,L,E,L`$ gives the literal
$`(-1)^{x\cdot g(z)}`$ and restores every work qubit on arbitrary inputs.
For the theorem include the sign-control bit among the selector bits
and set the zero-control table entries to zero. The indicator uses
$`O(\log(r+2))`$ native layers and $`O(2^r)`$ T gates, dirty
qubits and elementary Cliffords. With the table phases included the
Clifford count is $`O((|x|+1)2^r)`$. For polynomial $`m`$, all three
counts fit the original budgets.

Two different quantifier orders matter for using these observables.

* **One prescribed hash.** Round the pushed-forward Walsh probability
  law of any sign target on an $`\ell`$-dimensional hash to a table of
  denominator $`2^r`$. The total variation error is at most
  $`2^\ell/2^r`$. Put the selector on logical coordinates annihilated
  by the hash. The exact selector phase realizes that rounded law in
  a genuine real sign frame, returning every dirty wire. A binary
  linear change of logical chart costs $`O(n^2)`$ elementary Cliffords.
  This circuit can depend on the chosen hash.
* **All logical shifts at once.** Let $`\mu(\lambda)=|\widehat f(\lambda)|^2`$
  for a sign target $`f`$ on the active logical bits. Choose one empirical
  table of $`2^r=O((n+1)/\delta^2)`$ labels drawn independently from
  $`\mu`$. Hoeffding's bound and a union bound over all logical
  translations give a table whose signed autocorrelations are each
  within $`\delta`$ of the target. Use the selector on dirty wires and
  trace them in the logical tests. For inverse-polynomial $`\delta`$,
  the exact circuit uses polynomial resources and $`O(\log\log n)`$
  T-depth. If two different labels occur, their conditional logical
  Paulis are at operator distance two. Thus the imitation fails the
  common dirty-input operator guarantee. Averaging its dirty-selector
  X autocorrelations gives the collision probability
  $`\sum_\lambda p_\lambda^2`$ of its empirical law. This follows by
  averaging character products over the logical input, then translating
  the dirty selector uniformly. For comparison the occupied-clean
  autocorrelation of a valid implementation against any dirty Pauli has
  real part at least $`1-2\epsilon^2`$, since applying the Pauli before
  or after the initialized isometry changes the result by at most
  $`2\epsilon`$ in operator norm.

Putting a short selector on logical wires cannot in general combine
the first construction across every hash. In any binary linear chart
write a sign $`g`$ as $`g_z(x)`$, where $`z`$ is an $`r`$-bit selector. If $`k`$
linearly independent full Walsh labels carry squared coefficient at
least $`a/n`$ each, their images in the quotient by selector
frequencies include at least $`k-r`$ distinct labels. For each frequency
$`(\lambda,\zeta)`$,

```math
|\widehat g(\lambda,\zeta)|\le\mathbb E_z|\widehat g_z(\lambda)| .
```

Therefore $`\mathbb E_z\|\widehat g_z\|_1\ge(k-r)\sqrt{a/n}`$.
For a selector among characters the left side equals one, so
$`r\ge k-\sqrt{n/a}`$. This conditional bound applies to every binary
linear chart and permits a different scalar phase for each row. It
addresses a single circuit observed in all directions.

## Replay

Run the [selector packing replay](../../scripts/certificates/sign_frame_records/verify_selector_packing.py)
and the [logical hash replay](../../scripts/certificates/sign_frame_records/verify_logical_hash.py)
with Python and NumPy. The first checks 90 contaminated and noisy
laws, including direct occupied traces through $`m=8`$ and list stability
through $`m=64`$. The second checks 48 finite laws rounded to selector
tables, 224 direct signed moments and dirty-shift invariance for
the genuine sign examples.
