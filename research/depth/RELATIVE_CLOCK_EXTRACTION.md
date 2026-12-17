# Exact Fourier labels relative to a signed clock

[Signed clocks and the joint readout](COHERENT_COUNTER_SOURCE.md#signed-clock-translates) ·
[Exact dirty indicators](../../docs/DIRTY_SUM_COMPRESSION.md#6-indicator-and-complete-frame-consequences)

## 1. Relative label theorem

Let $`k\ge1`$, $`Q=2^k`$, $`q=Q/2`$ and
$`\zeta=\exp(2\pi i/Q)`$. On an ordinary clock A let U be
increment modulo Q. On a signed clock B let
$`T|z\rangle=(-1)^{[z=q-1]}|z+1\bmod q\rangle`$.
Use their eigenvectors

```math
 |\chi_a\rangle=Q^{-1/2}\sum_{z=0}^{Q-1}\zeta^{-az}|z\rangle,
 \qquad
 |\xi_b\rangle=q^{-1/2}\sum_{z=0}^{q-1}\zeta^{-bz}|z\rangle,
```

where a ranges over all residues and b over all odd residues modulo Q.
The eigenvalues are
$`\zeta^a`$ and $`\zeta^b`$. Write $`u=ab^{-1}\bmod Q`$.
There is an exact native Clifford+T word implementing

```math
 |\chi_a,\xi_b,Y\rangle\longmapsto
 |\chi_a,\xi_b,Y\oplus u\rangle
```

on an arbitrary k-bit bank Y. The word and its actual inverse use
$`O(k)`$ initialized bits,
$`2^{O(k)}`$ T gates, elementary Cliffords and dirty bits, and
$`O(\log(k+2))`$ native T-depth. They return all helpers exactly.
The specification on a basis extends to arbitrary superpositions
and references. The key b is neither fixed nor measured.

Throughout the proof, a fixed table with $`O(k)`$ input and output
bits has an exact returned XOR at these costs. Toggle an arbitrary
indicator bank, apply the binary table shear to the output, reverse
the indicator and repeat the shear. This cancels the old bank.
A controlled classical permutation on $`O(k)`$ bits can therefore use
a clean output of the same length, a swap and the inverse table XOR.
In particular a computed exponent j can control $`U^j`$ or $`T^j`$.
For the latter, phase the old clock label z by
$`(-1)^{\lfloor(z+j)/q\rfloor}`$ and add j modulo q. Use exponents
modulo Q, since $`T^Q=I`$. At $`q=1`$ only the phase remains.
This also covers zero tests and phase oracles via a table bit,
Z and the actual reverse.

## 2. A short family of probes

Fix $`m=128(k+1)`$. For a label d, a probe specified by
$`j\in\mathbb Z_Q`$ and $`r\in\{0,1\}`$ has a binary sign outcome
with mean

```math
 \mu_{j,r}(d)=\mathrm{Re}(i^{-r}\zeta^{jd}).
```

It starts a qubit in the plus state, supplies relative phase
$`\zeta^{jd}`$ by a controlled clock power, then applies
$`S^{-r}`$ and H. The sign is the computational Z label.
Outcome probabilities here describe squared norms. All qubits are
kept coherent.

Choose a fixed list of m probes with
$`\|\mu(d)-\mu(d')\|_2^2\ge m/2`$ for every distinct pair of
labels, where $`\mu`$ is the vector of probe means. Indeed, for a
uniform independent pair of probe parameters, averaging over r gives
half the squared distance between the two roots at power j. Averaging
over j then gives one. Each squared difference lies in $`[0,4]`$,
so Hoeffding's inequality bounds the probability of failure for a
given pair by $`e^{-m/32}`$. The union over at most $`Q^2`$ pairs
has probability below one. Exact comparisons of real algebraic
numbers give a terminating finite search.

Use a table to decode the sign vector to the nearest mean in Euclidean
distance, breaking ties by a fixed order. At true label d the signs
are independent in the computational distribution. For a competitor
$`d'`$ let $`v=\mu(d')-\mu(d)`$. For that competitor to be at least
as close, the centered sign vector must have inner product with v at
least $`\|v\|_2^2/2`$. The individual summands have range lengths
$`2|v_i|`$. Hoeffding thus gives probability at most
$`e^{-\|v\|_2^2/8}\le e^{-m/16}`$. The total failure probability is
at most $`Qe^{-m/16}`$.

## 3. Symmetrization and exact calibration

Prepare independent uniform s modulo Q and uniform odd t modulo Q by
Hadamards on clean bits, with the low bit of t set to one. Apply the
probe list to both effective labels

```math
 d=t(a+sb),\qquad e=tb\pmod Q.
```

These are phase labels only. For computational probe controls
$`y,y'`$ in the two lists, put
$`J=\sum_i j_i y_i`$ and $`J'=\sum_i j_i y'_i`$.
One joint exponent table and its reverse around

```math
 U_A^{tJ}\, T_B^{t(sJ+J')}
```

give exactly the product of all $`2m`$ controlled phases, including
when the inputs s and t are superposed. Thus a constant number of
table calls suffices. No clock is the target of a serial list of
probe additions.

Decode to $`\widehat d,\widehat e`$. If $`\widehat e`$ is odd,
declare the candidate valid and set it to
$`\widehat d\widehat e^{-1}-s\bmod Q`$. Otherwise declare it
invalid. Call a valid correct candidate a success. At fixed a,b the
map $`(s,t)\mapsto(d,e)`$ is a bijection onto the product of all
residues and all odd residues. Success is precisely validity and
$`\widehat d\widehat e^{-1}=de^{-1}\bmod Q`$.
The verifier will check the ratio alone. Recovering both labels
correctly suffices for success, but a common error can also preserve
the ratio. The probability P of success is independent of a,b and
at least $`1-2Qe^{-m/16}>3/4`$.

Moreover P is dyadic. To see this without imposing any condition on
the tie rule, fix the two sign records and the odd e. For a valid
record exactly one d gives success, namely
$`d=e\widehat d\widehat e^{-1}`$. The joint probability of the
records at that pair of labels is a product of $`2m`$ factors of
the form

```math
 \frac{2+\gamma i^{-r}\zeta^{ne}+\gamma i^r\zeta^{-ne}}{4},
 \qquad \gamma\in\{1,-1\},
```

where n is fixed by the probe and records. The average of
$`\zeta^{ne}`$ over odd e is zero unless $`q\mid n`$, in which
case it is $`(-1)^{n/q}`$. After expanding the product the average
of its numerator thus belongs to $`\mathbb Z[i]`$. The imaginary part
vanishes because each original factor is real. Accounting also for the single
successful d among Q choices gives
$`P\in (Q4^{2m})^{-1}\mathbb Z`$. Finite enumeration computes P.

Define dyadic weights

```math
 \alpha=2^{-k-2}\left\lfloor\frac{2^{k+2}}{4P}\right\rfloor,
 \qquad \beta=Q(1/4-\alpha P).
```

They satisfy $`0\le\alpha\le1/3`$ and $`0\le\beta\lt 1/4`$.
Use a uniform $`O(k)`$-bit branch register to select the estimate
with weight $`\alpha`$, an independent uniform valid guess with
weight $`\beta`$, and an invalid candidate otherwise. Retain
the branch, guess, probes and all randomizing labels. The estimate
can run unconditionally, with a final table selecting validity and
the candidate. The prepared success weight is exactly
$`\alpha P+\beta/Q=1/4`$ in every sector.

## 4. Exact verification and extraction

For candidate w, prepare a fresh uniform k-bit register j and execute
$`U_A^j T_B^{-jw}`$. Its phase is $`\zeta^{j(a-bw)}`$.
Hadamards on j now give zero with certainty if $`w=u`$ and a state
orthogonal to zero otherwise. Apply a minus sign on zero and validity
together and reverse the test. This is the exact successful-subspace
reflection and restores the test register even on rejected candidates.

Write W for the preparation of Section 3 on the clean workspace,
including the mixture. In each clock sector let
$`|v\rangle=W|0\rangle`$ and let $`\Pi`$ project onto successful
records. One step suffices, since

```math
 (2|v\rangle\langle v|-I)(I-2\Pi)|v\rangle
 = 2\Pi|v\rangle,
 \qquad \|\Pi|v\rangle\|^2=1/4.
```

Let $`P_0`$ test all initialized preparation wires, including arithmetic
scratch, for zero. It acts as identity on both clocks and the dirty work.
Since W on this code preserves each clock label and returns that work,

```math
 WP_0W^\dagger=
 \sum_{a,b}|\chi_a,\xi_b\rangle\langle\chi_a,\xi_b|
 \otimes |v_{ab}\rangle\langle v_{ab}|\otimes I_{\rm dirty}.
```

Here $`v_{ab}`$ is the prepared vector in that sector. Implement
$`2P_0-I`$ by phasing its complementary predicate with a separate
dirty bit and a Z echo. Conjugation by W realizes the required
reflection without a hypothesis on its off-code action. Every
surviving record has
candidate u. XOR it into Y and use the actual inverse of the entire
amplified preparation. All phases and all records cancel, yielding
the stated literal XOR.

The number of table, power and reflection calls is bounded by an
absolute constant. Every table uses $`O(k)`$ input and output bits.
The probe records, branch and arithmetic scratch together need
$`O(k)`$ clean bits. This gives the simultaneous resource bounds in
Section 1 without an efficient classical preprocessing assumption.

The same proof works for two signed clocks by replacing U with
a signed cycle on A. Only the eigenvalues enter the probes and
verification. The random s still makes d uniform on all residues.

The [window construction](RELATIVE_CLOCK_WINDOWS.md) reuses this
workspace across blocks of digits and removes it after the complete
XOR. The [alignment circuit](SIGNED_CLOCK_ALIGNMENT.md) only calls
the resulting two-clock operation on disjoint pairs within a layer.

A [finite replay](../../scripts/certificates/indicator_transfer/verify_relative_clock_extraction.py)
uses five probes per label at modulus eight. It checks the probability
and mixture exactly, and tests the verification, reflection and copy
on the small sector columns numerically. In that fixture the success
probability is $`7/8`$, whereas the probability of decoding both labels
correctly is $`7/16+\sqrt 2/4`$. For instance, when $`d=e=1`$ the
two estimates can both be 5 and preserve the ratio. Demanding two
correct labels would lose the dyadic calibration.
