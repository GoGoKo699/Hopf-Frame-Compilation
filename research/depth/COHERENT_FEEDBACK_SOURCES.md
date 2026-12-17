# Local HRT operations and complete coherent feedback

[Residual-probe interface](DIRTY_CHOI_OBSERVABLE_SOURCE.md) ·
[HRT permutation](FULL_BANK_CHARACTER_TRANSPORT.md) ·
[Shared-control native batches](../../docs/T_DEPTH_COMPILER.md#a-shared-control-fredkin-batch-has-at-most-four-t-layers) ·
[Exact fixtures](../../tests/test_coherent_feedback_sources.py)

Every individual native one-qubit gate in the HRT coordinate frame has a
direct native implementation. In particular, an encoded Hadamard costs at
most sixteen T layers and needs no helper qubits. It mixes the physical key
after a nonlinear stage without implementing the full HRT permutation.

A complete retained-outcome feedback word built from this component cancels
its arbitrary borrowed register exactly. Its probe nevertheless loses the
required key response. A zero-key calibration leaves operator error two at
every size with at least two algebra generators. This is a failure of the
specified word, not a lower bound for general sources. No faster complete
indicator or improvement to the general frame frontier follows.

## 1. An exact local change of HRT coordinates

Use the square-zero algebra and complete permutation from the linked HRT
proof. There are $`w=2^r-1`$ arbitrary physical coefficient wires, labelled by
nonempty subsets of $`[r]`$. Write $`F|c\rangle=|f(c)\rangle`$ and
$`k=f^{-1}`$. For a nonempty S, put $`s=|S|`$ and define

```math
q_S(y)=\sum_{\substack{\{I,J\}: I,J\ne\varnothing\\I\sqcup J=S}}y_Iy_J,
\qquad k_S(y)=y_S+q_S(y).
```

Let $`B_S`$ add $`q_S(y)`$ into $`y_S`$, and let

```math
M_S=\prod_{\substack{T\ne\varnothing\\T\cap S=\varnothing}}
       \mathrm{CX}(y_T;y_{S\cup T}),
\qquad
C_S=\prod_{\substack{T\ne\varnothing\\T\cap S=\varnothing}}
       \mathrm{CCX}(y_S,y_T;y_{S\cup T}).
```

The pairs in $`M_S`$ are disjoint, and $`C_S`$ is its $`y_S`$-controlled
version. All coordinates in $`q_S`$ are strict subsets of S; neither their
values nor $`y_S`$ are changed by $`C_S`$. Both shears are involutions.
With $`D_{q_S}|y\rangle=(-1)^{q_S(y)}|y\rangle`$, the retained HRT identities give

```math
FX_SF^\dagger=X_SM_S,\qquad FZ_SF^\dagger=Z_SD_{q_S}.
```

The first equality follows by multiplying $`1+f(c)`$ by $`1+e_S`$;
the second reads the inverse coordinate $`k_S(y)`$. Now put
$`U_S=C_SB_S`$, in rightmost-first operator order. Direct conjugation gives

```math
U_SX_SU_S^\dagger=X_SM_S,\qquad
U_SZ_SU_S^\dagger=Z_SD_{q_S}.
```

The X and Z images determine the whole one-qubit matrix algebra, including
Y with its literal phase. Thus for every one-qubit operator A on coordinate S,

```math
FA_SF^\dagger=U_SA_SU_S^\dagger.
```

In particular, the encoded Hadamard has the exact factorization

```math
E_S:=FH_SF^\dagger=C_SB_SH_SB_SC_S.                 \qquad(1)
```

This palindrome can also be read chronologically. It is an equality on the
complete physical space; there is no initialized code or scalar gauge.

## 2. Sixteen native T layers without helpers

The numbers of quadratic terms and matching edges are

```math
a_s=2^{s-1}-1,\qquad b_s=2^{r-s}-1.
```

In $`B_S`$, each strict nonempty I is paired uniquely with its complement
$`S\setminus I`$. Hadamards on $`y_S`$ turn this shared-target Toffoli batch
into a shared-control CCZ batch on disjoint pairs. In $`C_S`$, Hadamards
on its $`b_s`$ targets give the same kind of CCZ batch. The linked exact
phase-polynomial schedule supplies four physical T bands per nonempty batch,
with no initialized or arbitrary helper.

For a batch of q pairs the schedule has $`6q+(q\bmod2)`$ T/T-dagger gates
and at most $`10q+3`$ Clifford gates before the Hadamard envelope. Reduce the
common root phase $`T^q`$ and its inverse modulo eight; its positive-S
remainder uses at most three S gates. This reduction is also made in the
actual reversed native word. Consequently valid common bounds for (1) are

```math
\begin{aligned}
T(E_S)&\le12(a_s+b_s)+2\bigl((a_s\bmod2)+(b_s\bmod2)\bigr),\\
D_T(E_S)&\le16,\\
G_{\rm Cliff}(E_S)&\le20a_s+24b_s+17,\\
G_{\rm all}(E_S)&\le T(E_S)+20a_s+24b_s+17,\\
h(E_S)&=a_{\rm clean}(E_S)=0.
\end{aligned}                                             \qquad(2)
```

Empty shears are omitted. At $`r=1`$ the source is simply H. Singleton and
top coordinates need only one shear type and at most eight T bands. For a
different native one-qubit gate A, replace the central H by its actual word
and add its resources, subtracting the one counted H where appropriate.
Every count remains $`O(2^r)`$ for a fixed-size A.

This supplies genuine later key mixing:

```math
E_SZ_SE_S^\dagger=X_SM_SD_{q_S}.                           \qquad(3)
```

The right side flips $`y_S`$ and is not diagonal. E is generally non-Clifford;
its four nonlinear shears must be charged. It is not a free Clifford wall
inside the three-block theorem. Distinct encoded Hadamards commute as
completed operators, but their native schedules share changing wires. No
parallel implementation of their product follows from that commutation.

## 3. A retained-outcome feedback word

Let $`\Omega=[r]`$, $`d=2^w`$, and let C,A,B be three arbitrary w-qubit
registers. The complete dirty Choi word from the linked proof has action

```math
\mathcal T|c,a,b\rangle
 =d^{-1}\sum_{t,y}(-1)^{a\cdot y+t\cdot b}
       |t,c+b+k(y),y\rangle.
                                                               \qquad(4)
```

Call its output registers t,u,y. Use the paid top encoded Hadamard
$`E_\Omega(t)`$ on the retained Fourier outcome t, then feed t into a
second quadratic query on u:

```math
J=Q_k(t;u)E_\Omega(t)\mathcal T.
```

This is a specified nonmonomial feedback word, with genuine key mixing
between nonlinear queries. Its complete probe action is

```math
J^\dagger Z_{u,\Omega}J
 =Z_{c,\Omega}\bigl(H_A D_{k_\Omega}(A)H_A\bigr)\otimes I_B.
                                                               \qquad(5)
```

To prove it, first use
$`Q_k^\dagger Z_{u,\Omega}Q_k=Z_{u,\Omega}D_{k_\Omega}(t)`$ and
$`E_\Omega D_{k_\Omega}E_\Omega=X_{t,\Omega}`$. In (4), the latter
translation contributes $`(-1)^{b_\Omega}`$. The u probe contributes
$`(-1)^{c_\Omega+b_\Omega+k_\Omega(y)}`$. The two old-b phases cancel,
leaving (5) after the actual A Fourier transform. Thus every B input and
reference correlation is included, rather than discarded as a Bell outcome.

The target is the residual phase

```math
\Xi_r(c,a)=(-1)^{\lambda(f(c+k(a)))}.
```

At $`c=0`$ it is exactly $`Z_{a,\Omega}`$. The A factor in (5) is
$`X_{a,\Omega}`$ times an operator on the other A coordinates, so it
anticommutes with that target. The uncalibrated derivative therefore has
operator error at least $`\sqrt2`$.

### Exact calibration does not recover the missing key response

Put $`L_A=H_AB_\Omega(A)`$. Since
$`D_{k_\Omega}=B_\Omega Z_\Omega B_\Omega`$, (5) gives

```math
(JL_A)^\dagger Z_{u,\Omega}(JL_A)
       =Z_{c,\Omega}Z_{a,\Omega}\otimes I_B.              \qquad(6)
```

This is exact on the full zero-key sector. For $`r\ge2`$, choose
$`c=e_i`$ and $`a=e_{\Omega\setminus\{i\}}`$. Then
$`f(c)=c`$, $`k(a)=a`$, and

```math
\lambda(f(c+k(a)))=\lambda(c+a+ca)=1,
\qquad c_\Omega+a_\Omega=0.
```

The calibrated derivative and target have opposite signs. Both are unitaries,
so the complete operator error is exactly two, for every B input. The same
witness persists as r grows. At $`r=1`$, (6) does equal the residual phase.

The source $`W=(JL_A)^\dagger`$ need not return B separately; its completed
derivative does return B and all private work. The failure is the lost
dependence on the non-top c coordinates. Reopening this word requires a
changed feedback or readout retaining that dependence, not a more accurate
implementation of its existing pieces.

### Complete native cost of the calibrated trial

Let $`t_k,g_k,d_k,h_k`$ be common forward/actual-inverse bounds for the paid
quadratic query on w coefficients, with $`g_k`$ counting every native gate.
Put $`a=2^{r-1}-1`$ and $`\pi_a=a\bmod2`$. Use the reduced Choi word,
which has one quadratic query and at most $`9w`$ additional Clifford gates.
The later query contributes another copy. The top mixer and calibration use
three $`B_\Omega`$ shears, one physical top H, and one full A-Hadamard layer.
Thus valid common bounds are

```math
\begin{aligned}
T(W)&\le2t_k+18a+3\pi_a,\\
D_T(W)&\le2d_k+12\le92,\\
G_{\rm all}(W)&\le2g_k+10w+48a+3\pi_a+16,\\
h_W&\le w+h_k,\qquad a_{\rm clean}=0.
\end{aligned}                                               \qquad(7)
```

Here $`h_W`$ excludes the principal C,A inputs and includes the arbitrary B
register. The private query pool can be reused after each complete query;
the local mixer and calibration need no private work. The word is exact,
and its native inverse is the actual reverse with the stated phase reductions.
It meets the relaxed count and width budgets but fails the operator target
by (6); pricing the circuit therefore does not create a qualifying source.

### Feeding both retained labels changes the work-return problem

A concrete repair adds u into t immediately before the last query:

```math
J_+=Q_k(t;u)\mathrm{CX}(u;t)E_\Omega(t)\mathcal T.
```

Its query consumes $`t+u`$. Write $`q=q_\Omega`$ and define the fixed
linear complement map on augmentation coefficients by

```math
(R(v))_S=v_{\Omega\setminus S}
\quad(\varnothing\ne S\ne\Omega),\qquad (R(v))_\Omega=0.
```

Quadratic polarization gives
$`q(t+u)=q(t)+q(u)+\lambda(tu)`$ and
$`\lambda(tu)=t\cdot R(u)`$. The output probe, pulled back through the
query and the encoded mixer, becomes exactly

```math
E_\Omega(t)\bigl[Z_{u,\Omega}D_{k_\Omega}(t+u)\bigr]E_\Omega(t)
       =X_{t,\Omega}(-1)^{q(u)+\lambda(tu)}.
```

The top mixer fixes the other t coordinates, so neither remaining phase
changes in this step. Undoing the t Fourier transform converts the bilinear
phase into $`b\mapsto b+R(u)`$. Undoing the Choi query and CNOT then shifts
c by the same vector. Explicitly, for $`v=c+b+k(a)`$, let

```math
\mathcal K|c,a,b\rangle
 =(-1)^{b_\Omega+q(v)}
       |c+R(v),a,b+R(v)\rangle.                            \qquad(8)
```

This is a Hermitian signed permutation: v and $`b_\Omega`$ are invariant
under its simultaneous shifts. The exact pullbacks are

```math
J_+^\dagger Z_{u,\Omega}J_+=H_A\mathcal K H_A,
\qquad
(J_+L_A)^\dagger Z_{u,\Omega}(J_+L_A)=\mathcal K.           \qquad(9)
```

For the second identity, the remaining two $`B_\Omega(A)`$ factors cancel:
they change only the top coordinate of $`k(a)`$, which neither q nor R uses.
Every original C,A,B input remains in (8); no outcome has been initialized
or discarded. The changed word restores dependence on the full key through
an explicit motion of the original dirty B register.

For every $`r\ge1`$, take $`c=b=0`$ and $`a=e_\Omega`$. Then
$`v=e_\Omega`$ and $`q(v)=R(v)=0`$, so (8) has sign +1, whereas
$`\Xi_r(0,e_\Omega)=-1`$. The complete calibrated error is again exactly
two, now already on the zero-key sector. This repair adds w CNOTs to (7)
and changes none of its T or width bounds.

The first word returns its dirty bank but loses the desired key response;
the repair introduces key-dependent bank motion without the target phase.
Section 5 cancels that motion exactly, but exposes a different inverse-coordinate
phase. Preserving the required forward phase remains unpaid. These specified
failures do not exclude other feedback words.

## 4. Evidence and remaining source question

The finite fixtures compare complete encoded-H columns with the independent
HRT permutation, compile the literal four-band batches and actual inverses,
and check the feedback identity and calibrated witness. They support the
conventions and resource schedules; the displayed arguments establish the
all-size statements.

An individual local mixer is now paid. A joint source must still satisfy the
complete residual-probe identity, or a different sufficient accepted-Gram
contract, with sublogarithmic depth and the simultaneous count, width and
accuracy bounds. Serially applying all local mixers is not a faster source.
Neither the component nor this failed feedback word changes R96.

<a id="complete-feedback-motion-repair"></a>

## 5. A complete motion repair exposes the inverse phase

The motion in (8) has a direct cancellation. Define the returned quadratic
query and Clifford bank addition

```math
P=Q_k(A;C)\,\mathrm{CX}(B;C),\qquad
P|c,a,b\rangle=|c+b+k(a),a,b\rangle.
```

These two additions commute and are involutions, so $`P=P^\dagger`$.
On the transformed registers define

```math
M|v,a,b\rangle=(-1)^{b_\Omega+q_\Omega(v)}
                 |v,a,b+R(v)\rangle.
```

M is a fixed Clifford: one Z on $`b_\Omega`$, complementary-pair CZs
on v, and the linear CNOT shear $`R(v)`$ into B. Its phase is unchanged
by that shear because $`R(v)_\Omega=0`$. Substitution in (8) proves
the complete operator identity

```math
\mathcal K=PMP.                                         \qquad(10)
```

Thus the feedback probe itself has a direct compiler with two actual
$`Q_k`$ occurrences and $`O(w)`$ Clifford gates. It needs zero clean
inputs and only the query's private pool, with common forward/actual-inverse
T-count at most $`2t_k`$ and T-depth at most $`2d_k\le80`$. This is
a compiler for $`\mathcal K`$, not for the desired residual phase.

Let $`C_R|v,a,b\rangle=|v,a,b+R(v)\rangle`$ and put $`L=PC_RP`$.
Then L is exactly the unsigned motion of $`\mathcal K`$; both are
involutions and commute. Consequently

```math
\mathcal K L=D_{b_\Omega+q_\Omega(c+b+k(a))}.
```

Here $`D_h`$ denotes the diagonal sign $`(-1)^h`$. Polarization gives
$`q(z+b)=q(z)+q(b)+\lambda(zb)`$. Multiplying the last display by
$`Z_{b_\Omega}D_{q_\Omega(b)}D_{\lambda(b(c+k(a)))}`$ therefore
removes B completely and leaves $`D_{q_\Omega(c+k(a))}`$. These are
paid corrections: the bilinear phase is Clifford after conjugation by
$`Q_k(A;C)`$, and every query is actually reversed. The resulting phase
also has the shorter direct word $`Q_k(A;C)D_{q_\Omega(c)}Q_k(A;C)`$.

Adding the known top-coordinate sign yields the natural fully returned proxy

```math
\begin{aligned}
\mathcal P_{\rm inv}
 &=Q_k(A;C)D_{k_\Omega(c)}Q_k(A;C),\\
\mathcal P_{\rm inv}|c,a,b\rangle
 &=(-1)^{k_\Omega(c+k(a))}|c,a,b\rangle.
\end{aligned}                                             \qquad(11)
```

Its middle is Clifford because $`k_\Omega(c)=c_\Omega+q_\Omega(c)`$.
It has the same two-query T-count/depth bounds as (10), with no B bank
needed. Every C,A input and query helper returns; this is a full operator
identity, including arbitrary external references.

The target instead has exponent $`f_\Omega(c+k(a))`$. At $`r=1,2`$,
$`f=k`$, and (11) does match it. For every $`r\ge3`$, choose
$`a=0`$ and $`c=\sum_{i=1}^r e_i`$. No two supported singleton terms
partition $`\Omega`$, whereas the product of all singleton factors does:

```math
k_\Omega(c)=0,\qquad f_\Omega(c)=1.
```

Thus (11) has complete operator error exactly two at every such size.
Work return is now paid; the remaining discrepancy is the forward versus
inverse coordinate, not an uncancelled borrowed outcome.

There is a broader but explicitly restricted repair boundary. Suppose a
completed unitary preserves A and, on each computational sector $`A=a`$,
is Clifford on all remaining physical wires. This includes any composition
of $`\mathcal K`$ and interlayers with that same property, allowing arbitrary
Clifford mixing on C,B and arbitrary private work. Its error against
$`\Xi_r\otimes I`$ is at least $`1/\sqrt2`$ for $`r\ge3`$.

Indeed, at $`a=0`$ the target is $`D_{f_\Omega(c)}`$. Conjugating the X
on singleton coordinate $`c_{\{1\}}`$ gives a signed flip whose sign
contains the monomial $`\prod_{i=2}^r c_{\{i\}}`$ and is not affine.
Its distance from every Hermitian Pauli is at least $`\sqrt2`$: a
different flip support gives orthogonal basis outputs; the same support
has either imaginary Pauli phases or a real affine sign that disagrees
somewhere. A Clifford conjugate of X is Pauli, while conjugation changes
by at most twice the unitary error. This proves the stated floor even
with arbitrary private inputs. Mixing A or using non-Clifford conditional
bank dynamics leaves the premise. Neither this boundary nor the failure
of (11) is an unrestricted native-depth lower bound.

<a id="pair-star-hadamard-fusion"></a>

## 6. Simultaneous encoded Hadamards on an intersecting pair family

Let $`\mathcal A`$ be a family of two-element subsets of the r algebra
generators. All $`w=2^r-1`$ coefficient inputs remain arbitrary. Using
the local shears from Section 1, put

```math
B_{\mathcal A}=\prod_{S\in\mathcal A}B_S,\qquad
C_{\mathcal A}=\prod_{S\in\mathcal A}C_S,\qquad
z(y)=\sum_{S\in\mathcal A}y_Se_S,\qquad
g_z=\prod_{S\in\mathcal A}(1+y_Se_S).
```

Each $`C_S`$ fixes every singleton and pair coordinate, including all
other selected controls. Thus the $`C_S`$ commute, their product is an
involution, and its complete action is $`C_{\mathcal A}(y)=g_z y`$.
The $`B_S`$ also commute. Logical commutation alone does not give a
native schedule for either product.

For a selected pair S, direct conjugation gives

```math
C_{\mathcal A}X_SC_{\mathcal A}:\quad
y\longmapsto(1+e_S)y+e_Sg_z.                            \qquad(12)
```

Indeed, after the middle flip the selected pair word changes from z to
$`z+e_S`$, so its final multiplier is $`g_z(1+e_S)`$. The desired
$`FX_SF^\dagger`$ has the same action with the last term replaced by
$`e_S`$. Their exact discrepancy is $`e_S(g_z+1)`$.

Suppose every two members of $`\mathcal A`$ intersect. Then this
discrepancy vanishes for every selected S. Also $`B_{\mathcal A}`$
commutes with each selected X, while its Z image is
$`Z_SD_{y_i y_j}`$ for $`S=\{i,j\}`$. The latter equals
$`FZ_SF^\dagger`$ and is unchanged by $`C_{\mathcal A}`$.
Consequently $`U_{\mathcal A}=C_{\mathcal A}B_{\mathcal A}`$ has
the same X and Z images as F on the whole selected matrix algebra.
For $`H_{\mathcal A}=\prod_{S\in\mathcal A}H_S`$, this proves

```math
FH_{\mathcal A}F^\dagger
 =C_{\mathcal A}B_{\mathcal A}H_{\mathcal A}
       B_{\mathcal A}C_{\mathcal A}.                    \qquad(13)
```

This is a full-space identity with literal phases. It neither initializes
nor prescribes the other coefficient fibers.

### A star has a paid twenty-four-band implementation

Take $`\mathcal A=\{\{i,j\}:j\in J\}`$, with $`k=|J|\ge1`$.
The C product is one quadratic XOR shear. Its controls are the pair
coordinates $`y_{\{i,j\}}`$; its sources exclude i and its targets
contain i. No selected pair coordinate is a target. Thus all its source
and control wires are disjoint from the complete target set, even though
individual terms may share sources or targets. The number of terms and
the number of distinct targets are, respectively,

```math
E=k(2^{r-2}-1),\qquad
h=2^{r-1}-2^{r-1-k}-k.                                \qquad(14)
```

For h, count subsets containing i and at least one j, then exclude the k
selected pairs. Hadamards on these h targets turn the shear into a cubic
phase with E occurrences. The [returned-dirty cubic compiler](DIRTY_CUBIC_PHASE_COMPILER.md#1-a-complete-diagonal-compiler)
pays it in eight T bands, $`8E`$ T gates, $`16E+2h`$ total native
gates and E arbitrary helpers. Shared logical controls are included.

The B product is cheaper: after Hadamards on its k targets it is a
shared-root CCZ batch, with root $`y_i`$ and disjoint pairs
$`(y_j,y_{\{i,j\}})`$. Section 2's schedule pays four T bands,
$`6k+(k\bmod2)`$ T gates and at most $`12k+3`$ Clifford gates,
including those target Hadamards, without helpers.

Using these schedules in (13) gives common forward/actual-inverse bounds

```math
\begin{aligned}
D_T&\le24,\qquad T\le16E+12k+2(k\bmod2),\\
G_{\rm Cliff}&\le16E+4h+25k+6,\\
G_{\rm all}&\le32E+4h+37k+2(k\bmod2)+6,\\
w_{\rm extra}&\le E,\qquad a_{\rm clean}=0,
\qquad\epsilon=0.
\end{aligned}                                             \qquad(15)
```

The private pool is reused only after each completed C shear returns it.
The actual reverse flips every native phase and reduces positive-S powers
modulo four as in Section 2; (15) includes that reverse. The central
Hadamards cost k Clifford gates. Empty shears can be omitted, and for one
selected pair the sixteen-band helper-free construction remains available.
These are simultaneous native bounds, not a claim that separately emitted
local Hadamards can run concurrently.

### Disjoint pairs obstruct the same full-space regrouping

Equation (12)'s discrepancy need not vanish for disjoint pairs. For
$`\mathcal A=\{\{1,2\},\{3,4\}\}`$, compare (13)'s right side
with the true encoded Hadamard on input zero. Both have four equally
weighted pair labels. At the label where both pair bits are one, the true
output also has $`y_{1234}=1`$, whereas the proposed regrouping has it
zero. Their squared column distance is therefore $`1/2`$.

For all six pairs on four labels, the true output is uniform over their
64 pair words t and has

```math
y_{1234}=t_{12}t_{34}+t_{13}t_{24}+t_{14}t_{23}.
```

The regrouped word sets that coordinate to zero: the singleton values
vanish and $`g_t t=t`$ on four labels. The displayed Pfaffian is one
for 28 pair words, giving squared column distance $`7/8`$. Extra
generators may stay zero in both witnesses.

These failures concern the full encoded-Hadamard identity. When the pairs
exclude the dummy generator, the [weaker central probe source](COHERENT_CENTRAL_TRANSPORT.md#weak-pair-gauge-source)
can tolerate motion in the other coefficient fibers. Its correctness is
a separate complete-probe identity. The star compiler does not yet supply
a sublogarithmic schedule for all pairs or change the general frame bound.

<a id="cubic-graph-feedback"></a>

## 7. Joint feedback after a cubic phase

Can two asymmetric Bell outputs be mixed coherently and decoded before
the masks are restored? The following test allows arbitrary Clifford
mixing of **all** their labels at a fixed address, including interference
between different Fourier outcomes. It bounds the degree of a visible
bit even when the circuit consumes the address-dependent state and
returns no helpers at its output.

### Physical trial and scope

Use the [returned-indicator problem](NORMALIZED_INDICATOR_TRANSFER.md#bilinear-recovery-and-a-test-for-asymmetric-masks)
with p public bits x. In (4), apply Hadamards to u. In coordinates
$`(y,v,t)`$ the column is exactly

```math
 2^{-3w/2}\sum_{y,v,t}
 (-1)^{v\cdot k(y)+a\cdot y+(c+b)\cdot v+b\cdot t}|y,v,t\rangle .
```

All Fourier labels $`(a,c+b,b)`$ are free on arbitrary dirty inputs.
The phase $`v\cdot k(y)`$ is cubic. Two copies on disjoint dirty
registers give the sum of their cubics. After this preparation try
an arbitrary sequence of fixed Clifford mixers and address-dependent
quadratic sign rounds. For instance, between full Hadamard walls use

```math
 (-1)^{\sum_i x_i\left(
 [y_1 v_2]_{\Omega\setminus\{i\}}
 + k_{\Omega\setminus\{i\}}(y_2+v_1)\right)}
```

with $`\Omega=[p+1]`$. The brackets take a coefficient of the
squarefree ring product. Decode the resulting raw bits jointly by a
binary bilinear map into an old output bank, allowing all linear and
constant terms. Each initial query, the displayed address coupling
and the final quadratic XOR use fixed-depth cubic sign batches with
private dirty masks. Even a dense bilinear decoder and fixed Clifford
walls fit singly exponential volume on these banks by ordinary
elimination. This is a physical circuit, with no projection onto a
chosen Bell outcome. It fails at growing p for the reason below.

### Degree bound on the zero label

More generally let h be any fixed Boolean polynomial of degree at most
three on m bits. Write $`D_h|y\rangle=(-1)^{h(y)}|y\rangle`$.
Use graph columns

```math
 |\psi_a\rangle=D_h H^{\otimes m}|a\rangle\otimes|0\rangle_S
```

with every a allowed. The spectator register S can include external
clean inputs and a fixed zero test column of other dirty inputs.
Let $`K_x`$ be the readout sign pulled back to these columns. Assume

```math
 \|K_x|\psi_a\rangle-(-1)^{f(x,a)}|\psi_a\rangle\|
 \le 2\epsilon,\qquad \epsilon\le1/64 .
```

This follows for a visible output bit of a consuming isometry at
error $`\epsilon`$ by conjugating its Z by the actual circuit.
Suppose $`K_x`$ consists of fixed native Clifford walls with literal
phases and r diagonal Boolean sign rounds, quadratic in the work
with coefficients affine in x.
Then $`\deg_x f(x,0)=O(r+1)`$, uniformly in all widths.
For a quadratic output test after l such rounds the pulled-back
word uses at most $`2l+1`$ rounds. Affine label offsets are allowed
by conjugating the readout with the corresponding Pauli Z word.

We use one quantitative consequence of the
[Gaussian scalar proof](GAUSSIAN_SCALAR_LOOP_OBSTRUCTION.md#3-literal-zero-column-return-makes-the-path-form-nonsingular).
For rounds whose coefficient degrees sum to B, a literal zero-column
sign at error below $`\sqrt{2-\sqrt2}`$ has degree at most
$`6(B+1)`$. Indeed realification preserves the real sign rounds and
rounds the column exactly by the stabilizer gap. Fixed Clifford
walls give constant coefficients. The path quadratic and its scalar
term have degree at most B, and each suffix symplectic matrix has
degree at most B by multiplication. Hence the two-marker formula
bounds the inverse polar entries by $`2B`$. The second characteristic
coefficient of the inverse polar times the path matrix has degree
at most $`2(2B+B)`$. The empty path has just its scalar term.
Fixed input and output Clifford basis changes are free in this degree
argument only.

Let R be the radical of the cubic part, namely the directions u
for which $`h(y+u)+h(y)`$ is affine in y. This is a linear subspace.
Choose fixed linear coordinates $`y=(q,z)`$ with z along R. Every
cubic monomial involving z vanishes, since a derivative in its z
coordinate would retain the corresponding quadratic term. Absorb
the degree-at-most-two remainder into the fixed Clifford walls by
conjugation. We can thus take h to depend only on q. This coordinate
change permutes all Fourier labels linearly and fixes label zero.

Write $`\sigma_a=(-1)^{f(x,a)}`$. For each q coordinate i, the Pauli

```math
 P_i=K_x^\dagger Z_i K_x Z_i
```

satisfies $`\|(P_i-\sigma_0\sigma_{e_i})|\psi_0\rangle\|\le4\epsilon`$
by comparing the zero and $`e_i`$ columns. Its expectation therefore
has modulus greater than $`1/\sqrt2`$. It cannot flip any spectator.
Up to a fourth root of unity the expectation is the uniform average
of the binary sign with exponent

```math
 h(y+u)+h(y)+v\cdot y
```

for the X and Z labels u,v on the graph. A nonconstant quadratic sign
has average of magnitude at most one half, by its alternating polar
rank or linear cancellation. Hence u belongs to R, and then $`v=0`$
because h is independent of z. The phase is exactly
$`\sigma_0\sigma_{e_i}=(-1)^{t_i(x)}`$ by the norm bound.

In particular $`P_i`$ has this sign on **every**
$`|q\rangle|+\rangle_R|0\rangle_S`$. On the all-plus graph input
without $`D_h`$, the Gaussian scalar bound applied to $`P_i`$
therefore gives $`\deg t_i\le 6(2r+1)`$. Since
$`K_x^\dagger Z_i K_x=P_i Z_i`$, the output of K on each of these
q slices has first label exactly $`q+t(x)`$. Its other registers
can still mix. The two cubic phases now reduce on the required column to

```math
 D_h K_x D_h |+^m,0_S\rangle
   = K_x D_{h(q+t(x))+h(q)} |+^m,0_S\rangle .
```

The extra phase is quadratic in q, with coefficient degrees at most
$`18(2r+1)`$ in x. The right side is within $`2\epsilon`$ of the
literal sign $`\sigma_0`$ on the same input. A second application of
the Gaussian bound proves the claim. Only the quotient by the radical
was forced to translate. No diagonal or monomial behavior on the
remaining wires was used.

### A bank of unavailable input labels

The same bound holds when a ranges over a fixed linear subspace and
the cubic part vanishes on its annihilator U, provided the sign
comparison holds in operator norm on the span of the available
columns. This stronger norm follows from the consuming contract.
For example, in $`v\cdot k(y)`$ either the v or the y Fourier labels
can be fixed to zero while the others remain arbitrary.

Split coordinates as $`(q,b,z)`$ with z along R, b along a complement
of $`U\cap R`$ in U and q completing the space. Absorb the quadratic
part as before. All Fourier labels $`(a,0,0)`$ are available. The same
Pauli test for q coordinates forces the translation t and its degree
bound. On these labels $`P_i`$ always has sign $`(-1)^{t_i}`$ since
it shifts only z and fixes spectators on their zero input. Comparing
each pair of neighboring labels therefore gives
$`\sigma_{(a,0,0)}=\sigma_0(-1)^{t\cdot a}`$.

Uniformly superpose these labels in the operator comparison. With
$`|\chi_q\rangle=2^{-|b|/2}\sum_b(-1)^{h(q,b)}|b\rangle`$ the result is

```math
 K_x|0,\chi_0,+_R,0_S\rangle
 \ \approx_{2\epsilon}\ \sigma_0|t,\chi_t,+_R,0_S\rangle .
```

Both b phases are quadratic in b because the restriction to U has
degree at most two. Preparing the input and reversing the indicated
output preparation in this comparison adds fixed Hadamards, an X shift
by t and quadratic sign rounds with coefficient degrees $`O(r+1)`$.
The scalar bound again applies. This step uses no choice or conditioning
on a measured label.

### Consequences and boundary

For the joint trial the decoded coordinate at address $`1^p`$ on
zero old bank must be $`\prod_i x_i`$. Thus $`r=o(p)`$ is impossible
in this architecture. For two **separately** visible outputs use the
bound on each bit at zero work. A bilinear decoder adds their degree
bounds. Even a degree $`p^{o(1)}`$ [polynomial decoder](POLYNOMIAL_OVERHEAD_INDICATOR_FUSION.md#parallel-block-fusion)
fails for $`r=p^{o(1)}`$. For the joint trial only the final quadratic
readout needs a deterministic ideal label.

This argument counts the specified rounds, not unrestricted native
T-depth. It requires the available graph labels used in the Pauli
tests or the stated restriction on missing labels. A further nonlinear
interaction that makes the pulled-back readout non-Clifford need not
obey the proof. Other input codes require their own analysis.

The [bounded replay](../../scripts/certificates/indicator_transfer/verify_cubic_feedback.py)
checks two-shift examples, coherent mixing on the radical and an
asymmetric two-bank Clifford mixer. The latter leaks squared norm
$`15/32`$ out of each graph column. Dressing that mixer with the cubic
sign restores graph diagonality but takes a Pauli outside the Pauli group.
