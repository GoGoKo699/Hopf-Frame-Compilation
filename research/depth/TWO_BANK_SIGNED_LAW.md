# Signed endpoint laws for two arbitrary native T banks

A polynomial-size signed description of the two-bank endpoint law raises
the worst-case floor to **seven native T layers for phase-dressed complex
frames** and **six for real frames** at initialized-isometry error 1/64.
The floors apply for sufficiently large n, even with arbitrary finite
width and elementary gate counts. The [general O(log n) upper bound](ALL_PRECISION_LINEAR_DEPTH.md)
uses the simultaneous square-root width and T-count and linear Clifford
count. The optimal asymptotic order remains open.

**Signed-law theorem.** Take two physical, possibly partial, native T
or T† layers with arbitrary fixed Clifford interlayers. On each end,
dress a commuting Pauli family by one native T layer. The resulting
paired Choi correlations on ℓ probe coordinates admit an entrywise η
record of size poly(ℓ+1, 1+log₂(1/η)) bits for 0<η<1, of fixed absolute
degree independent of physical width. The input Pauli list may include
the actual clean Z. The record retains the signed correlations.

The proof combines [physical two-bank geometry](two_bank_signed/GEOMETRY.md),
[even syndrome classes](two_bank_signed/SYNDROME_PARITY.md) and a
[width-independent Gaussian overlap record](two_bank_signed/SIGNED_GAUSSIAN.md).
The decoder is an analytical counting argument.

## 1. Charts and significant basis

Complete the two axis spans to paired Lagrangians as in
[the completed charts](two_bank_signed/GEOMETRY.md#completed-axis-charts). The middle Choi ket is
flat on affine L, with direction consisting of a duplicated common core and independent residual
shifts U_P,U_Q. In the two completed physical axis charts f is the sum of the active unary
weighted-cubic phases and the fixed Clifford chirp. Each U_i is supported only in the active
coordinate positions of its bank. Let pi_i map physical shifts to the common core and have kernel
U_i. For a common core covector w, the physical support check uses $`\pi_P^{\mathsf T}w`$ and
$`\pi_Q^{\mathsf T}w`$ as its two Z labels.

Fix threshold eta0 and $`t=1+\log_2(1/\eta_0)`$. Choose a basis of independent significant labels
spanning all significant labels. For each half i and selected y, B_i(y) is the true symmetric
Fourier block of the physical involutory Clifford probe, and $`V_i(y)=\mathrm{im}\,B_i(y)`$. Let E_i
be the sum of V_i(y) across the chosen basis. Since the symplectic action is affine-linear in y, the
actual Fourier image at any label in the chosen span is contained in E_i. Its own computational
quotient modulo E_i is exactly invariant under the physical Clifford representation. Indeed Z checks
in E_i^perp are pulled back into the same check space by the group law, since they have no X image
at any label in the span. The resulting quotient action is affine and its coefficients and phases
are functions of bounded degree in the formal probe bits, from the one-bank Gaussian program.

## 2. All core Fourier motion lies near a paired cubic radical

For a selected y, the [support-check twirl](two_bank_signed/GEOMETRY.md#support-check-twirl) gives a
co-small subspace of core check covectors w. Their paired Fourier translations

```math
v(w)=(B_P\pi_P^{\mathsf T}w,\,B_Q\pi_Q^{\mathsf T}w).
```

lie in Ldir, and their image D_y obeys `T_f(D_y,X_y,X_y)=0` for X_y of codimension O(t) in Ldir.
Both losses in the check domain are O(t).

The subspace of D_y consisting of pure residual shifts has dimension O(t). Let $`v=(u_P,u_Q)`$ be in
this kernel. Restrict this subspace so `(u_P,0)` and `(0,u_Q)` lie in X_y; each costs at most codim
X_y because these are vectors of Ldir. Testing the cubic tensor with `(v,(u_P,0),x)` and arbitrary x
in X_y gives $`u_P\cdot x_P=0`$. This is the repeated-index unary tensor contribution on the P side.
The other side vanishes, the Clifford chirp has no third tensor, and u_P has no inactive
coordinates. The P projection of X_y has codimension O(t) in its entire physical computational space
since the P projection of Ldir is full. Therefore the possible u_P have dimension O(t). The Q test
is the same. Adding back the initial two codimension losses proves the assertion for the full
residual kernel of D_y.

For either i, the dimension of D_y is at least
$`\mathrm{rank}(B_i\pi_i^{\mathsf T})-O(t)=\dim(\pi_i V_i(y))-O(t)`$, by symmetry and the co-small
check restriction. Since the residual kernel is O(t), the *common core projection* of D_y has
codimension O(t) in each $`\pi_i V_i(y)`$. In particular D_y captures the core motion from all
Fourier columns, not just the core-to-core block.

Set $`X=\bigcap_y X_y`$. Define $`F_{\mathrm{core}}=\sum_y(D_y\cap X)`$. It is contained in
$`L_{\mathrm{dir}}\cap (E_P\oplus E_Q)`$, inside X, and $`T_f(F_{\mathrm{core}},X,X)=0`$.
Intersecting each D_y with X before summation costs at most codim X, so the common core image of
F_core misses at most $`\mathrm{poly}(\ell,t)`$ dimensions in each pi_i E_i.

## 3. All residual motion lies near one fixed quadratic fiber

Use [the syndrome-parity lemmas](two_bank_signed/SYNDROME_PARITY.md) on each side to get a fixed
subspace H_i inside U_i of codimension $`\mathrm{poly}(\ell,t)`$, after intersection across the
significant basis. A vector in H_i is constant on every nonzero syndrome type class (types are
coordinate functionals on H_i), and zero on the identically zero class. For each basis y, the
active-input part of B_i(y) has projection to the parities of those nonzero classes of rank
$`\mathrm{poly}(t)`$. This is the conclusion of the one-bank robust normalizer, four-sum passage,
approximate involution matching, and low-rank type isolation there, prior to any inactive-column
addendum. Thus the true active-input Fourier image has a co-small subspace A_i(y) with all these
class parities even. Keep the subspace of the true image, not the modified representative columns
from the proof. For any a in A_i(y) and u,u' in H_i, the active unary cubic tensor is zero on
(a,u,u'), since each type contributes the corresponding two constant bits times the even sum over a.
The first argument a need not be pure residual.

For the inactive-input columns on side i, every inactive completed axis lies in the common
Lagrangian, hence is the side i covector of a support check. Its inactive-column span is contained
in the side i projection of the full support-check translation image. Passing to D_y and then D_y
intersect X loses only O(t+codim X) dimensions, including on those inactive columns by taking
intersections in the covector domain and in the paired translation space. Thus the sum of the active
good spaces and the side i projection of F_core is co-small in the true summed E_i. Keep this sum
before imposing pure residual motion, so that residual directions created by cancellation of large
core components are counted.

Let W_i be the intersection of that sum with H_i and with the pure residual side i vectors whose
embeddings lie in X. It misses at most $`\mathrm{poly}(\ell,t)`$ dimensions in the entire
$`E_i\cap U_i`$. For three vectors of W_i write the first as $`a+\mathrm{pr}_i d`$, with a from the
summed active good spaces and d in F_core. Its a part vanishes in the unary tensor against the two
residual H_i arguments by the even class property. The $`\mathrm{pr}_i d`$ contribution vanishes by
using the full d as first argument of the paired tensor and the other two arguments as pure side i
vectors in X. The other bank's unary tensor is zero on those pure tests. Thus W_i has zero cubic
tensor on its triple product.
Finally put $`F=F_{\mathrm{core}}+(W_P\oplus W_Q)`$. This is inside
$`E=L_{\mathrm{dir}}\cap(E_P\oplus E_Q)`$. Since F_core covers the common core images up to small
codimension, and the W_i cover the pure residual kernel of E's core projection up to small
codimension, we get $`\dim(E/F)=\mathrm{poly}(\ell,t)`$. Also `T_f(F,F,F)=0`. Terms with any
argument in F_core vanish because $`T_f(F_{\mathrm{core}},X,X)=0`$ and F⊂X. The remaining terms
vanish by the W_i tensor conditions and the separated unary phases. Repeated-argument tests are
included. This is the fixed large stabilizer fiber needed by the signed decoder.

## 4. Fixed normalized fibers and signed moment net

Take linear affine-label coordinates `(u,w,z)` on L, with z spanning F, w spanning a complement to F
in E, and u spanning a complement to E in Ldir. The dimension of w is polynomial in ell,t.
Equivalently u records the image of the map from L to the two physical computational quotient labels
modulo E_P and E_Q. The kernel of this map is precisely E. Therefore u fixes both quotient labels
independently of w,z. For every actual probe in the selected label span, apply the affine
deterministic quotient updates from Section 1 separately on the two halves. The result determines
the output u' if it is in the affine image of L, and otherwise the transition is zero. Membership
and inverse coordinate chart are fixed affine linear operations on this pair of quotient labels. No
intermediate code or support postselection is made.

At fixed u,w, the normalized ket on the z fiber is flat with weight $`\omega^{f(u,w,z)}`$ and has
weighted quadratic phase in z, since `T_f(F,F,F)=0`. This does not require T_f to vanish with two
other arguments outside F. The weighted quadratic coefficients when u,w are formal parameters have
bounded Boolean degree, by finite difference expansion of the original weighted cubic polynomial.
Track the constant phase separately. On each fiber use the exact normalized ket

```math
|\psi_{u,w}\rangle=2^{-\dim(F)/2}\sum_z\omega^{f(u,w,z)}|u,w,z\rangle.
```

Prepare it by a fixed embedding of F into L, Hadamards, and the programmed Clifford chirp. Let
Gamma(u,w) prepare the ket with its known constant scalar $`\omega^{f(u,w,0)}`$ factored out. Write
G_y for the actual separated paired probe including the input transpose. Its normalized fiber matrix
element is

```math
A(y,u,w,w')=\omega^{f(u,w,0)-f(u',w',0)}
\langle 0|\Gamma(u',w')^\dagger G_y\Gamma(u,w)|0\rangle.
```

Use the true adjoint for the output prep. If the quotient labels do not lie in the image of L, set
this matrix element to zero. For each u the moment sum is exactly
$`2^{-\dim w}\sum_{w,w\prime} A(y,u,w,w\prime)`$, followed by the uniform average over u. Thus its
conditional absolute bound is $`2^{\dim w}`$, independent of q and of all Fourier ranks. Tracking
the weighted cubic constants and the Gaussian word's literal eighth-root phase preserves the signed
physical sum.

Choose a single affine sample of the uniformly averaged u labels. Uniformly choose a binary affine
map from a k-bit seed to the u-coordinate space. Its values at distinct seeds are pairwise
independent and uniform, even if the chosen linear part is singular. The per-u normalized sum has
complex modulus at most 2^dim w, so the mean-square error of the sampled estimate of one label is at
most 2^(2 dim w−k). An error threshold eta0 and a union bound over the at most 2^ell labels
therefore suffice with k=O(ell+dim w+log(1/eta0)). Substitute this sampled affine map into the prep,
output quotient update and membership checks. The coefficients of all resulting formal Gaussian
rounds and exact scalar factors depend with bounded degree on the few variables (probe bits, seed,
w,w'). Store coefficient lists for the explicitly sampled classical phases and the feature row span
for membership tests. Apply the [signed Gaussian vacuum record](two_bank_signed/SIGNED_GAUSSIAN.md)
to the actual conditional transition, at tolerance O(eta0 2^(-dim w)), and retain its literal sign.
Summation gives entrywise O(eta0) accuracy. Labels outside the selected span may be set to zero
because none there are significant. Adjusting eta0 by a fixed factor proves the stated moment bound.

<a id="depth-floors"></a>

## 5. Depth floors at error 1/64

For a width-q circuit, use the normalized unitary Choi ket analytically.
Choose the two exterior axis Lagrangians and oriented logical stabilizer
lifts as in
[R106, Section 5](CHOI_SIX_LAYER_LOWER_BOUND.md#5-every-five-layer-circuit-supplies-such-endpoint-statistics).
The logical orientation costs O(ℓ²) bits. Let D_j denote the physical
banks in chronological order after transport by the fixed Clifford
interlayers. Pad with empty banks where needed.

**Complex depth six.** Cancel D₁ and D₆ against the chosen exterior
Pauli tests. Dress the two probe families with D₂ and D₅. The remaining
central state is the Choi state of D₄D₃, so the theorem applies with
ℓ=n+4. Choose η=2^(−2ℓ−4). Walsh inversion bounds the total variation
between two true laws with the same record by 2^ℓη. Choose one actual
law per occupied record. This gives a net of vanishing radius and size
exp(poly(n)), independent of q. The fixed-law rejection in
[R106, Section 6](CHOI_SIX_LAYER_LOWER_BOUND.md#random-block-rejection)
holds with probability 1−exp(−Ω(N)) per orientation and representative.
Its exact local certificate and its half-weight treatment of the
arbitrary clean-one sector apply directly. The union bound over the
orientations and records still gives 1−exp(−Ω(N)).

**Real depth five.** Cancel D₅ against the chosen output lifts and use
D₄ as the output dressing. On the input side keep D₁ as the only
needed dressing layer. Before conjugating by D₁, extend the logical
input lift family by the actual clean Z flag. It commutes with the
chosen lifts since they normalize the Choi target code. The flag itself
may anticommute with D₁. The raw paired family has the flag-bit exponent
on the input side and the trivial action of that exponent on the output
side. After conjugation the signed theorem applies to D₃D₂ with ℓ=n+4
for the three-bit real blocks and the additional flag. The normalized
unitary Choi input marginal is maximally mixed, so its clean-zero flag
has exactly probability 1/2. Conditioning true records on this flag
costs at most a factor of two in their TV radius. Apply the
[real three-bit contrast and conditional rejection proof](two_bank_signed/REAL_CONDITIONED_CONTRAST.md).
The same exp(poly(n)) orientation and record count gives a
1−exp(−Ω(N)) exclusion of depth at most five.

The state comparisons use the original initialized-isometry operator
norm, including arbitrary dirty reference inputs and clean leakage.
No physical gates are added by the Choi measurement or by reconstructing
these laws. The conclusion excludes a fixed number of sequential layers.
An additional full-width layer can hold Θ(√N) T gates. A growing-depth
argument requires a way to control additional native banks.

## 6. Reproduction

The previous complex local inequalities retain their
[exact R106 certificate](../../scripts/certificates/choi_six_layer/).
The real proof uses a six-qubit stabilizer enumeration and the signed
Gaussian lemma uses the chronological marker contraction. From the
repository root, run:

```bash
python scripts/verify_choi_six_layer_certificate.py
python -B scripts/certificates/two_bank_signed/verify_gaussian_marker_order.py
g++ -O3 -std=c++17 -Wall -Wextra -Werror scripts/certificates/two_bank_signed/real_local_contrast.cpp -o /tmp/hopf-real-local-contrast
/tmp/hopf-real-local-contrast one-rotation
```

Expected real output: no nonvarying Lagrangian, with visited prefix
counts `1 2352 170393 275402 25368 0 0`. The marker replay checks 403
exact closed real Clifford circuits and 6,032 pairs. The order is later
Z label against earlier X label for markers indexed chronologically.
