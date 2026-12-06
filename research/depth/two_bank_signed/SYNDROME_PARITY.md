# Even syndrome classes for the actual active Fourier columns

[Signed-law theorem](../TWO_BANK_SIGNED_LAW.md) · [Geometry](GEOMETRY.md)

These lemmas identify one subspace of the residual syndrome space at
polynomial codimension. The maps recording the parity of each nonzero
coordinate type on that subspace have polynomial rank on the actual
Fourier columns with active inputs. The codimension and rank bounds are
independent of the physical width.

## 1. Robust unary normalizer

Let D be a diagonal native T bank, F,G Hermitian Cliffords, and $`|\tau(FDGD^\dagger)|\ge\beta`$.
Suppose F's computational Fourier shifts are entirely in D's active coordinates. The unsigned G
action on those actual active Z axes is within rank $`O((1+\log(1/\beta))^2)`$ of a permutation of
the axes, as a map into the full symplectic output space.

Use the matched one-bank chart in [the physical geometry](GEOMETRY.md). Significance gives its
co-small projection and Fourier matching deficits. Lampert gives a co-small subspace of the matched
chart where both active unary cubic tensors agree. Testing vertical vectors as in the physical
geometry proof forces G's total Fourier rank $`O(1+\log(1/\beta))`$, because the common shift space
is active. Here and below co-small means codimension $`O(1+\log(1/\beta))`$. Choose a linear section
of the matched subspace over its input projection. Both its input and output projections are
co-small since the discarded vertical dimension is small.

Contract the equal tensors by any section parameter. The ranks agree, while restricting each
diagonal contraction to the projected subspace loses at most twice the projection codimension from
its active Hamming weight. Thus the two weights differ uniformly by O(1+log(1/beta)). Both
coordinate lists have the same number of terms. Parseval on the difference of their character sums
bounds the sum of squared multiplicity differences by $`O((1+\log(1/\beta))^2)`$. This also bounds
the sum of absolute differences because multiplicities are integers. Match the other characters by a
permutation.

Matched coordinate input-output check functionals vanish on the chosen section, co-small within G's
full support relation. Such a functional vanishes on the full affine direction exactly when G's
conjugation identifies the respective unsigned input and output Z labels. Thus the discrepancy on
matched indices has rank O(1+log(1/beta)); the unmatched coordinates add the asserted bound. This is
a rank estimate, not near equality index by index.

## 2. A fixed matching for the syndrome masks of one probe

Fix significant y, put $`t=1+\log_2(1/\eta_0)`$, and use the Q side. The physical twirl in
[the physical geometry](GEOMETRY.md) gives a density at least $`\eta_0^2/2`$ of h in U_Q for which
the inner Clifford G_h satisfies Section 1 at $`\beta=\eta_0^2/2`$. The ordinary comparison Clifford
has shifts in U_Q, all active. The unsigned G_h is the conjugate by K_y of the product of
transvections on the Q axes selected by h, so depends only on that syndrome. On good h there is a
permutation P_h with $`\mathrm{rank}(G_hE-EP_h)=O(t^2)`$, for E the active-axis embedding. The G_h
form an elementary abelian group whose increments have mutually zero products. Sanders's lemma
supplies H of codimension O(t^4) in U_Q inside four sums of good h. Multiplying actual maps and
approximations extends the same rank bound to all h in H. Denote that bound by r.

Since $`G_h^2=I`$, $`\mathrm{rank}(P_h^2-I)\le 2r`$. Cycles of length >=3 contribute at least half
their length to this rank, so delete them to obtain involutions at O(r) rank cost. For all h,k,
$`\mathrm{rank}((P_h-I)(P_k-I))=O(r)`$ because the actual increments have zero products. This bounds
the number of vertices moved by both involutions to different partners by O(r): test the product on
the second matching's pair sums. Each conflicting edge has a nonzero output column, and each row
hits at most two distinct such columns, one original edge and one transported edge. A row basis then
bounds nonzero edges by twice the rank. The permutation-law defect between $`P_h P_k`$ and
$`P_{h+k}`$ is O(r) in Hamming distance, from the rank bound and the relative-permutation cycle
formula.

Let $`p_{ij}=\Pr_h[P_h(i)=j]`$, symmetric by involutivity, and $`b_i=1-p_{ii}`$. The conflicts give
$`\sum_i(b_i^2-\sum_{j\ne i}p_{ij}^2)=O(r)`$. Approximate composition bounds the sum of absolute
diagonal differences of p and p^2 by O(r). Since

```math
p_{ii}-(p^2)_{ii}=b_i-2b_i^2+\Bigl(b_i^2-\sum_{j\ne i}p_{ij}^2\Bigr),
```

we have $`\sum_i|b_i(1-2b_i)|=O(r)`$. Vertices with b_i<=1/4 have total movement O(r). Discard the
O(r) remaining vertices with $`|b_i-1/2|\gt 1/16`$ or $`b_i-\max_{j\ne i}p_{ij}\gt 1/16`$, using
$`b_i^2-\sum_{j\ne i}p_{ij}^2\ge b_i(b_i-\max_{j\ne i}p_{ij})`$. Every other active vertex has a
unique partner of probability at least 3/8 and total movement at most 9/16. Its reciprocal partner
agrees if undiscarded by symmetry, and only O(r) vertices can point with this probability to
discarded vertices (at most two per discarded vertex). The surviving edges form one fixed disjoint
matching. Replacing each P_h by its submatching on those edges costs O(r) average Hamming distance.

Each edge's swap bit satisfies the Boolean additive equation with errors epsilon_e summing to O(r),
by the approximate group law and the average correction. The Boolean linearity test gives exact
linear swap bits with error O(epsilon_e): for signed g the triple test is
$`\sum_\chi\hat g(\chi)^3`$, so small epsilon gives a character of correlation at least
$`1-2\epsilon`$; large epsilon uses the trivial error bound. The resulting exact aligned submatching
family Q_h is within O(r) average rank on E of G_h. For each fixed h decompose it as k+(h+k) with
total errors O(r), by averaging, to obtain the uniform rank estimate. Delete pairs with zero swap
function. Write lambda_j for the linear swap bit of each pair, or zero on singletons. This matching
can vary with the original endpoint label y.

## 3. Fixed even syndrome classes

Conjugate the uniform approximation by K_y. Let V,Z be the X and Z parts of the columns of the
active K_y Q-axis list, restricted to active coordinate rows in the equation below. In this frame
the transvection product changes Z by $`\mathrm{diag}(h)V`$, so

```math
\mathrm{rank}\bigl(\mathrm{diag}(h)V-W\,\mathrm{diag}(\lambda_j(h))\bigr)=O(r),
```

for every h in H. Here W has the sum of the two Z columns of each assigned pair in both positions
and zero on singletons. The displayed rank error depends linearly on h.

Apply Lampert to the trilinear form with variables h, row vector and column vector. Its bias is at
least $`2^{-O(r)}`$. Hence there are subspaces in the three factors of codimension O(r) on whose
product it vanishes. Write a row basis as $`e_i+\sum_p c_{ip}e_p`$ over nonpivot i, with O(r)
coordinate pivots p. Similarly use column basis $`e_j+\sum_s d_{js}e_s`$. Further restrict h to kill
the coordinate forms h_p and the swap forms lambda_s(h) at the pivots, at O(r) cost. The exact
reduced equality is

```math
h_i V_{ij}\prime=\lambda_j(h)W_{ij}\prime.
```

for nonpivot pairs (i,j). Here V' is V with its columns adjusted by pivot-column combinations and
with pivot rows and columns zeroed, changing it by rank O(r). W' uses the dual row adjustments.
Consequently the nonzero syndrome types in the support of each column of V' are all the same. A type
means equality of the corresponding coordinate functionals on the restricted H, excluding the
identically zero functional.

The diagonal twirl lemma gives $`\mathrm{rank}(V^{\mathsf T}|_{U_Q})=O(t)`$: the active projected
Fourier image lies in U_Q^perp plus O(t) extra directions. Thus V' has rank O(t+r) on H in this dual
expression. A column of V' having odd parity in its one nonzero type class evaluates on h as that
type's nonzero linear form. The span of all these bad types therefore has dimension O(t+r). Restrict
H to their annihilator. Surviving merged types now all have even parity in every column of V', since
the bad ones vanish. This constructs H_y of codimension $`\mathrm{poly}(t)`$ in U_Q.

Use this only for the independent significant basis labels. Take their H_y intersection H_* of
codimension $`\mathrm{poly}(\ell,t)`$ in U_Q. The type classes are fixed across those labels. Their
active Fourier blocks have rank at most $`\mathrm{poly}(t)`$ under the map taking parities on all
nonzero classes, by the rank-O(r) differences and the merging property. The full Fourier block adds
at most the number of inactive positions as it has just those extra input columns. For the sum of
basis Fourier spaces add the individual rank bounds. A vector in H_* is constant on each nonzero
type class and zero on identically zero coordinates. Therefore a vector in H_* of even parity on
every type class vanishes on odd-sized classes. This confines the *pure residual* Fourier space of
every selected probe to one fixed even-class space up to the polynomial codimension losses above. No
near-maximality hypothesis has been used in Sections 1–3.

## References

The four-sum step is Sanders's quasipolynomial
[Bogolyubov–Ruzsa lemma, Theorem 11.1](https://arxiv.org/abs/1011.0107). For a set of
relative density α in a binary space it supplies a subspace of codimension
O(log⁴(2/α)) in its fourfold sum. The bias-to-slice-rank step uses
[Lampert's trilinear theorem, Theorem 1.2](https://arxiv.org/abs/2404.19704).
The argument uses existence of these subspaces.
