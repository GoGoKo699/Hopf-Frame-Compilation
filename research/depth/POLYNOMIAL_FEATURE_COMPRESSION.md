# Degree-bounded compression of a sparse computational support

A sparse set in a binary cube can be compressed by a linear hash and one fixed-degree reversible shear, even if its original affine hull is the entire cube. For a power-of-two degree $`d`$, the retained linear dimension is $`O(d(m+1)^{1/d}+\log(n+2))`$ for any m-point support in $`\mathbb F_2^n`$, truncated at n. This is an unconditional mathematical and native component. It supplies the conditional logical zeros needed for constant-depth compilation of polynomial-size sparse active Hopf forests. It makes no claim for a full dense frame.

## 1. Linear-feature recovery theorem

For $`S\subseteq\mathbb F_2^n`$, let $`L_S`$ be the restriction to S of all affine linear functions. For a surjective binary linear map $`P:\mathbb F_2^n\to\mathbb F_2^r`$, let $`A_{P,d}`$ be the span of degree-at-most-d Boolean polynomials in the retained bits $`P x`$, restricted to S.

**Theorem.** For every power of two $`d\ge1`$ there exists such a $`P`$ with

```math
 r\le \min\!\left(n,\left\lceil C d(m+1)^{1/d}+\log_2(n+2)+C\right\rceil\right),
 \qquad L_S\subseteq A_{P,d},
```

where m is the size of S and C is an absolute constant. In particular, for $`m\le n^A`$ and any fixed power of two $`d\gt A`$, one may take $`r=o(n)`$. The hash and recovery polynomials can be found by finite binary linear algebra and exhaustive search.

The theorem is about recovery of the original linear features, rather than interpolation of every function on S. The latter assertion would fail, for example on a small full affine cube if $`d`$ is below its dimension.

### 1.1 Single bad direction and its difference witness

Let $`\mathcal P_d(V)`$ be the Boolean polynomial functions of degree at most d on $`V=\mathbb F_2^N`$. Evaluation on S gives the dual moment space

```math
 \mathcal M(S,d)=\mathrm{span}\{\mathrm{ev}_s|_{\mathcal P_d(V)}:s\in S\},
 \qquad \dim\mathcal M(S,d)\le m.
```

Call $`v\in V\setminus\{0\}`$ bad if the quotient by $`\langle v\rangle`$ loses some linear feature at degree d. Equivalently there is $`T_v\in\mathcal M(S,d)`$ that vanishes on all degree-d functions of the quotient and has nonzero linear syndrome. Its syndrome is the vector $`s_v`$ such that $`T_v(\ell)=\ell(s_v)`$ for each homogeneous linear form $`\ell`$. The syndrome lies in $`\langle v\rangle`$ because quotient linears are annulled, so it is v.

Choose a linear coordinate system $`(a,b)`$ in which addition of v changes only the last bit b. Every degree-d Boolean polynomial uniquely has the form $`P_0(a)+bP_1(a)`$ with $`\deg P_1\le d-1`$. Therefore

```math
 T_v(P)=\Lambda_v(D_vP),\qquad \Lambda_v(1)=T_v(b)=1,
 \qquad D_vP(y)=P(y+v)+P(y).
```

The functional $`\Lambda_v`$ is on quotient polynomials of degree at most $`d-1`$. Point evaluations span their dual, so $`\Lambda_v`$ is a sum of an odd number of point evaluations. Lifting those points arbitrarily, $`T_v`$ is an odd sum of pair differences $`\mathrm{ev}_{y+v}+\mathrm{ev}_y`$, with T itself still belonging to the same moment span $`\mathcal M(S,d)`$. The lifted points need not lie in S.

### 1.2 A multilinear identity controls all bad directions

Take $`2d-1`$ linear forms $`\lambda_j`$ and write $`v_j=\lambda_j(v)`$, $`x_I=\prod_{j\in I}\lambda_j(x)`$. For an index set J of size $`2d-1`$, put $`v_J=\prod_{j\in J}v_j`$. For a single difference pair $`D_v x_I(y)`$, expand its product. The coefficient of $`y_Kv_{J\setminus K}`$ in the following sum is $`\binom{2d-1-|K|}{d-|K|}`$, where $`|K|\lt d`$:

```math
 \sum_{\substack{I\subseteq J\\|I|=d}} v_{J\setminus I} D_v x_I(y)=v_J .
 \qquad\text{(1)}
```

Indeed the coefficient for $`K=\varnothing`$ is odd since $`2d-1`$ has all its low binary bits one. For $`1\le |K|\lt d`$, put $`b=d-|K|\lt d`$. The upper binomial entry is $`d+b-1`$, and the lower entry b has a one bit absent from $`b-1`$. Lucas parity is then even. There are no terms with $`|K|=d`$, since those cancel in the original difference. Summing (1) across the odd representation of $`T_v`$ yields

```math
 \sum_{\substack{I\subseteq J\\|I|=d}} v_{J\setminus I} T_v(x_I)=v_J .
 \qquad\text{(2)}
```


Let B be the set of all bad nonzero directions. If $`|B|\gt 2^{2t}`$, there is a binary linear map H into $`t`$ bits that meets every hash value on B. For a uniformly random H the images of distinct nonzero vectors are pairwise independent because the two inputs are linearly independent over $`\mathbb F_2`$. At a fixed hash value the bucket count has mean $`|B|2^{-t}`$ and variance at most that mean, so its probability of being empty is at most $`2^t/|B|`$. A union bound over all targets proves the claim.

Choose one representative direction $`v\in B`$ over every t-bit target and use the rows of H as the $`\lambda_j`$ in (2). The coordinate functions $`v\mapsto T_v(x_I)`$ on the representatives span a space of dimension at most m, since every $`T_v`$ belongs to the same moment space. Their products with all degree-$`(d-1)`$ squarefree hash monomials therefore span dimension at most $`m\binom t{d-1}`$. By (2) they contain every degree-$`(2d-1)`$ squarefree hash monomial, which are linearly independent as functions on the full t-bit cube. Hence

```math
 \binom t{2d-1}\le m\binom t{d-1}.
```

For $`t\ge4d`$, the ratio of the two binomials is at least $`(t/(4d))^d`$, by writing it as d consecutive numerator terms divided by d terms at most $`2d`$. Thus $`t\le4d(m+1)^{1/d}`$ in all cases. Taking the largest t with $`2^{2t}\lt |B|`$ proves

```math
 \log_2\max(1,|B|)\le 8d(m+1)^{1/d}+4 .
 \qquad\text{(3)}
```

This bound is independent of the original ambient dimension.

### 1.3 Remove many directions at once

Choose an ordered random independent list $`v_1,\ldots,v_k`$ in $`\mathbb F_2^n`$, $`k=n-r`$, and let K be its span. Suppose the quotient by K fails the theorem. By binary duality there is

```math
 T=\sum_{s\in S} c_s\,\mathrm{ev}_s
```

annihilating all pulled back degree-d quotient features and with nonzero syndrome $`v=\sum_s c_s s\in K`$. The constant function is already a retained feature, so the lost linear function corresponds to a genuinely nonzero syndrome. Choose an i with nonzero coordinate of v along $`v_i`$. Push the evaluations and syndrome through the quotient by $`K'_i=\mathrm{span}\{v_j:j\ne i\}`$. Repeated image labels simply combine modulo two. The pushed moment belongs to the moment span of a set of at most m points in dimension $`r+1`$, annihilates all features of the further quotient, and has nonzero syndrome $`v_i+K'_i`$. This is a bad direction of that projected set.

Conditional on all other $`v_j`$, the direction $`v_i+K'_i`$ is uniform among the $`2^{r+1}-1`$ nonzero quotient vectors. Thus (3) and a union bound over i bound the failure probability by

```math
 \frac{k\,2^{8d(m+1)^{1/d}+4}}{2^{r+1}-1}.
```

The stated r makes this less than one whenever r<n. Taking the identity quotient handles r=n. This argument does not iterate a degree-d reconstruction k times, so the degree remains d.

### 1.4 Order of the dimension bound

Take every point of Hamming weight at most d in a fixed t-dimensional subspace, with $`t\ge d`$. Their degree-d evaluation matrix in t coordinates is invertible: index both rows and squarefree monomials by subsets of size at most d, and use the inclusion-triangular matrix. Thus their moment span includes $`\mathrm{ev}_{s+v}+\mathrm{ev}_s`$ for every s,v in that subspace. If a projection kernel contains a nonzero vector v of the subspace, this is a quotient moment relation with syndrome v. No such direction can be removed. The retained dimension is at least t, where $`m=\sum_{j=0}^d\binom tj`$ is of order $`t^d`$ at fixed d. In particular, degree d cannot guarantee even one removed coordinate at size of order $`n^d`$.

## 2. Native use of the compressed features

Complete P to an invertible binary coordinate system $`(a,b)`$. For every omitted bit b choose its degree-d formula $`f_b(a)`$ on S. The full-space reversible word

```math
 (a,b)\longmapsto (a,b+f(a))
```

therefore maps every supported label into $`b=0`$, with no initialization. It is an exact shear on all other columns as well. One uniform native implementation Hadamards the b output bank, applies the Boolean phase for each monomial of $`z\cdot f(a)`$, and reverses the Hadamards. At fixed d, the returned private-mask monomial schedule in [the returned-monomial construction](../../docs/DIRTY_SUM_COMPRESSION.md#read-only-affine-controls-with-private-phase-work) has constant native depth and keeps a read-only through the phase stages. This charges polynomial T, elementary Cliffords and dirty width even after expanding all $`n\sum_{j\le d}\binom rj`$ possible terms. The actual inverse is paid.

For variable d, use the returned dirty conjunction on at most d controls into a private bit and a two-use CZ phase echo with its last literal. Its zero-clean native depth is $`O(\log(d+2))`$ and counts and width polynomial in d per monomial. Use separate private pools so all phase terms share the same physical T layers; common a and b-parity operands are only Clifford controls inside those phase stages.

Compute the fixed-tolerance approximate zero-test $`b=0`$ into the one external initialized signal. Its full operator guarantee compares both its actual forward and reverse on all code columns and arbitrary dirty tester work. In the ideal branch all n−r bits of b are clean logical zeros and can be used by the next stage. A literal native controlled word makes its actual complement exactly identity even on occupied b values. For support on $`m\le n^A`$ and fixed $`d\gt A`$, there are n−o(n) such zeros. No extrapolation from average occupation probabilities or dimension compression of the full input is used.

The retained address a has r bits and may be much longer than $`\log m`$. In the ideal selected branch, hash again injectively on the m actual supported labels to $`q=O(\log(m+2))`$ bits by a fixed affine chart within a. Use an exact short-address table shear to clear the remainder a', employing the already selected logical zeros for its shared chunk flags. The smaller supported unitary then runs on q bits if $`a'=0`$. A second fixed-accuracy full zero-test, into one borrowed logical zero from the b pool, marks this predicate. Its actual inverse, the sparse layout inverse, and the original outer guard inverse all return. The inner selected word acts identity on unlisted hash values after padding. See [the clean-depth ledger](CLEAN_ASSISTED_FRAME_DEPTH.md) for the low-clean exact table compiler and constant-native-depth complete compressed Hopf frames.

## 3. Sparse real and phase-dressed Hopf families

For any fixed A, suppose at most $`m\le n^A`$ computational labels are touched by the active Hopf rotations and the nontrivial prescribed output phases. The [heavy-path sparse forest factorization](SPARSE_STAR_FRAME_TRANSFER.md) puts their product into a fixed number of ordinary complete compressed Hopf frames on $`q=O(\log(m+2))`$ bits, and sparse permutations. It allows padded labels from a known pool of polynomial size in m. Include any actual padded labels in the support of the applicable exact feature shear. They need not lie in the original affine hull. One may apply the feature and hash embeddings separately to each factor and share the one external flag and dirty pools at returned boundaries.

The [clean-depth theorem](CLEAN_ASSISTED_FRAME_DEPTH.md) implements each compressed real or phase-dressed frame at constant native depth using $`O_\delta(2^{\delta q})`$ initialized cells for any fixed $`\delta\gt 0`$. Choose $`\delta`$ small enough that all its pools fit into the logical zeros just produced. Exact small-address table shears and permutations have the same low-clean constant-depth construction. Apply the existing literal native control around these words and its actual reverse around every embedding. There are a fixed number of factors, guard tests and inverses. A sufficient fixed tolerance for each, chosen using that fixed count, gives final complete error at most $`1/64`$. All T, Clifford and dirty counts are polynomial in n and so meet the original simultaneous budgets for sufficiently large n. This proves $`O_A(1)`$ native depth for both sparse families, without an affine-rank condition.

## 4. Reproduction

Run the [feature-compression replay](../../scripts/certificates/sparse_frames/verify_feature_compression.py) from the repository root.

```bash
python -B scripts/certificates/sparse_frames/verify_feature_compression.py
```

The test checks the parity identity, exact dense-support counterexample, random quotient implications with arbitrary projection bases, and literal shear recovery on finite supports. The all-size theorem is the binary argument above.

## 5. Slowly growing support exponents

The same construction gives a quantitative depth reduction when the support size is larger than a fixed polynomial but its logarithm is $`n^{o(1)}`$. Put

```math
 A_*=\max\!\left(1,\frac{\log_2(m+2)}{\log_2(n+2)}\right).
```

The native depth is

```math
 O\bigl(1+\log(A_*+2)\bigr)
```

with polynomial-in-$`(m,n)`$ simultaneous counts and width, one external clean signal, and the same fixed literal full error. The conclusion applies to both sparse Hopf families. It is more informative than the constant-degree statement when $`A_*`$ tends slowly to infinity.

Allow every prescribed dummy/layout support to have size at most $`(m+2)^{C_0}`$. Choose d to be the least power of two above $`16C_0 A_*`$, so $`d=O(A_*)`$ and $`((m+2)^{C_0})^{1/d}\le(n+2)^{1/16}`$. The retained dimension is $`r=O(d(n+2)^{1/16}+\log(n+2))=o(n)`$. If $`m\ge n`$, the actual bound uses $`r/d=O((m+2)^{C_0/d}+\log(n+2)/d)`$, dominated by $`O((m+2)^{C_0/d})`$ for large n, since d was chosen within a factor of two. The degree-d monomial volume is at most a fixed polynomial in $`(m,n)`$, by $`\sum_{j\le d}\binom rj\le O((e r/d)^d)`$ for $`r\ge2d`$. The case $`m\lt n`$ uses fixed d and polynomial n volume. The exact work-cleaning shear therefore costs $`O(\log(d+2))`$ native depth and polynomial counts.

Each compressed frame has $`q=O(\log(m+2))`$ bits. Use $`k=\max(3,\lceil C_1q/\log(n+2)\rceil)`$ in the clean-assisted exact hash tables and the frame ledger, with a sufficiently large fixed $`C_1`$. Its initialized demand $`{\rm poly}(q+2)2^{O(q/k)}`$ fits within the $`n-r`$ conditionally zero coordinates. The variable-size hash table phase batches cost $`O(\log(k+2))`$ depth and polynomial-in-$`(m,n)`$ counts. For a compressed frame, take the extra non-query flattening when its $`2^{O((\log(q+2))^C)}`$ clean pool is at most $`n^{1/3}`$. Otherwise the ledger's unflattened $`O(\log\log(q+4))`$ residual depth is itself $`O(\log(k+2))`$: failing that pool threshold forces $`\log(q+2)=\Omega((\log(n+2))^{1/C})`$, which grows faster than $`\log\log(n+2)`$, so $`\log k`$ is of order $`\log q`$. This keeps the claimed depth and simultaneous allocations in both cases.
