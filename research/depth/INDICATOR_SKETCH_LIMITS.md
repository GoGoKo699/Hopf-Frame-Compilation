# Polynomial sketches for a complete dirty indicator

Let $`M=2^p`$ be the size of the bank, and let $`e_x`$ be the
standard unit vector at the address x. These bounds test low-degree
representations of the complete bank operation. The [Pauli count
bound](INDICATOR_PAULI_NULLITY.md#initialized-sources) tests fully
returned native words with an independent method.

## Exact randomized translation bound

For each seed s, let $`P_s:\mathbb F_2^p\to\mathbb F_2^M`$ have
coordinate algebraic degree at most r, where $`0\le r\le p`$. The
seed law is independent of the address. Define

```math
D_r=\sum_{j=0}^r\binom pj.
```

The optimal worst-address success probability $`\min_x\Pr_s[P_s(x)=e_x]`$
is exactly $`D_r/M`$. For each seed, all values lie in the span of
its $`D_r`$ square-free monomial coefficient vectors. The different
outputs $`e_x`$ are linearly independent, so at most $`D_r`$ addresses
are correct. Averaging over x and s gives the upper bound. To attain it,
interpolate the correct vectors on the radius-r Hamming ball. The
monomial evaluation matrix there is the subset incidence matrix and is
triangular under a linear extension of inclusion, with diagonal one.
Uniformly shift the inputs and permute bank labels by the same shift.
Then each x is correct for exactly $`D_r`$ shifts.

If the seed is prepared coherently and kept in orthogonal seed states,
controlled translations and the actual inverse of the seed preparation
have squared error exactly twice the failure probability on each basis
input with zero bank. Thus uniform operator error $`\epsilon`$ forces
success at least $`1-\epsilon^2/2`$ at every address, even for that
coherent implementation. The requisite r is the corresponding quantile
of $`\mathrm{Binomial}(p,1/2)`$ and grows linearly in p. A
binary multiplication round at most doubles the Boolean degree,
including with unrestricted affine maps between rounds. This forces
$`\log_2 p-O(1)`$ such rounds. The chronological inference concerns
polynomial translation circuits.

## Phase expansions with bounded coefficient mass

Conjugating a bank translation by bank Hadamards lets any bank
computational word u prescribe an arbitrary literal address sign
$`f_u(x)=(-1)^{u_x}`$. With its corresponding Walsh bank state at the
source input, let $`a_u(x)`$ be the diagonal amplitude on the intended
returned address, bank and ancillary input. The full operator promise
implies $`|a_u(x)-f_u(x)|\le\epsilon`$ for every u and x.

Suppose the amplitudes have a representation

```math
a_u(x)=\sum_j c_{u,j}(-1)^{Q_{u,j}(x)},\qquad
\deg_{\mathbb F_2} Q_{u,j}\le r,\qquad \sum_j|c_{u,j}|\le L.
```

Both coefficients and the choice of polynomials may depend arbitrarily
on the whole bank word u. There are $`2^{D_r}`$ phases in the dictionary.
For independent uniform target signs, Hoeffding's inequality and a
union bound imply some target has absolute normalized correlations with
all dictionary entries at most
$`\sqrt{2(D_r+2)\ln(2)/M}`$. The normalized inner product with the
approximate amplitude has real part at least $`1-\epsilon`$. Hence

```math
L\ge(1-\epsilon)\sqrt{M/[2(D_r+2)\ln(2)]}.
```

In particular $`r=o(p)`$ forces $`L\ge 2^{(1/2-o(1))p}`$. For a positive
probability mixture, averaging over x and the mixture also shows
some polynomial agrees with each target on a fraction at least
$`1-\epsilon/2`$. Covering the set of sign tables by those Hamming
balls requires $`D_r\ge (1-H_2(\epsilon/2))M`$, where $`H_2`$
is binary entropy. The exponentially large coefficient mass remains
possible in a coherent amplitude expansion. For example every sign
table has an affine Walsh expansion of coefficient mass at most
$`\sqrt M`$, attained on the bent quadratic sign for even p.

The [deterministic replay](../../scripts/certificates/indicator_transfer/verify_indicator_sketch.py)
checks interpolation and translation through six address bits and
flat Walsh spectra through ten address bits. The reasoning above
supplies the all-arity bounds.
