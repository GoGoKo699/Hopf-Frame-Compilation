# Affine path records for complete real sign frames

[Resource frontier](../../docs/OPEN_PROBLEM.md) · [Cubic T histories](CUBIC_T_HISTORY.md) · [Selector magnitude packing](SELECTOR_MAGNITUDE_PACKING.md)

A typical complete real sign frame requires logarithmic native T-depth in a
circuit class that permits global Clifford endcaps and a global change of
basis between two low-degree monomial computations. The middle can also be
a native word with polynomially many free path bits at fixed computational
endpoints. The hypotheses concern the representation of the circuit and
its actual physical depth.

## The entire sign table is a Pauli measurement

<a id="conditioned-sign-trace"></a>

Use $`n=p+2`$ logical bits with address $`x`$, sign-control bit $`a`$ and
one idle bit. Choose a Boolean table $`f`$ on $`p`$ bits. Set all but the
last tree level to identity and choose the last real rotation in block
$`(x,a)`$ to be zero or $`\pi`$ according to $`af(x)`$. This gives
the literal sign $`(-1)^{af(x)}`$ on every column, since a real plane
rotation by $`\pi`$ is $`-I`$. Phase-dressed complex frames contain this
subclass.

Write $`\tau`$ for the dimension-normalized trace and $`\Pi_x`$ for the
projector onto address $`x`$ and the input clean bit zero. It leaves the
sign bit, idle bit and all dirty bits free. For any implementation $`V`$
at initialized-isometry error $`\epsilon=1/64`$, the quantity

```math
a_x=\frac{\tau(\Pi_x X_a V^\dagger X_a V)}{\tau(\Pi_x)}
```

is within $`2\epsilon`$ of $`(-1)^{f(x)}`$. Indeed its diagonal
summands are overlaps between $`VX_a|\psi\rangle`$ and
$`X_aV|\psi\rangle`$. Both input columns have the clean bit zero and
each target replacement costs at most $`\epsilon`$. This argument
allows leakage and arbitrary behavior on the clean-one sector. Expanding
$`\Pi_x`$ expresses $`a_x`$ as the signed sum of $`2^{p+1}`$
moments $`\tau((Z^y X_a)V^\dagger X_a V)`$, where $`y`$ labels all
Z products on the address and clean bit. An entrywise estimate to
$`\eta=2^{-p-4}`$ recovers the sign of the real part of every
$`a_x`$, and hence the whole truth table. Through arbitrary Clifford
endcaps the two probe families stay Pauli with affine binary labels and
ordered linear and quadratic scalar phases.

## The free path dimension

<a id="free-path-dimension"></a>

Write a central native word $`U`$ in elementary affine gates,
diagonal Clifford phases, literal $`T^{\pm1}`$ and $`h`$ Hadamards.
Each Hadamard overwrites its target by one fresh path bit. Its phase
is a sign from the product of the old bit and the fresh bit. Thus

```math
U|x\rangle=2^{-h/2}\sum_{u\in\mathbb F_2^h}
   \omega^{P(x,u)}|Lx+Mu+c\rangle,
\qquad \omega=e^{i\pi/4}.
```

The phase $`P`$ is a stabilizer quadratic modulo eight plus one
signed affine parity for each T gate. Here the quadratic has even
linear coefficients and cross coefficients divisible by four.
The integer lift of a binary parity has coefficients
$`1,-2,4`$ at degrees one through three modulo eight. These facts
persist under any affine change of path variables.

Put $`s=h-\mathrm{rank}M`$. To evaluate the trace against
separate Pauli probes, expand two copies of the path formula. Matching
outputs gives a linear equation for the difference of their path bits,
with right side affine in the probe label $`y`$. On its feasible
set choose a linear section and write the difference as that section
plus an arbitrary element of $`\ker M`$. The normalized trace is
$`2^s`$ times a uniform average of eighth roots on the resulting
affine variables. Each summand contains the endpoint Pauli signs and a
difference of the two path phases. There are $`2^h\,2^s`$ matched
path pairs per input and the product of their amplitude factors is
$`2^{-h}`$.

For all $`2^\ell`$ possible probes at once, take an affine sample
with $`r=\ell+2s+2\log_2(1/\eta)+O(1)`$ seed bits. A random offset
and random binary matrix give pairwise independent uniform images for
any two distinct seeds. The mean-square error before the prefactor is
at most $`2^{-r}`$. The variance bound and a union bound then give a
single sample with the required scaled error $`\eta`$ for every
probe. Store its substituted phase polynomial and the feasible set of
probe labels. The decoder needs no labels from the original physical
width. For $`R=1+\ell+s+\log_2(1/\eta)`$ the number of bits is bounded
by both $`O(R^3)`$ and $`O(R^2+tR)`$, where $`t`$ is total T-count.
The second bound uses a quadratic and $`2t`$ affine parities.

With the [conditioned sign trace](#conditioned-sign-trace),
$`R=O(n+s+1)`$. For a fraction $`1-2^{-\Omega(N)}`$ of the
$`2^{N/4}`$ tables, every successful presentation satisfies

```math
(n+s+1)^3=\Omega(N),
\qquad
(n+s+1)^2+t(n+s+1)=\Omega(N).
```

Indeed the number of binary records up to a sufficiently small
constant times $`N`$ bits is an exponentially small fraction of the
number of distinct tables. The count includes all widths and
presentations. Under $`t\le C\sqrt N`$ this forces
$`s=\Omega_C(\sqrt N)`$. A single wide Clifford interlayer can add
that many free bits, so this gives only a constant sequential-depth
constraint at square-root width.

## Nonlinear boundaries and a logarithmic lower bound

<a id="monomial-boundary-depth"></a>

Allow a circuit $`V=C_o M_2 U M_1 C_i`$ with arbitrary Clifford
endcaps. Both $`M_i`$ are monomial unitaries. Their forward and
inverse Boolean coordinate functions and their eighth-root phase bits
have degree at most $`D`$. Assume one path representation of the
middle native word $`U`$ has $`s\le(n+1)^A`$ as above for a fixed
$`A`$. An arbitrary Clifford in the middle qualifies with $`s=0`$:
factor it with monomial Clifford maps around Hadamards on distinct
wires, so the path bits remain independent in the output.

After transporting the Pauli probes through the monomial boundaries,
write the two resulting maps as

```math
|z\rangle\mapsto\alpha_y(z)|a_y(z)\rangle,
\qquad
|x\rangle\mapsto\beta_y(x)|b_y(x)\rangle .
```

For the trace of their product with $`U`$ and its adjoint take
$`x,u`$ uniform and put $`z=Lx+Mu+c`$. The
second path has input $`b_y(x)`$ and output $`a_y^{-1}(z)`$. Put
$`\lambda=a_y^{-1}(z)+Lb_y(x)+c`$. For $`\lambda\in\mathrm{im}M`$,
choose a linear section $`S\lambda`$ of $`M`$ and let $`Kw`$
range uniformly over $`\ker M`$. Then the trace is

```math
2^s\mathbb E_{x,u,w} 1[\lambda\in\mathrm{im}M]\,
\beta_y(x)\alpha_y(a_y^{-1}(z))\,
\omega^{P(b_y(x),S\lambda+Kw)-P(x,u)}.
```

Here the membership condition can depend on the sampled variables. Its
defining equations have degree $`O((D+1)^2)`$. The three bits of the
total phase exponent have degree $`O((D+1)^3)`$. In fact each
conjugated permutation is a composition of two degree-$`D`$ maps with
an affine Pauli shift. The monomial phases are evaluated on these
arguments, adding at most one further degree-$`D`$ composition.
The three bits of the central phase before substitution have constant
degree: bit $`j`$ of a sum of affine parities modulo eight is a
Boolean polynomial of degree at most $`2^j`$, and the stabilizer
quadratic obeys the same bound. Adding a fixed number of such
expressions modulo eight costs only an absolute degree factor.

Use $`k=O(1+\ell+s+\log_2(1/\eta))`$ random parity checks for the
membership test. For fixed $`y`$, the expected false-positive
probability is at most $`2^{-k}`$ since each invalid syndrome is
nonzero. Markov's inequality and a union bound make all the
false-positive probabilities at most $`\eta 2^{-s}/2`$ with a common
choice. Then apply affine sampling to the resulting signed summand
at the same tolerance. Encode the restricted parity-check polynomials
and three phase bits on $`m=O(1+\ell+s+\log_2(1/\eta))`$ formal variables.
The resulting record has at most

```math
O\!\left((k+3)\sum_{j\le c(D+1)^3}\binom mj\right)
```

bits for an absolute $`c`$. This just records their square-free
Boolean coefficients. For the complete sign trace and polynomial
$`s`$, the logarithm of this bit count is
$`O((D+1)^3\log(n+2))`$. By sign-table packing, a typical
target requires $`(D+1)^3\log(n+2)=\Omega(n)`$. If the circuit class
has $`D\le 2^{a_0 d+O(1)}`$ for a fixed $`a_0\gt 0`$ at native
T-depth $`d`$, then

```math
d\ge \frac{\log_2 n-\log_2\log_2(n+2)}{3a_0}-O(1).
```

The degree premise holds for instance when each boundary has at most
a fixed number of quadratic reversible rounds per physical T layer
with affine interlayers, including its inverse, and bounded-degree
phase increments. An unrestricted circuit has no known factorization
with both premises. Several global changes of basis can create
exponentially many free paths in a constant number of T layers.

## Interleaved quadratic reversible rounds

Another circuit class allows $`r`$ successive quadratic reversible
Boolean rounds, global affine gates and diagonal Clifford+T phases,
with $`h`$ explicit Hadamards interspersed arbitrarily. Here $`h`$
omits any Hadamards internal to the specified exact permutation
macros. Between the unrestricted Clifford endcaps each path has
wire coordinates of degree at most $`2^r`$. The output equations
have this degree and the mod-eight phase has degree at most
$`3\cdot 2^r+2`$, since each T adds an ordinary lift of a Boolean
parity, and a Hadamard adds four times an old-value/fresh-bit product.

For fixed input and probes, sum both complete paths first. The
sum, including normalization, is an overlap of unit vectors with a
Pauli insertion, so has magnitude at most one. The affine sampler
now restricts only the input variables and retains all $`2h`$
path bits. With the conditioned trace at the stated precision there
are $`K=O(n+h+1)`$ variables after restriction. Store the binary
span of the output equations and the mod-eight phase in square-free
monomials of degree at most $`D=3\cdot2^r+2`$. If
$`S=\sum_{j\le D}\binom Kj`$, this uses $`O(S^2+S)`$ bits.
Counting the sign tables forces
$`2^r\log(n+h+2)=\Omega(n)`$ for typical targets. Thus when
$`h`$ is polynomial in $`n`$ and there are at most constantly many
Boolean rounds per native T layer, the native depth is
$`\Omega(\log n)`$. A substitution of $`h\le 2^{n^\alpha}`$
with fixed $`0\lt \alpha\lt 1`$ instead gives
$`r\ge(1-\alpha)\log_2 n-O(1)`$. These conclusions apply only
to words with the asserted hybrid presentation.

## Relation to the native layer count distribution

The path record also allows $`r_0`$ exceptional Pauli-axis T rotations.
Expand each as cosine times identity plus a signed imaginary sine
times its Pauli. Each Pauli branch adds affine shifts and stabilizer
quadratic phases. The absolute coefficient sum in the paired trace is
at most $`(\cos(\pi/8)+\sin(\pi/8))^{2r_0}`$. The affine sampler
absorbs this by adding $`O(r_0)`$ seed bits, and the two branch labels
need $`2r_0`$ formal bits. If only two freely selected banks are kept,
the core is one Clifford between two diagonal banks and has $`s=0`$.
This recovers the square-root count outside any two banks for sign
frames from the phase record. The more general
[native layer count distribution](NATIVE_LAYER_COUNT_DISTRIBUTION.md)
already gives that count for all real frames and includes the
precision dependence. At square-root width one further layer can
carry the requisite T gates.

## Replay

Run [the affine path checks](../../scripts/certificates/sign_frame_records/verify_affine_paths.py)
from the repository root with Python and NumPy. They compare
144 decorated central words with direct dense matrix evaluation and
check 84 address-projected sign reconstructions, including coherent
clean leakage and an arbitrary phase-decorated clean-one block.
