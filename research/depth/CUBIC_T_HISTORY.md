# Cubic interactions in native T histories

[Sign-table path records](SIGN_FRAME_PATH_RECORDS.md) · [Resource frontier](../../docs/OPEN_PROBLEM.md)

For $`n`$ logical bits and $`N=2^n`$, use the real sign frame
$`(-1)^{af(x)}`$ with $`p=n-2`$ address bits, sign-control bit $`a`$ and
one idle bit. Choose the $`2^p`$ bits of $`f`$ independently and uniformly.
The [sign-frame construction](SIGN_FRAME_PATH_RECORDS.md#conditioned-sign-trace)
uses only zero and half-turn rotations in the last level. The argument
also applies to the phase-dressed family, which contains these real
frames.

## Statement

<a id="cubic-history-radical"></a>

Write a candidate as $`E_o U E_i`$ with arbitrary Clifford endcaps and a
native Clifford+T word $`U`$ containing $`t`$ T or T-dagger sites. In an
auxiliary mathematical computation replace each such gate by a CNOT
that copies its computational input bit into a separate zero tag.
Keep all original Cliffords. This gives a Clifford isometry $`B`$ with
an affine joint computational support $`S`$ in coordinates
$`(x,z,\xi)`$ for input, output and the $`t`$ tags.

Let $`L`$ be the direction space of $`S`$ and let $`H`$ consist of the
directions that leave both $`x`$ and $`z`$ fixed. On $`L`$ define the
symmetric trilinear form over the binary field

```math
T_3(v,w,u)=\sum_i v_{\xi,i}w_{\xi,i}u_{\xi,i}.
```

Let $`F`$ contain the vectors $`v\in H`$ for which $`T_3(v,w,u)=0`$ for
every $`w,u\in L`$. Put $`k=\dim(H/F)`$. With probability
$`1-2^{-\Omega(N)}`$ in $`f`$, every implementation at initialized
isometry error $`1/64`$ and every such choice of endcaps obey both
inequalities

```math
(n+k+1)^3=\Omega(N),
\qquad (n+k+1)^2+t(n+k+1)=\Omega(N).
```

In particular $`t\le C_T\sqrt N`$ forces $`k=\Omega_{C_T}(\sqrt N)`$
independently of physical width and Clifford count. The quotient
counts conditional tag directions whose dependence on the full
support cannot be eliminated by the quadratic contraction below.
Different presentations can have different dimensions.

## Eliminating quadratic directions

Every nonzero matrix entry of $`B`$ has a common modulus and a
stabilizer quadratic phase. This follows from the computational
amplitudes of its Choi state, which is a stabilizer state. Its Pauli
translation stabilizers give fourth-root linear phases and binary
quadratic signs along the affine support. In eighth-root notation
the quadratic has even linear coefficients and cross coefficients
divisible by four. An affine coordinate section can extend that
phase off the support.

Put $`\omega=e^{i\pi/4}`$ and let $`\sigma_i\in\{-1,1\}`$ be the literal
native signs. Expanding the computational paths yields

```math
U_{z,x}=\sum_\xi B_{(z,\xi),x}\omega^{\Phi(\xi)},
\qquad \Phi(\xi)=\sum_i\sigma_i\xi_i\pmod{8}.
```

Choose $`k`$ linear combinations $`\lambda`$ of tag bits whose
restriction to $`H`$ has kernel $`F`$. They exist because a direction
in $`H`$ is determined by its tag coordinates. Choose an affine
section from the support projected to $`(x,z,\lambda)`$ into $`S`$.
A basis of $`F`$ completes its direction basis. Write $`e`$ for
coordinates in the section and $`g`$ for the coordinates along $`F`$.
The terms of $`\Phi(e,g)`$ that involve $`g`$ form a stabilizer
quadratic, by inspecting the integer lift of each signed affine
parity modulo eight.

* For three distinct coordinates the cubic coefficient is four
  times the parity of the triple overlap of their directions.
* For two distinct coordinates the quadratic coefficient modulo
  four is twice the parity of the pair overlap. A repeated entry
  of $`T_3`$ gives this pair overlap.
* The linear coefficient modulo two is the corresponding repeated
  triple overlap.

Each test vanishes when one designated direction is in $`F`$. Offsets
and the signs of the T gates leave those divisibility tests
unchanged. Higher degrees vanish in the parity lift modulo eight.
The remaining $`\Phi(e,0)`$ is a sum of at most $`t`$ signed affine
parities.

Factor out $`\omega^{\Phi(e,0)}`$ and sum over $`g`$. The remaining
quadratic includes the original Clifford phase of $`B`$. Under an
affine chart, summing its $`g`$ register is projection onto all-plus,
which gives another stabilizer tensor up to a common scalar.
Hence the surviving support $`S'`$ in $`(x,z,\lambda)`$ is affine
and the nonzero entries have flat modulus and a stabilizer
quadratic phase before restoring $`\omega^{\Phi(e,0)}`$.

After restoring that phase this is the actual isometry obtained
by retaining only $`\lambda`$ during the original word. Stream each
T input bit into the required linear combinations by CNOTs to
new zero tags, leaving the T gates active. Its matrix elements sum
exactly the histories above. The isometry ensures at least one
nonzero entry and normalizes each column. If a column has $`2^b`$
nonzero $`(z,\lambda)`$ labels, the common modulus is $`2^{-b/2}`$.
Because the support is affine and every column is nonzero,
$`b`$ is constant. Given a feasible $`(x,z)`$ the number of compatible
$`\lambda`$ is $`2^{k'}`$ for a constant $`k'\le k`$.

## A width-independent record

For $`\ell`$-bit affine Pauli probes $`P_y,Q_y`$, expand
$`\tau(P_y U^\dagger Q_y U)`$ into a pair of amplitudes from the
reduced support. Sample a uniform $`(x,z,\lambda)`$ on $`S'`$.
The second amplitude must use $`(x',z')`$ obtained through the
Pauli shifts. Because $`(x,z)`$ already lies in the projected
affine support, feasibility of the shifted pair is an affine
condition on $`y`$ alone. For a feasible pair, sample its second tag
by an affine lift and $`k'`$ uniform free bits. The normalized
trace is $`2^{k'}`$ times the average signed phase. The $`2^b`$
initial choices per input cancel their common squared modulus
$`2^{-b}`$, leaving the number $`2^{k'}`$ of second tags. The phase is
a stabilizer quadratic plus at most $`2t`$ signed affine parities,
including the Pauli signs and the literal conjugate signs.

The [affine sampler](SIGN_FRAME_PATH_RECORDS.md#free-path-dimension)
uses $`\ell+2k'+2\log_2(1/\eta)+O(1)`$ seed bits for additive
error $`\eta`$ simultaneously over all probes. Store the feasible
set, the substituted phase, and $`k'`$. For
$`R=1+\ell+k+\log_2(1/\eta)`$ the bit count is bounded by both
$`O(R^2+tR)`$ and $`O(R^3)`$, independently of physical width.

Apply this description to the
[conditioned sign trace](SIGN_FRAME_PATH_RECORDS.md#conditioned-sign-trace)
with $`\ell=p+1`$ and $`\eta=2^{-p-4}`$. Clifford conjugation through
the endcaps preserves the affine probe labels and scalar phases.
The reconstructed signs recover all $`2^p`$ bits of $`f`$. If either
record bound is less than a sufficiently small constant times $`2^p`$,
its records can cover at most an exponentially small fraction of
the truth tables. With $`R=O(n+k+1)`$ this proves the two inequalities.

## Equivalent output spread test in the physical basis

Apply the proof to the complete word with its endcaps included,
in the computational basis of the target. Write $`\kappa`$ for the
free tag dimension in the contracted support at fixed input and
output, and $`\rho`$ for the log of the number of reachable distinct
output words per input. Both are constants of the affine support.
For each address take the same input and output basis word
$`X(x)=(x,1,0,0_{\rm work})`$. It is supported because the actual
diagonal entry lies within $`\epsilon`$ of the specified unit sign.
With an affine tag section that entry is

```math
V_{X(x),X(x)}=
2^{(\kappa-\rho)/2}
\mathbb E_w\,\omega^{\text{quadratic}(x,w)+\text{signed parities}(x,w)}
```

up to one common unit scalar. There are $`2^\kappa`$ terms and the
squared amplitude of each tagged entry is $`2^{-\kappa-\rho}`$.
If $`\kappa\lt \rho`$, the modulus would be at most $`1/\sqrt2`$, so
$`\kappa\ge\rho`$ for this target. Sample the tag variables with
$`p+\kappa-\rho+O(1)`$ affine seed bits for constant simultaneous
sign accuracy. A constant-bit approximation to any common phase
suffices because the sampled amplitude has bounded modulus after
the additive-error guarantee. The two counting inequalities then
hold with $`k`$ replaced by $`\kappa-\rho`$ in this physical gauge.
This version requires the literal phase convention. It also
applies after an arbitrary common Clifford change of dirty basis,
since the target acts identically there.

When a contracted support reveals another quadratic direction
of this type, the argument can repeat. The retained tags are
linear combinations of original tags and the remaining parity
part always consists of at most $`t`$ affine parities on a
section. Other kinds of coherent cancellation can exist.

## Scope and replay

In a word $`H^{\otimes b}T^{\otimes b}H^{\otimes b}`$, viewed in
the displayed chart, each fixed pair of endpoints has $`b`$
independent cubic tag directions. Its exterior Hadamards can
also be stripped using a different gauge. In a cancellation
$`TT^\dagger`$ both tags are equal and their parity phases cancel.
The contraction eliminates the spurious tag direction even
when the tagged circuit assigns that bit randomly. These two
checks separate the dependence on a presentation from the
worst-case necessity for sign frames. At the allowed width,
a layer can carry $`\Theta(\sqrt N)`$ T gates. Width-scale cubic
interaction alone supplies only a constant sequential constraint.

Run [the cubic history checks](../../scripts/certificates/sign_frame_records/verify_cubic_history.py)
with Python and NumPy. The replay tests affine history support,
removal of the cubic radical, residual stabilizer phases and
reconstruction of the original operator on 135 native words.
