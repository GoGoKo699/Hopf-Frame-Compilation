# Dense sign packing for signed Choi moments

The [affine sign measurements](SIGN_FRAME_PATH_RECORDS.md#conditioned-sign-trace)
admit a dense packing in a fixed family of signed Choi probes. A record that
approximates all the probes at RMS error $`1/(1024\sqrt M)`$ needs
$`\Omega(N)`$ bits, where $`N=2^n`$ and $`M=N/4`$. The bound includes
the full initialized circuit error $`1/64`$.

## Targets and probes

Take an $`(n-2)`$-bit address $`x`$, tag bit $`s`$ and idle bit $`r`$.
For each Boolean table $`f`$ on the address set, use the literal real frame

```math
D_f|x,s,r\rangle=(-1)^{s f(x)}|x,s,r\rangle .
```

Set the early rotations to zero. Select angle zero or $`\pi`$ on the final
pair in each block $`(x,s)`$ so that the block acquires phase $`(-1)^{s f(x)}`$.
This gives $`2^M`$ distinct real frames, also available with phase dressing.

Take the normalized Choi ket of the initialized isometry, with clean input
fixed at zero and all logical and dirty inputs maximally entangled with their
references. The ideal signed measurement reads the output address and the
commuting Pauli $`Q=X^{\mathsf T}_{s,\mathrm{in}}\otimes X_{s,\mathrm{out}}`$.
The ideal address is uniform. At address $`x`$, the two tag components have
relative phase $`(-1)^{f(x)}`$, which is also their exact $`Q`$ outcome.
The affine Fourier probe family is

```math
P(u)=Z^{u}_{x,\mathrm{out}} Q,\qquad u\in\mathbb F_2^{n-2}.
```

An initialized-isometry error at most $`\epsilon`$ bounds the vector error
of the normalized Choi ket by $`\epsilon`$. This follows by applying the
actual and ideal isometries to the same normalized maximally entangled
input, using the operator norm with reference identity. The total variation
of the joint output-address and $`Q`$ law is therefore at most $`\epsilon`$.
The comparison includes arbitrary dirty input, all columns and clean
leakage. An analytic contraction using this test must preserve the same
normalized comparison before applying the packing argument.

## Packing at the target precision

Write $`R(x,\pm1)`$ for the actual joint law. Its signed density is
$`b(x)=R(x,1)-R(x,-1)`$, and the ideal one is
$`b_0(x)=(-1)^{f(x)}/M`$. The signed moment is the Walsh transform
$`\langle P(u)\rangle=\sum_x(-1)^{u\cdot x}b(x)`$.
The variation bound gives $`\sum_x|b(x)-b_0(x)|\le 2\epsilon`$.
Thus at most $`4\epsilon M`$ addresses have
$`(-1)^{f(x)}b(x)\lt 1/(2M)`$.

If a record decodes the signed moments with RMS error $`\eta`$, its
Walsh-inverted density $`\widetilde b`$ has
$`\sum_x|\widetilde b(x)-b(x)|^2\le\eta^2`$ by Parseval. On the other
addresses, decoding a wrong sign costs at least $`1/(4M^2)`$ in this
squared sum. The recovered sign table therefore has at most

```math
4\epsilon M+4M^2\eta^2
```

errors. At $`\epsilon=1/64`$ and $`\eta=1/(1024\sqrt M)`$ this is less
than $`0.063M`$. A single record covers at most
$`2^{H_2(0.063)M}`$ target tables, where $`H_2`$ is binary entropy.
Covering the $`2^M`$ targets needs $`\Omega(M)=\Omega(N)`$ bits per
worst-case record.

An $`o(N)`$-bit record at this precision for every fixed physical depth
would prove growing worst-case depth for both frame families under the
simultaneous square-root work and T-count caps. Such a record must
account for the supplied physical continuation in the
[return-conditioned comparison](HOPF_RETURN_CONDITIONED_RECORD.md) or
bound the possible signed profiles of completed circuits directly.
