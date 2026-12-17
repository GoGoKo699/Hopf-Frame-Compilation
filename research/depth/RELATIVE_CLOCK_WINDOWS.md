# Exact relative clock readout with no initialized qubits

[Short relative extraction](RELATIVE_CLOCK_EXTRACTION.md) ·
[Ternary routing](TERNARY_KEY_ROUTING.md) ·
[From aligned clocks to complete frames](SIGNED_CLOCK_ALIGNMENT.md)

## 1. Result and depth budget

Use the ordinary and signed eigenvectors of the
[relative label theorem](RELATIVE_CLOCK_EXTRACTION.md#1-relative-label-theorem).
For $`k\ge1`$, $`Q=2^k`$, any residue c and any odd residue b modulo Q,
there is a native Clifford+T word $`D_k`$ with exact action

```math
 |\chi_c,\xi_b,Y,w\rangle\longmapsto
 |\chi_c,\xi_b,Y\oplus(cb^{-1}\bmod Q),w\rangle.
```

The same result holds with a signed numerator $`|\xi_c\rangle`$
for odd c. Y is an arbitrary k-bit bank, w denotes all private
work, and there are **zero clean inputs**. For either word and
its actual inverse the simultaneous bounds are

```math
 D_T=O\!\left(\sqrt{k}\log^4(k+2)\right),\qquad
 T,G,w_{\rm dirty}\le 2^{O(k)}.
```

The ratio is an ordinary binary integer, with its least significant
bit first in the formulas below. The inputs span the entire clock
space. The returned action is literal on arbitrary joint inputs,
including external references.

We use $`s=\lceil\sqrt{k}\rceil`$ digits per window. One step
reads at most s digits, clears the corresponding physical wires
of the numerator and puts the digits there. This lets all steps
reuse the same $`O(s)`$ initialized workspace. Remove that workspace
**once**, after completing the XOR and its internal reversal.

## 2. The window identity

Write $`|\chi_a^{(n)}\rangle`$ for an ordinary Fourier label modulo
$`2^n`$ with negative exponent. Initially $`n=k`$ and $`a=c`$.
The signed reference is always the original $`|\xi_b\rangle`$.
Let $`r=\min(s,n)`$ and write the active numerator coordinate as
$`z=l+2^{n-r}h`$ with h the high r bits.

The phase in the numerator factors as

```math
 e^{-2\pi i a z/2^n}
 = e^{-2\pi i a h/2^r}\,e^{-2\pi i a l/2^n}.
```

Thus the high r wires have precisely the ordinary r-bit Fourier
label a reduced modulo $`2^r`$. Likewise split the physical
$`k-1`$ reference wires after the low $`k-r`$ bits. The high
$`r-1`$ wires carry the signed label b reduced modulo $`2^r`$.
For r=1 the latter factor is the one-dimensional signed clock.
No Fourier gate or preparation occurs in either splitting.

Apply [short relative extraction](RELATIVE_CLOCK_EXTRACTION.md)
to these two high parts with a clean r-bit output. This gives

```math
 u=ab^{-1}\bmod 2^r,\qquad 0\le u\lt 2^r.
```

It returns the high parts and all of its own scratch, leaving
the two clock states unchanged on each label. Next apply the
following power of the signed cycle on the **whole** reference,
controlled by u and the computational value z on all n active
numerator wires.

```math
 T_{\rm ref}^{\,2^{k-n}uz}.
```

Its phase is $`e^{2\pi i b u z/2^n}`$. Consequently the remaining
numerator phase is $`e^{-2\pi i(a-bu)z/2^n}`$. Since $`2^r`$
divides $`a-bu`$, the high r wires are now exactly all plus and
the low wires have state $`|\chi_{a'}^{(n-r)}\rangle`$ with

```math
 a'=(a-bu)/2^r\bmod 2^{n-r},\qquad
 ab^{-1}\bmod 2^n=u+2^r(a'b^{-1}\bmod 2^{n-r}).
```

The full-register phase matters here. Correcting h alone would
leave the wrong fractional phase on l. Apply Hadamards to the high
wires and swap them with u. The extracted digits stay on the
retired wires and the same r clean output bits return to zero.
When n=r the residual register is empty. Otherwise continue with
$`n-r,a'`$. The proof on each label extends by linearity, including
superpositions entangling the digits with the surviving clocks.

After the last window the retired wires hold all digits of the
ratio in a fixed order. Copy them by CNOTs into Y and reverse
the complete extraction by its actual adjoint. This restores
the numerator, the reference and every scratch bit. For a signed
numerator, append one high wire initialized in $`|-\rangle`$ for
this whole procedure. Its product with the signed state on the
low wires equals the ordinary k-bit state for that odd label,
since translating by $`Q/2`$ negates the Fourier coefficient.
Reverse the preparation of this extra bit after the XOR.

## 3. Cost of correcting the entire numerator

In a step use the exponent $`j=2^{k-n}uz\bmod Q`$ as a fixed
function of the unchanged computational controls u,z. There is
no initialized k-bit arithmetic register. On the reference label
$`d\in[0,Q/2)`$ apply the sign
$`(-1)^{\lfloor(d+j)/(Q/2)\rfloor}`$ by a Boolean table on the
old d,u,z. An arbitrary temporary bit suffices by a Z echo
around the returned table XOR. Then add j modulo $`Q/2`$ to d
by [functional addition](VIRTUAL_FUNCTION_ARITHMETIC.md#3-functional-addition-into-an-arbitrary-register).
This is precisely the signed power, including wraps. For k=1
only its sign is needed. The table and the addition use
$`O(\log^4(k+2))`$ T-depth and $`2^{O(k)}`$ volume by (2) and
(8) there. Both use the earlier logarithmic-depth dirty indicator
at arity $`O(k)`$. There is no recursive use of the new result.

The short extraction uses $`O(\log(s+2))`$ depth and $`2^{O(s)}`$
volume. Hence the clean circuit including its entire reverse uses
$`K=O(s)`$ simultaneous initialized inputs, $`2^{O(k)}`$ volume
and depth $`O(\lceil k/s\rceil\log^4(k+2))`$. The data for its
exact XOR are the two clocks in their fixed eigenbasis. Apply
[ternary routing](TERNARY_KEY_ROUTING.md#1-exact-promotion-with-additive-depth)
with these clocks as the data and Y as the XOR target. The additive
depth $`O(K\log(K+2))`$ and the volume factor $`2^{O(K+1)}`$
give Section 1. In particular no cleanliness is required of any
private input to the completed $`D_k`$.

[Finite replay](../../scripts/certificates/indicator_transfer/verify_relative_clock_windows.py)
checks high-slice extraction with the short XOR as an interface,
the full signed phase correction, reuse of scratch, literal reversal
and the signed numerator embedding.
