# A signed record for one native layer under promised return

Let $`N=2^n`$, $`p=n-2`$, $`M=2^p`$, and let the real sign-frame family be

```math
D_f|x,s,r\rangle=(-1)^{s f(x)}|x,s,r\rangle,
\qquad f:\mathbb F_2^p\to\mathbb F_2.
```

Append one clean qubit by the isometry $`J`$, and tensor all logical operators by the identity on arbitrary dirty work. Fix the physical allocation throughout each comparison. The error is the full initialized-isometry operator norm, and $`\epsilon=1/64`$.

A one-layer prefix needs only $`1+p+\binom p2`$ bits when the supplied continuation completes the word to a sign frame at error at most $`\epsilon`$. Given the continuation, the decoder reconstructs the completed initialized isometry. If the decoder must also answer probes after arbitrary continuations, one fixed signed observable family already forces $`\Omega(N)`$ bits at square-root allocation. [Dense sign packing](FULL_SIGN_CHOI_PACKING.md) specifies the relevant signed observable family.

## One layer given a compatible continuation

A prefix $`A`$ consists of at most one physical T layer with arbitrary exact Clifford walls. A continuation $`S`$ is any actual native word on the same wires, with any depth. It is compatible with $`A`$ if some $`f`$ satisfies

```math
\|SAJ-JD_f\|_{\rm op}\le\epsilon.
```

Such an $`f`$ is unique since distinct sign frames have operator distance two.

Suppose prefixes $`A,B`$ share one compatible $`S`$, with logical signs $`f_A,f_B`$. Let $`C=S B`$. The error bound for $`C`$ gives $`\|C^\dagger J-JD_{f_B}\|\le\epsilon`$, using the actual inverse, $`D_{f_B}^2=I`$, and a unitary left multiplication. The other occupied comparison then gives

```math
\|B^\dagger A J-JD_{f_A+f_B}\|\le 2\epsilon=1/32.
```

Here the sum of truth tables is binary. The word $`B^\dagger A`$ has at most two physical T layers, including its actual Clifford interlayers. The proof of the [two-layer diagonal rigidity corollary](TWO_LAYER_DIAGONAL_RIGIDITY.md#4-uniform-robust-boolean-query-obstruction) applies below $`\sin(\pi/8)/(2\sqrt2)`$. It first rounds clean return exactly, then rounds all computational Z commutations on the occupied space exactly. The diagonal entries are native eighth roots. Their distance from the desired literal signs is at most $`1/32`$; the smallest distance between distinct eighth roots is $`2\sin(\pi/8)`$. Thus the same word has the exact occupied action $`D_{f_A+f_B}`$. The two-layer real diagonal theorem places that action in diagonal Clifford hierarchy level three. Its Boolean sign has degree at most three, so the coefficient of the tag bit, $`g=f_A+f_B`$, has degree at most two. In particular

```math
AJ=BJ D_g \quad\text{exactly}.
```

There is no approximation or residual phase in this identity. It uses the initialized guarantee on arbitrary dirty input and a physical inverse.

Now for *any* subsequent word $`S'`$ and any candidate sign table $`h`$,

```math
\|S' A J-JD_{h+g}\|=\|S' B J-JD_h\|.
```

So the set of compatible continuations of $`A`$ equals that of $`B`$, and their errors are identical after adding $`g`$ to the sign table. These implications hold at the original fixed radius, without accumulating error across a chain of matches.

Fix a canonical enumeration of the finite set of one-layer physical unitaries at the given width. Include signs, T orientations, relative Clifford phases and global native eighth roots. For a supplied compatible $`S`$, the decoder finds the first prefix $`B`$ compatible with it. Every compatible continuation of $`A`$ chooses the same $`B`$, because each prefix sharing one continuation shares the whole compatible set. The encoder needs only the binary coefficients of the quadratic $`g`$ relating $`A`$ to this common $`B`$. Then the decoder reconstructs $`SAJ=SBJD_g`$ exactly. An unbounded-time decoder can enumerate sign tables and use algebraic singular-value comparisons. Decoder access to the complete word $`S`$ is essential. If there is no compatible continuation, the promise is empty.

### Returned block and signed moments

Write the combined continuation as $`S B_0`$, with a fixed middle word $`B_0`$ and an exterior suffix $`S`$ of at most one layer. When both exterior choices vary, the same comparison at the right end gives $`S_2^\dagger J=S_1^\dagger JD_h`$ on any shared prefix, with $`\deg h\le 2`$. Each connected component of the bipartite graph of compatible prefix and suffix choices is therefore complete bipartite. Choose an anchor edge $`(A_*,S_*)`$. Every other edge in its component has

```math
J^\dagger S B_0 A J = D_h (J^\dagger S_* B_0 A_*J)D_g,
\qquad \deg h,\deg g\le2.
```

The anchor error is exactly the error on every edge in its component, by moving the output unitary to the input side of the norm and using the strict equalities for $`AJ`$ and $`S^\dagger J`$. Thus a component can be completed without assuming the circuit preserves the clean code exactly on nonideal branches.

For the signed Choi statistic, project onto equal input and output address $`x`$ and onto the returned dirty Bell state. On that block the paired tag X observable changes sign by $`(-1)^{g(x)+h(x)}`$ under the two corrections. The projected Choi ket may remain unnormalized. Consequently the signed address density is the anchor density multiplied pointwise by this sign. Its Walsh profile undergoes an orthogonal transformation, so the RMS approximation error of an anchor record is preserved exactly. Two quadratic coefficient lists suffice once an anchor returned profile has been described.

## A physical counterexample without the continuation promise

Take $`b_0=\lfloor\sqrt N/4\rfloor`$ and two blocks of $`b_0`$ dirty qubits called $`a`$ and $`b`$. For an arbitrary binary $`b_0`$-by-$`b_0`$ matrix $`G`$, let $`R_G`$ apply positive T rotations about the signed Pauli axes

```math
Z_s Z_{a_i} Z_b^{G_{i,*}},\qquad i=1,\dots,b_0.
```

Implement it as a parity CNOT change of basis, a single simultaneous physical T layer on the distinct $`a_i`$, and the inverse CNOTs. The original axes are independent by the private $`a_i`$ labels. The ledger is exactly $`b_0`$ T, at most $`2(b_0^2+b_0)`$ elementary Cliffords and $`2b_0`$ dirty wires. The clean wire is untouched. The actual inverse has the same ledger.

Set $`Q_G=R_G X_s R_G^\dagger`$. All axes activate, so its normalized Pauli coefficients have modulus $`2^{-b_0/2}`$ on the affine support $`X_s+L_G`$, where $`L_G=\{(u,uG,(\sum_i u_i)Z_s):u\in\mathbb F_2^{b_0}\}`$ in the three indicated Z coordinate groups. On a shared label, the subset $`u`$ agrees by its $`a`$ coordinates. Literal coefficient phases then agree, because all axes were positive, commute, and the conjugation of $`X_s`$ depends on the original subset only through its size and its product axis. Hence

```math
\tau(Q_H Q_G)=2^{-\mathrm{rank}_{\mathbb F_2}(G+H)}.
```

Before any continuation all prefixes have the same signed address-mask profile. Only the zero mask can be nonzero and its value is $`2^{-b_0/2}`$. For the known one-layer continuation $`R_H^\dagger`$, the zero-mask signed paired-X moment is the displayed equality kernel. It equals one when $`G=H`$, and at most one half otherwise. Per-profile RMS accuracy $`1/(1024\sqrt M)`$ entails error at most $`1/1024`$ at the zero mask. Any two distinct $`G`$'s must therefore have distinct records under a decoder required to answer all one-layer continuations. This needs at least $`b_0^2=\Omega(N)`$ bits.

Matching $`H=G`$ returns exactly as the identity. With $`G\ne H`$, for every fixed address the same moment is at most one half, whereas any sign frame at error $`\epsilon`$ would have that row within $`2\epsilon`$ of $`+1`$ or $`-1`$. Thus different matches are incompatible. Even the original promise that the prefix has *some* returning continuation permits this counterexample. The stronger promise about the queried continuation is the distinction. The same information lower bound also holds for the **joint** signed probe with a dirty Bell projector. The normalized dirty partial trace of $`R_H^\dagger R_G`$ is $`\alpha I`$ on the logical wires, where

```math
\alpha=\mathbb E_{b\in\mathbb F_2^{b_0}} 2^{-| (G+H)b |/2}.
```

To see this, condition on the computational $`b`$ string. Averaging an independent $`a_i`$ bit gives one if the two key parities agree and $`\cos(\pi/4)=1/\sqrt2`$ if they differ. The mean is independent of the tag. The joint zero-mask signed moment is $`\alpha^2`$. It is one on a match. For different matrices, the kernel has measure at most one half and every nonzero image has weight at least one, so $`\alpha^2\le((1+1/\sqrt2)/2)^2\lt 0.73`$. The separation uses the Bell success probability and the signed logical probe on that same event.

With identity middle word there are consequently at least $`2^{b_0^2}`$ different connected components even when allowing every actual one-layer prefix and suffix at this width. Each of these exhibited components has the identity as an anchor, since matching echoes are exact. A count of connected components would already spend the entire packing budget while counting the same sign table repeatedly.

### A fixed returned layer can unmask a zero signed profile

The paired-X profile also loses a literal phase quadrature on returned words. The prefix $`S_s^\dagger D_f`$, with clean zero and arbitrary dirties returned, has zero signed profile for every table. For a fixed address the relative phase of the tag Bell pair is $`-i(-1)^{f(x)}`$, whose real part the paired-X test reads. The fixed one-layer continuation

```math
\mathrm{CNOT}_{s\to c}\,(T_sT_c)\,\mathrm{CNOT}_{s\to c}
```

implements $`S_s`$ at clean zero and restores the clean wire. It gives the full signed profile of $`D_f`$. The paired-Y quadrature with one Pauli Y and one Pauli X distinguishes this family at the prefix. The arbitrary-table prefixes use the [dirty-indicator and bilinear-lookup construction](../../docs/BLOCKED_BILINEAR_LOOKUP.md) and have $`O(\log n)`$ depth. This example concerns a record of a single signed profile, with no fixed-depth claim about the arbitrary-table prefixes.

## Two layers at exact return, or at fixed error without a clean qubit

A second limited step is available using the pinned three-layer trace profile net. Every complete sign table approximated by an actual word of at most four native layers, with zero or one clean and occupied error $`\delta\le 1/32`$, has a polynomial-size record for the **exact table**. Here is the transfer of the pinned result to this sign family.

1. Transport the first native layer into the physical input frame. Choose a Pauli $`P`$ flipping the tag and preserving the clean code. Vary the address, idle and dirty Pauli labels, and tag and clean Z labels. The allowed variations' activation syndromes on the independent first-bank axes have codimension at most $`k+1`$, where $`k`$ is the clean count. Their annihilator corresponds to the intersection of the first axis span with the span of tag and clean Z. The syndrome coset has a representative of weight at most $`k+1`$, by independent columns of its constraint matrix.
2. Conjugating $`P`$ through the first band now gives at most four signed Pauli terms with weight sum at most two. For each term $`Q`$, apply the [three-band trace net](ROBUST_DECISION_BIAS.md#complete-return-four-band-floor) to the expectation of $`P^\dagger BQB^\dagger`$ in the tag-zero and clean-zero slice, averaging spectators and dirties. Here $`B`$ is the three-band remainder. This net is for normalized $`L^2`$ error and has record length polynomial in the number of logical bits and the logarithm of the resolution. Set the sliced accuracy to $`1/(128\sqrt M)`$. The bound yields entrywise error at most $`1/128`$ on the $`M`$ addresses. Specifying the address translation $`u`$ of $`P`$ takes $`p`$ bits.
3. On tag zero the ideal conjugation gives $`(-1)^{f(x+u)}`$ after stripping $`P`$. The initialized forward and inverse comparison gives row error at most $`2\delta\le1/16`$ for the averaged actual conjugation. Adding the net error leaves the sign unambiguous on every row, so the record decodes the entire exact Boolean table. The record remains polynomial at this resolution.

For two-layer prefixes with an **exact** compatible continuation, the same relative-word argument applies with a four-layer relative, already exact on the occupied subspace by the hypotheses. Store its sign function using the four-layer table record above. For a **zero-clean** two-layer prefix at error $`1/64`$, the same conclusion holds under approximate compatibility. The physical relative word is within $`1/32`$ in full-space norm of the desired sign unitary. The [four-layer preservation theorem](FOUR_LAYER_OPERATOR_RIGIDITY.md#5-four-layer-preservation-and-the-zero-clean-witness) rounds every preserved computational Z and every dirty X and Z exactly. The result is diagonal on the logical system and identity on unconstrained work. Its literal diagonal entries have unit modulus in the native ring and are eighth roots, so the comparison at $`1/32`$ is exact. Stable compatible-continuation classes and the canonical decoder then follow as before, now with a polynomial-size prefix record.

For two-layer prefixes at fixed error **with one clean**, the same four-layer theorem rounds clean return exactly. All prefixes sharing a compatible continuation therefore have exactly the same image of their initialized subspace. It does not supply occupied logical/dirty commutation rounding. The four-layer table record still bounds the list of possible nearby target differences relative to a fixed supplied continuation, but this list does not by itself identify a canonical prefix independent of that continuation. This is the precise missing inference for extending this proof to two layers in the original model.

### A Pauli midpoint and a probabilistic reply for the generic midpoint

One fixed-error one-clean class does allow the two-layer record. Suppose the prefix transports its clean Z to a Pauli. Exact clean preservation of the relative word makes this the same midpoint Pauli for every prefix sharing a compatible continuation. The [Pauli midpoint theorem](ONE_CLEAN_MIDPOINT_RIGIDITY.md#pauli-midpoint-consequence) gives occupied preservation of each target-preserved Pauli at this error. The preceding eighth-root argument applies on clean zero. Thus this class has the same deterministic polynomial-size record with the actual continuation as side information.

Even for the generic midpoint there is a probabilistic record for *approximating the target table* when one compatible continuation is supplied. Fix a Hamming error fraction $`\beta>0`$, and let $`\mathcal H`$ be the family of all exact four-layer comparator labels from the preceding polynomial-size record. Choose a single address sample of size $`O((1+\log|\mathcal H|)/\beta)`$ that separates every pair in $`\mathcal H`$ at relative distance at least $`\beta`$. The choice exists by sampling with replacement and union bounding over pairs. At every sampled address, obtain the realified unit column of the actual prefix on tag one, with idle, dirty and clean inputs zero. Record the signs of its projections on $`O(\log(s/\alpha))`$ independent public Gaussian hyperplanes, where $`s`$ is the sample size. These are classical measurements of the circuit description by the offline encoder.

Given a compatible continuation, the decoder finds any canonical compatible prefix and comparator table, using the supplied continuation. The two prefixes on the sampled column differ by the comparator difference sign up to norm $`1/32`$. Random hyperplane signs of the sign-adjusted unit vectors disagree with probability at most $`2\arcsin(1/64)/\pi\lt 0.011`$. A majority on each sampled address and a union bound recover all sampled difference signs with probability at least $`1-\alpha`$. A consistent label in $`\mathcal H`$ is within Hamming fraction $`\beta`$ of the actual relative table. Adding it to the decoder's reference table finishes the approximation. The encoder need not know the later continuation. The fidelity event is per fixed pair of prefix and continuation over the public randomness. This is a table-decoding statement. It supplies neither a deterministic simultaneous guarantee over all continuations nor a record of the actual physical signed moments at their full precision.

### A direct record when the flanks activate few probe axes

There is a separate unconditional baseline with a fixed middle word $`B_0`$ supplied to the decoder. Let $`P(u)=Z_{\rm address}^{u}X_s`$ on the output and let $`\Pi_c=(I+Z_c)/2`$. With normalized full trace $`\tau`$, the original initialized signed moment before any dirty projection equals

```math
2\tau\big[(S^\dagger P(u)S) B_0 (A X_s A^\dagger)(A\Pi_c A^\dagger)B_0^\dagger\big].
```

This follows by transferring the transposed input Pauli through the Choi contraction. If the flanks $`A,S`$ are Clifford, one stores only the two signed Pauli images at the input and the $`p+1`$ signed Pauli pullbacks at the output. This takes $`O(qn)`$ bits on $`q`$ physical wires. If each flank includes one native layer, keep only axes that anticommute with at least one of those generators, after absorbing the fixed Clifford walls. The Clifford-gauged generators preserve their signed products. Any skipped axis commutes with the respective full probe family and all kept axes of the same layer, so it cancels. With $`k`$ retained axes in total the exact record has size $`O(q(n+k))`$. It is below the packing scale at square-root width if $`k=o(\sqrt N)`$. The matching construction shows why assigning polynomial size to the number of generators alone cannot remove this qualification. This direct estimate treats the original logical signed measurements without a dirty Bell projection.

## Consequence for the two-wide-layer problem

The exact record above compresses an exterior one-layer choice *with the actual remainder as decoder input*. It preserves the complete initialized operator and all its signed measurements. It does not encode the whole depth-d word independently of a continuation or give a way to encode the anchors shared by different compatible components. At fixed error the original one-clean model still lacks occupied rounding for the four-layer relative. Even in the zero-clean or exact regimes with a two-layer conditional record, the decoder needs the actual remainder and an independently bounded family of completed anchors.

A next sufficient step is a joint description of the anchor profiles for the inherited two-wide-layer reduction, with a bound $`o(N)`$ at RMS $`1/(1024\sqrt M)`$. The [bent-state obstruction](TWO_BANK_BENT_STATE_OBSTRUCTION.md) excludes a direct small-fiber inference from a single large dressed overlap in the relaxed product-stabilizer model. Such a proof must allow exponentially many physical return components with identical logical output. Recording the profiles for inadmissible continuations or storing a component label would violate the displayed lower bound. The successive-physical-layer version would additionally need a bound uniform at every fixed depth. The real and phase-dressed general asymptotic gap is unchanged.

## Reproduction

```bash
OPENBLAS_NUM_THREADS=1 python -B scripts/certificates/returned_sign_profiles/verify_return_conditioned_record.py
OPENBLAS_NUM_THREADS=1 python -B scripts/certificates/returned_sign_profiles/verify_one_bank_continuation.py
```

Run from the repository root. The first replay checks the one-layer Pauli and dirty Bell traces and tests signed Walsh updates on occupied blocks with clean leakage. The second independently checks the rank formula, the returned tag phase, low-activation probes and the conditional sign comparison. The two-layer rounding and the information bound are analytical.
