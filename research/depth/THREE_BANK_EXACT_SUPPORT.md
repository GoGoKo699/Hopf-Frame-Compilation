# Arbitrary Boolean tables in exact three-bank Pauli-transfer support

For any Boolean table on p bits, there is a three-native-bank word on q=O(2^(p/2)) physical qubits and an affine map from s in F_2^p to a pair of physical Pauli labels R_s,S_s such that

```
tau(R_s U S_s U†) != 0 precisely when f(s)=1.
```

Each matching X affine space in the transverse three-bank transfer formula has dimension exactly one, on all s. There is no claim of a usable gap: every nonzero coefficient in the construction is exponentially small in q. The full normalized trace is used, with no extra projection or normalization. This is a counterexample to extracting a bounded-degree or low-entropy description of exact support from small hidden matching dimension alone. It does not give an endpoint law counterexample at the frame error and does not construct a returned source.

## Conditional principal inverses

Use a directed acyclic graph with designated source r_0 and sink t_0. For the first floor(p/2) input bits take a binary prefix trie from the source to the left leaves, and for the other bits a reversed binary trie from the right leaves to the sink. Each trie arc is enabled by its required bit value. Between a left and right leaf place one unconditional arc precisely when the joint table entry is one. Subdivide every enabled-by-a-bit trie arc by a vertex active exactly for its required input literal. Unconditional vertices and arcs remain present. This uses r=O(2^(p/2)) vertices. Add one always-inactive dummy vertex, with arcs in one topologically permitted direction to every other vertex, to make the undirected support graph connected without changing active paths.

Use a topologically triangular adjacency A with column-to-row convention. Then $`M_0=I+A`$ is invertible. Let w1(s) be the affine vertex-activation vector and J its support. Every principal submatrix $`(M_0)_{J,J}`$ is triangular with diagonal one. Source and sink are always selected. The unique solution of

```
M0_(J,J) v1 = e_(r_0)|J
```

has $`(v_1)_{t_0}=f(s)`$: its entries are the mod-two path counts from the source in the selected induced graph. For each s there is at most one selected source-to-sink path, because the two tries each select exactly one leaf. Neither the matrix nor the vertex masks require a quantum computation of the inverse to define the control. The matrix may have O(2^p) table-dependent entries, within O(r²).

## Four fixed matrix blocks and affine masks

Take two r-dimensional coordinate blocks and scalar coordinates tau,g, so $`q=2r+2`$. Define the fixed invertible binary matrix

```
M = [ M0      0       0  0 ;
      I       I       0  0 ;
      e_t0^T  0       1  0 ;
      0       1^T     0  1 ].
```

It is block lower triangular with invertible diagonal blocks. Set affine masks

```
a1 = 1+w1,     a2 = M0^T a1+w1,     w2=1+a2,
a=(a1,a2,1,1),       w=(w1,w2,0,1).
```

The explicit block multiplication gives $`M^\mathsf{T}a+w=M^\mathsf{T}e_\tau`$, hence $`a+(M^\mathsf{T})^{-1}w=e_\tau`$. Let P and B be the standard X and Z lists, and take the actual independent Q axes to be $`(Me_j,0)`$. Thus Q has the same isotropic span as P but uses a different actual independent parity list. Each is fully transverse to the middle B. Use the three physical native banks $`U=D_PD_BD_Q`$ with any literal signs. The fixed change to Q uses O(q²) elementary CNOT gates, so the count is 3q T gates, O(q²) Cliffords and q physical sites. The transported anticommutation graph is connected: the initial dummy vertex and all diagonal entries connect the primary block of the B–Q bipartite graph; the other matrix block rows and diagonal entries attach the auxiliaries, tau and g. Every P occurrence attaches to its matching B. This is not a tensor product of finite independent cells. No minimal alternative T-depth of U is asserted.

Choose endpoint labels in XZ order

```
R_s = (e_(r_0),a),
S_s = (0,M^(-T)w),
```

where the source coordinate lies in the primary block. These are affine in s. The outer activation masks are exactly a and w. Choosing Hermitian representatives may introduce literal Pauli signs, which cannot change the nonzero conclusions.

## Exactly two matching paths and one nonlinear support test

Conjugation by a native Pauli rotation keeps a commuting Pauli unchanged. For an anticommuting Pauli it gives two terms of equal magnitude, one with its original label and one with the rotation axis added. For the right and left X banks the anticommuting positions are w and a, respectively, using the left bank backwards from the output probe. Between the two expansions the common X label x has the form $`e_{r_0}+u=Mv`$, with u supported on a and v on w. Thus selected rows where a=0 impose $`(Mv)_{a=0}=(e_{r_0})_{a=0}`$. Those rows are the primary J and the auxiliary coordinates of w2. The selected columns comprise these same two blocks and the one extra g column, while tau is absent. The selected primary solve is exactly the principal inverse that gives f(s) at t_0. The selected auxiliary variables are then uniquely determined by their diagonal block, and the extra g coefficient is free because its column is supported only on the omitted g row. This proves that the common-X affine dimension is exactly one, with its two x values differing only in coordinate g.

At coordinate tau one has $`x_\tau=(v_1)_{t_0}=f(s)`$. The middle Z bank changes only Z labels and only at positions where x has a one. Its transfer is permitted exactly if $`a+(M^\mathsf{T})^{-1}w=e_\tau`$ is supported in x, or equivalently if x_tau=1. When f(s)=0 both paths vanish. When f(s)=1 both paths contribute, with absolute magnitude

```
2^(-(wt(a)+wt(w)+wt(x))/2).
```

Their x weights differ by one, so their nonzero magnitudes have ratio $`\sqrt2`$ and cannot cancel for any literal phases. Also $`\mathrm{wt}(a)+\mathrm{wt}(w)=q+1`$ identically, since both long mask pairs are complements and the two remaining scalar coordinates contribute three. Hence every nonzero transfer is at most $`(1+1/\sqrt2)2^{-(q+1)/2}`$ and at least a constant times $`2^{-q}`$. At fixed additive accuracy the transfer coefficients eventually all fall below resolution.

The example is compatible with an affinity-based inverse theorem for diffuse bases. Its endpoint labels are highly atypical samples from the full Pauli-square law, and the target law at the problem's resolution would ignore these coefficients. Its use is to pin why an argument based solely on exact membership and small hidden rank can still encounter a table-size inverse.

## Reproduction

Run `python scripts/certificates/sign_frame_records/verify_three_bank_support.py`
from the repository root to check small Boolean tables, selected principal
inverses and Pauli weights. The support statement is the all-size
construction above. The [selector packing](SELECTOR_MAGNITUDE_PACKING.md)
uses correlations with weight at the actual resolution.
