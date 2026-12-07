# Clean-workspace tradeoff for fixed-accuracy frame depth

A complete fixed-precision Hopf frame admits constant native T-depth with the retained square-root T-count and dirty-width orders if one supplies an arbitrarily small fixed positive exponential fraction of initialized workspace. The guarded logical subspace in [polynomial feature compression](POLYNOMIAL_FEATURE_COMPRESSION.md) supplies these initialized cells for sparse supports.

## 1. Statement for complete compressed frames

Let $`M=2^q`$ and let L be a fixed precision integer with $`L\ge6`$. For every fixed $`\delta\gt 0`$, both the complete real and the prescribed phase-dressed complex Hopf families on q qubits admit a complete initialized-isometry compiler with error $`2^{-L}`$, using

```math
 D_T=O_{L,\delta}(1),\quad T=O_{L,\delta}(\sqrt M),\quad
 b_{\rm dirty}=O_{L,\delta}(\sqrt M),\quad
 G=O_{L,\delta}(M),\quad
 a_{\rm clean}=O_{L,\delta}(M^\delta).
```

This includes clean leakage, dirty return, literal phases and reference entanglement. All estimates concern the same word. The actual reversed word has the same orders.

A variable version uses an integer $`k\ge3`$ for the native lookup. Uniformly in k, it has

```math
\begin{aligned}
 D_T&=O_L(\log(k+2)+\log\log(q+4)),\\
 a_{\rm clean}&\le {\rm poly}(q+2) 2^{O(q/k)}.
\end{aligned}
```

The other counts stay in their stated square-root/linear orders. One may replace the depth bound by $`O_L(\log(k+2))`$ at extra clean cost $`2^{O_L((\log(q+2))^C)}`$ for an absolute fixed C. The variable-k version can always use the original dirty-only compiler when k exceeds q and its $`O(\log q)`$ depth is already smaller.

## 2. Exact clean-assisted indicator with linear native counts

Consider an a-bit address x and an arbitrary $`2^a`$-bit bank Y. First consider a prefix of length s and divide it into $`\min(k,s)`$ nonempty balanced chunks. For one chunk of length $`u\le\lceil s/k\rceil`$ when $`k\le s`$, fan out its address into private initialized copies, and compute its full one-hot list by parallel exact equality comparators. Each comparator has an ordinary bounded-arity Toffoli-tree implementation of depth $`O(\log(u+2))`$ on $`O(u+1)`$ cells. Folkertsma and Speelman, [Theorem 1.1](https://arxiv.org/abs/2612.02413), replace that exact native circuit by an exact returned fixed fanout-depth word on

```math
 W(u)={\rm poly}(u+1)\,2^{O((\log(u+2))^2)}
```

clean cells. The fanout and native one- or two-qubit gates in a depth layer have disjoint supports, and every fanout is charged as its elementary CNOTs. It is also safe to budget $`O(W(u)^2)`$ elementary Cliffords per flattened word. Corresponding equality layers share physical T depth across all address labels and chunks.

In a target's Hadamard chart, use the exact phase for $`Y_j`$ times the product of the chunk's flags corresponding to row j. The selected addresses match exactly one joint flag tuple. For a growing number of controls, compute the conjunction of the chunk flags into a private arbitrary bit by the retained [returned dirty conjunction](../../docs/DIRTY_SUM_COMPRESSION.md#6-indicator-and-complete-frame-consequences), difference a CZ against before and after its toggle, and undo the conjunction and initial CZ. This whole monomial returns its arbitrary private work. Private phase helpers are disjoint across j; shared selector bits are read-only Clifford controls in the conjunction schedule. Thus the complete product phase costs $`2^s{\rm poly}(k)`$ T gates, dirty cells and elementary Cliffords, at $`O(\log(k+2))`$ native depth. Hadamards on Y give the exact selected bit toggle. Reverse the actual equality and fanout words to return all clean copies, flags and helpers. Literal phase is exact. If a clean comparator includes a common projective phase, it cancels against its actual reverse.

The comparators together cost at most $`O(2^s)`$ for $`k\ge3`$, including small chunks where the finite word size is bounded. For example the function $`W(u)^2`$ is $`2^{o(u)}`$ as $`u\to\infty`$, so a constant times $`2^{u/2}`$ bounds it for all u. Multiplying by $`2^u`$ rows per chunk and summing gives $`O(s\,2^{s/2+O(1)})=O(2^s)`$ when $`k\le s`$ and $`k\ge3`$. When $`k\gt s`$, all chunks are singletons and their total comparator cost is $`O(s)`$. The maximum initialized allocation is bounded by

```math
 {\rm poly}(a+2)\, 2^{O(a/k)} .
```

The inequality uses $`(\log(u+2))^2=O(u+1)`$. This allocation is returned on every arbitrary address, bank and dirty input to the prefix indicator.

To absorb the $`k`$-polynomial factor in the prefix product phase, reserve an exact short suffix of length $`h=\lceil C_1\log_2(k+2)\rceil`$, with $`C_1`$ a sufficiently large absolute constant. If $`a\le2h`$, the original exact dirty indicator has depth $`O(\log(a+2))=O(\log(k+2))`$ and no added initialized cells. Otherwise take $`s=a-h`$, apply the prefix compiler just described, and use the exact one-prefix/suffix [indicator fusion](POLYNOMIAL_OVERHEAD_INDICATOR_FUSION.md), Sections 2–4. For clarity that method first differences the complete prefix indicator and actual inverse around the bilinear batch $`A_j\leftarrow A_j+zT_j`$, obtaining $`A_j\leftarrow A_j+z[e_x]_j`$ with arbitrary root z, old prefix bank T, and first tree bank A. The exact dirty short suffix propagates this single root difference through a returned tree. Its root echo and two leaf copies then implement the entire bit toggle and arbitrary work return. Only eight prefix source or actual inverse occurrences are needed. The fusion uses no extra initialized work beyond the prefix source, which returns its own code at each ideal boundary.

The $`h`$ choice makes $`2^{a-h}{\rm poly}(k)=O(2^a)`$, with one constant independent of k. The exact short suffix uses $`O(2^a)`$ elementary counts and dirty width and depth $`O(\log(h+2))`$. The bilinear batches, root, tree widths, and inverse copies are linear as in the quoted fusion. Thus the final exact complete indicator has simultaneous $`T,G,b_{\rm dirty}=O(2^a)`$, $`D_T=O(\log(k+2))`$, and the stated initialized allocation. It may be used on arbitrary old indicator contents.

For applications permitting polynomial-in-table-size costs instead of linear count, the suffix fusion is unnecessary. Use the chunk one-hot flags directly and after H on each arbitrary output bit z apply the monomial phase for each nonzero recorded table entry, using $`z\prod_i{\rm flag}_{i,u_i}`$. This is an exact complete word table XOR, with literal phases and the same initialized return schedule. For a q-bit sparse record with $`O(\log(m+2))`$ bits, fixed k sufficiently large reduces its initialized demand to $`m^\delta`$ for any fixed $`\delta\gt 0`$. This is the direct hash-table operation used in sparse coordinate layout.

## 3. Simultaneous query and frame ledger

Use the exact indicator of Section 2 wherever the [R91 rectangular word-query assembly](PARALLEL_BILINEAR_WORD_QUERY.md) uses an H or J indicator. Its additional clean code is returned exactly and can be reused between completed calls. The remaining Clifford linear shears and read-only bilinear batches stay unchanged. The exact comparison on all arbitrary bank and work inputs is unchanged on the enlarged clean code. The linear-size indicator budgets give the original square-root/linear query count ledger, with native depth term $`d(a)=O(\log(k+2))`$ and only $`{\rm poly}(a+2)2^{O(a/k)}`$ additional initialized cells. Exact inverse query calls use the actual circuit in reverse.

Now use [the R98 fixed-precision transfer](QUERY_DEPTH_FRAME_TRANSFER.md), replacing its completed long-query boundaries. The [long-call audit](APPROXIMATE_QUERY_FRAME_TRANSFER.md#3-the-bounded-r98-call-count-and-final-error) bounds their number by $`K_*=4C_E+56`$, independent of q and target. Each has address length at most $`2q+10`$, so the extra clean pad can be reused with total allocation $`{\rm poly}(q+2)2^{O(q/k)}`$. The R98 compatible square-root dirty allocation uses a sufficiently large fixed multiple of $`\sqrt M`$. No T-count loss results from the added counters because the local indicator linear bounds are uniform in k. The original R98 primary clean flag is also charged.

On the exact extended clean code the logical word in each query boundary is unchanged. Hence all R98 accuracy comparisons, including the final prescribed output phases, remain valid without a new accumulated query error. The original ideal source and comparison work may leak only as already measured in R98. The exact clean query wrappers are installed on the entire old arbitrary-work space, so a hybrid does not assume that any old dirty or source flag is freshly initialized at a later boundary.

The native non-query subwords between these $`O_L(1)`$ boundaries have total T-depth $`O_L(\log\log(q+4))`$. Their actual touched physical width, excluding the exclusive idle square-root long-query pools, is at most $`w=2^{O_L((\log(q+2))^{C_2})}`$. To see this from the R98 transfer, use its early stage ledger: the used family/code/paired arrays are bounded by $`2^{O_L(\chi)}`$ with $`\chi=O_L(\log^3(q+2))`$. The short standalone queries, packed layouts, finite source and coefficient registers, capped exact reference words, original logical addresses, and used-work predicates fit inside this touched pool. The separate terminal catalogue arrays and fixed native words satisfy its bound (12), which is still smaller. The literal complex diagonal contributes constant-precision source words outside its long queries. The exclusive long-query pools are disjoint from every retained layout/support register and unused in these subwords.

For the stronger optional depth bound, apply the T-depth/spread version of Folkertsma–Speelman Theorem 1.1 to each such actual native subword on its w touched wires. It acts correctly on arbitrary old inputs and adds only initialized output-returned helpers. The spread of any old Clifford wall is at most $`2w`$, so their clean width bound is

```math
 {\rm poly}(w)\,2^{O_L((\log\log(q+4))^2\log(w+2))}
 \le 2^{O_L((\log(q+2))^C)}
 =M^{o(1)}
```

for some fixed C. The emitted fanout circuit has fixed native T depth and polynomial-in-width elementary counts, hence $`M^{o(1)}`$ T and Clifford overhead.

Their clean implementation is exact up to a common phase. The product of
its emitted circuit and the original word's actual adjoint returns the
joint input vacuum up to that same scalar. This product is used only to
identify the scalar. Its vacuum matrix entry lies in the native ring, so
its unit-modulus phase is an [eighth root of unity](CLEAN_AWARE_DEPTH_OBSTRUCTION.md#42-exact-dirty-return-and-the-explicit-zero-clean-floor).
A suitable power of the literal Clifford scalar $`(HS)^3=e^{i\pi/4}I`$
restores the phase without depth or workspace overhead in the T ledger.

The phase-corrected words are literal exact replacements on the new clean code. All clean source pools can be kept disjoint or reused at complete boundaries; either choice gives the same asymptotic bounds. Bounded q cases use direct literal fixed-size synthesis.

Taking k as a sufficiently large fixed integer depending on $`\delta`$ makes the clean term $`O_{L,\delta}(M^\delta)`$, since the other term is $`M^{o(1)}`$. All remaining dependent calls number a constant. This yields the statement including the simultaneous square-root T and dirty orders. The sparse transfer draws its initialized space from tested logical zeros. Every dirty input remains arbitrary.
