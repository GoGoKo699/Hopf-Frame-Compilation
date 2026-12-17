# Removing clean inputs from an exact returned XOR by ternary routing

[Clean-code contract](DIRTY_PROMOTION_OF_CLEAN_QUERIES.md#1-the-source-is-a-complete-query-not-a-prepared-state) ·
[Earlier packing problem](PARALLEL_CLEAN_PROMOTION.md#7-structured-packing-concentration-is-paid-radix-compression-is-not) ·
[Relative clocks](RELATIVE_CLOCK_WINDOWS.md)

## 1. Exact promotion with additive depth

Let V use K clean bits A to perform an exact XOR on an arbitrary
payload of L bits. In a fixed orthonormal basis of the data D it acts as

```math
 |0^K,d,t,w\rangle\longmapsto
 |0^K,d,t\oplus f(d),w\rangle ,
```

where t is a computational target word. The payload contains D and t.
The private dirty work w is arbitrary and returned. An overall constant
phase on the displayed code is allowed. Outside that code V can be
any unitary consistent with the displayed action. No basis change on D
need be available. Let V and its actual inverse have T-depth at most d
and let B bound their T-count, elementary Clifford count and width.

There is a zero-clean exact returned XOR of f with native bounds

```math
 D_T=O(d+K\log(K+2)+1),\qquad
 T,G,w_{\rm dirty}\le 2^{O(K+1)}(B+L+1).
```

All data, targets and private work can be entangled with a reference.
The construction duplicates registers in the circuit layout. It never
assumes that the unknown data in different slots agree. The K=0 case
is immediate, with any constant phase removed by the copying echo below.

## 2. A reversible compression on three keys

For $`m\ge2`$ use three m-bit keys a,b,c interpreted as unsigned integers.
Perform the following disjoint exchanges, with all unlisted triples fixed.

| First triple | Second triple | Range |
|---|---|---|
| $`(1,b,c)`$ | $`(b,0,c)`$ | $`b\ge2,\ c\ge1`$ |
| $`(1,1,c)`$ | $`(c,1,0)`$ | $`c\ge2`$ |
| $`(1,1,1)`$ | $`(2,2,0)`$ | Single pair |

Every triple on the right contains a zero and has first key at least
two. The left column exhausts the all-nonzero triples with first key
one. Consequently **if the three keys are nonzero, the high m−1 bits
of the new first key are nonzero**. This implication suffices even
though other inputs can also have nonzero parent keys.

For the first row, let B toggle the low bit of b when $`b\ge2`$.
In the coordinates after B the desired exchange is the affine
involution $`P:(a,b)\mapsto(b\oplus1,a\oplus1)`$ restricted to
the transformed pair set. Indeed B sends the left key pair to
$`(1,b\oplus1)`$ and fixes the right pair $`(b,0)`$. P interchanges
these exactly. Undo B afterwards. Use the same construction with
c for the second row and leave b alone. For the third row P is
translation by the binary difference of the two triples.

In each of these coordinates let H mark the union of the two sets
being exchanged. It is invariant under P. Toggle a private dirty bit
by H, perform P controlled by the new bit, undo the H toggle and
perform P controlled by the old bit. Since $`P^2=I`$ and H is
invariant, this realizes exactly the restricted P and returns the bit.
The H toggles and B use [Boolean queries](VIRTUAL_FUNCTION_ARITHMETIC.md#1-the-exact-boolean-query-and-its-native-schedule)
on at most 3m inputs. A controlled swap uses three layers of
controlled XORs with read-only common controls, and controlled bit
complements are Clifford. Thus the compression has
$`O(\log(m+2))`$ depth and $`2^{O(m)}`$ volume on arbitrary inputs.

## 3. Routing an occupied slot

Use $`h=3^{K-1}`$ arbitrary leaves for $`K\ge1`$. Each leaf carries a
K-bit key and its own L-bit payload. Arrange the leaves in a complete
ternary tree. At a node with m-bit child keys, first move the payload
of the first child whose key is zero to the left position, by a swap.
If there is no such child leave the payloads alone. Then apply the
compression above to the three keys. Retain the high m−1 bits of the
new left key and the left payload as the parent. All unused bits stay
in the reversible circuit. This defines a permutation R.

Inductively, a zero parent key certifies that its representative is the
payload of an original leaf with zero K-bit key. Indeed some child
key must have been zero, and that child's representative was moved
to the left. At the root this is a **single physical bit** a.
For K=1 the single leaf already has this property.

A conditional exchange of L payload bits needs three layers of
conditional XORs. Each target uses a Boolean function of its source
bit and the unchanged keys, with private returned work. Apply the
[dirty Boolean query](VIRTUAL_FUNCTION_ARITHMETIC.md#1-the-exact-boolean-query-and-its-native-schedule)
in parallel for all these functions. This costs $`O(\log(m+2))`$
T-depth and $`(L+1)2^{O(m)}`$ volume per node. Unused payloads are
arbitrary. Parallel nodes have disjoint registers. Summing over
K−1 levels gives $`O(K\log(K+2))`$ depth and
$`(L+1)2^{O(K+1)}`$ volume for each direction of R.

## 4. Use the certificate without reading any unknown label

Give every leaf a private arbitrary word y of the output length in
addition to the data D and internal target t. Include y in the routed
payload, at most doubling L. The operation C adds t into y only on
a zero key, by the same dirty Boolean query. Chronologically run

```math
 C,\ V,\ C,\ V^\dagger
```

at every leaf concurrently. On a zero key this adds f into y, returning
the data, t, key and every helper. On its orthogonal complement C is
the identity at both visits, since the exact unitary V maps the
zero-key subspace onto itself and preserves its complement. This
cancels arbitrary motion on the complement. Call the complete parallel
operation U. It preserves **every** key label. No control of V is used.

Work in the packed coordinates and place the actual data in the root
representative slot, leaving its t and y arbitrary. Run
$`W=RUR^\dagger`$. The permutation of payloads depends only on keys
and is exactly undone. Thus all keys return, and on a=0 the root
word y changes by the required f of the actual data. Other y words
can also change. There is no promise about the change of the root
word when a=1.

Let E copy the root y into the external output by XOR conditioned on
a=0. Execute $`E,W,E,W^\dagger`$ in chronological order. This adds
f to that output for a=0 and is the identity for a=1. All other
changes cancel, including the action on every unselected leaf.
Repeat the complete echo conjugated by X on a. Exactly one echo
contributes on each input and the root key returns. Every equality
is an operator identity, since the data basis spans the payload and
the entire construction is coherent.

The number of sequential calls of V, R and their actual adjoints is
constant. The leaf phase and copy tests use at most
$`O(\log(K+2))`$ extra T-depth. This proves Section 1. Exactness of
the clean-code promise is essential here. No bound for leakage under
parallel repetition is inferred.

[Finite replay](../../scripts/certificates/indicator_transfer/verify_ternary_key_routing.py)
checks the key permutations and the selection and return identities.
An exact 64-column leaf test uses data in the X basis, a minus sign on
the zero-key sector and dense mixing on its complement. Substituting
the forward word for the actual inverse fails this test.
