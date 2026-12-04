# Exact four-bit Choi certificate

This directory contains the finite, exact-arithmetic premise of the
[one-clean six-layer lower bound](../../../research/depth/CHOI_SIX_LAYER_LOWER_BOUND.md).
The accepted theorem concerns phase-dressed complex magnitude frames with
one clean input and $`b=O(2^{n/2})`$ dirty workspace.
The analytic proof explains its conversion into an asymptotic obstruction.
Replaying these inequalities alone is not an independent proof of every
analytic lemma.

## Run

From the repository root:

```bash
python scripts/verify_choi_six_layer_certificate.py
```

The entry point also works by absolute path from another working directory.
It requires Python 3.10 or newer and a GCC- or Clang-compatible C++17 compiler,
selected by the `CXX` environment variable or the command `c++`. Missing
compilers fail the check; they do not skip it. No optimizer, network access,
or third-party Python package is used. The original C++ sources use GCC/Clang
population-count and trailing-zero intrinsics.

The repository entry point authenticates all nine members before execution,
copies them into a temporary directory, clears Python optimization for the
child checkers, and suppresses bytecode files. The original driver compiles
its two executables into another temporary directory. Tracked sources and
expected data are never overwritten.

## What is checked

- Two different C++ enumerations cover all 417,199 binary support subspaces
  in eight coordinates and reproduce exactly 29 exceptional directions.
- Integer Python checkers reconstruct all 14,848 rational frame witnesses,
  covering 1,112 reduced phase forms and all their cosets.
- The independent full-matrix replay verifies Gaussian-integer Gram
  projectors, Schmidt ranks, and fourth-root phase maxima by an angular
  sweep. The other phase replay uses convex hulls.
- The minimum corrected fourth-root score is
  $`3515617905/100000000=35.15617905`$, strictly greater than 32.
- Exact rational rounding certifies the 1,024-angle grid with corrected
  score strictly greater than 32.0003, including the prescribed
  $`1/64`$ operator error.

Support dimensions at least six use the proof's analytic permutation bound;
the enumerators still count those spaces. The remaining ordinary supports
use the independently implemented tree recurrences. All comparisons used
for certification are integer or rational. Floating-point formatting in
the original C++ output is diagnostic only.

## Provenance

The nine source/data members are byte-for-byte copies of the independently
audited certificate embedded in the report `tree-frame-t-depth.pdf` from
the six-hour research run of 3 December 2026. Their individual hashes are
recorded in [PROVENANCE.json](PROVENANCE.json). The original embedded ZIP
has SHA-256:

```text
32cb706f76b756c43ae1ac4f03b02ef6fe7b1a413fe91c51077903327347bd15
```

The original ZIP and exploratory archive are not needed at runtime and are
not copied into the repository. The
[repository entry point](../../verify_choi_six_layer_certificate.py) adds
provenance validation and portable working-directory/environment handling;
it leaves the imported scientific comparisons unchanged.
