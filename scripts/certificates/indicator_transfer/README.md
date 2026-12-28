# Returned-indicator and sign-promotion replays

The finite replays support these proof homes.

| Proof | Replays |
| --- | --- |
| [Four-pass conversion](../../../research/depth/LOG_STAR_FRAMES.md#four-pass) | [Principal-plane Gram identities](verify_four_pass.py) by rational interpolation, including the six-pass comparison |
| [Four-corner normalization and fixed-clean recovery](../../../research/depth/NORMALIZED_INDICATOR_TRANSFER.md) | [Four corners](verify_four_call_read_only_indicator.py), [ranked convolution](verify_ranked_read_only_convolution.py), [essential source adapter](verify_indicator_gauge_and_fixed_clean.py), [compensation](verify_fixed_clean_compensation.py), [spectral sharpening](verify_read_only_indicator_sharpening.py) |
| [Bilinear recovery](../../../research/depth/NORMALIZED_INDICATOR_TRANSFER.md#bilinear-recovery-and-a-test-for-asymmetric-masks) and [parallel fusion](../../../research/depth/POLYNOMIAL_OVERHEAD_INDICATOR_FUSION.md#parallel-block-fusion) | [Quotient and single-bank tests](verify_bilinear_recovery.py), [polynomial recovery and translates](verify_parallel_block_fusion.py), [cubic feedback](verify_cubic_feedback.py) |
| [Relative labels](../../../research/depth/RELATIVE_CLOCK_EXTRACTION.md) and [windows](../../../research/depth/RELATIVE_CLOCK_WINDOWS.md) | [Exact dyadic calibration, extraction and return](verify_relative_clock_extraction.py) and [full residual correction on short clocks](verify_relative_clock_windows.py) |
| [Ternary key routing](../../../research/depth/TERNARY_KEY_ROUTING.md) and [recursive binary shifts](../../../research/depth/SHIFTED_KEY_ROUTING.md) | [Compression, selection and dense mixing outside the clean subspace](verify_ternary_key_routing.py) and [collision counts, reversible shifts and payload return](verify_shifted_key_routing.py) |
| [Signed-clock alignment](../../../research/depth/SIGNED_CLOCK_ALIGNMENT.md) | [Tree products, signed arithmetic and the comparison of displaced labels](verify_signed_clock_alignment.py) |
| [Computational-basis check](../../../research/depth/SIGNED_CLOCK_ALIGNMENT.md#6-computational-basis-check) | [Integer projectors, two-edge products and all comparison columns](verify_clock_projectors.py) |
| [Alternative clock arithmetic](../../../research/depth/SIGNED_CLOCK_ALIGNMENT.md#7-independent-arithmetic-bound-for-the-clocks) | [Split ladders, disjoint targets, addition and inverse](verify_clock_ladders.py) |
| [Signed-clock translates](../../../research/depth/COHERENT_COUNTER_SOURCE.md#signed-clock-translates) | [High-bit echo, full columns, sector parity and hidden point predicates](verify_signed_clock.py) |
| [Pinched polar promotion](../../../research/depth/PINCHED_POLAR_SIGN_PROMOTION.md) | [Literal control](verify_controlled_native_word.py), [polar and signal](verify_dirty_pinched_polar_promotion.py) |
| [Polynomial indicator sketches](../../../research/depth/INDICATOR_SKETCH_LIMITS.md) | [Interpolation and Walsh spectrum](verify_indicator_sketch.py) |

Run from the repository root with Python, NumPy and SciPy installed.

```bash
for check in scripts/certificates/indicator_transfer/verify_*.py; do
    OPENBLAS_NUM_THREADS=1 python -B "$check" || exit
done
```

The all-size claims follow from the analytic proofs. The checks cover
finite arithmetic, operator identities and small matrix examples.
