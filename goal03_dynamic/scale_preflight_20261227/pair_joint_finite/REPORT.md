# Three-pair finite-lag common-time source: strict intermediate interval

Same original 123-mode active continuous stationary protocol, original camera and h=.004. No new trajectories, no confirmation data. The three pair weights are unchanged from the previous verified zero-lag derivative: 22893/400000 (ad), 14053/400000 (ac), 1/4 (dc). Normalize each pair by its respective positive K_ij(h).

**Result**: the exact common-time (P+S) part of 1e6 sum w H_ij(h)/K_ij(h) lies in [0.09307499598052622598, 3.17243755256643356170]. This established positive sign belongs to the common-time source, not the full lagged observable: the remaining true-semigroup integral has not been priced. In particular the former lower bound 0.2261658483645 for the zero-lag derivative cannot be added to this new interval or used as a finite-lag value. The new static amount gives a very limited remaining negative-error budget, 0.09307499598 micro-units, for the pair-only sign. This is an intermediate result; no KL bound, scale slope, Gate D or Phase04 status changes.

## Construction and independent verification
See PREPARED.md for exact Duhamel decomposition and coefficient rounding. The joint source comprises signed common-time Wick coefficients before norms. The independent counted assembly agrees on all 2,017,332 keys and both integer limbs; 14,714,968 attempted terms are included in the source grid error of 0.00485593944 micro-units. The degree-six trial is frozen and checked with the original low-order interval algebra. Rank 7 and 8 streams contain 2,361,188 and 31,142,228 rows respectively. The rebuilt 144-band Gram matrix exact SHA256 is bbedee846ab87e34bbe8193697d76069101bdce318b42fd3cdae3d01f4ed54ec. High residual assembly includes signed S before norms. The eigen/inverse support certificate uses fixed rational parameters, not the floating optimizer result as a proof. Independent audit verifies original matrix source and hash, exact inverse multiplication, stream hashes, and re-evaluates the rational prices using scalar loops. All passed.

- center: [1.756441443890434744856, 1.756441443890811165974]
- low/high defect and grid fee: <= 0.03547572131147166564
- lower support charge: <= 1.62789072659843685324
- upper support charge: <= 1.38052038736415073009

## Reproduction
The scripts expect the original repository checkout at /tmp/tirg-active and the original 144-band reconstructed in the parent directory band144. Use the same source and environment as ../pair_joint_combo/REPORT.md. With OPENBLAS_NUM_THREADS=1, run static_combo.py, audit_static_grid.py, prepare.py, stream.py, grid_compact.py, price_static.py, audit_price.py in this directory. Scripts writing exclusive files require a fresh output directory. The two raw streams are reproducible and omitted from the Git tree; their hash/count receipts are included in grids.json.gz in the durable complete archive. This is a computational proof checkpoint, not a final physical lag or KL certificate.
