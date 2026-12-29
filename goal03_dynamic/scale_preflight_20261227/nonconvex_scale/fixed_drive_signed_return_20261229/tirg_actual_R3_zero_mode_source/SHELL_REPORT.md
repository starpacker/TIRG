# B06 R3 independent nonzero-shell bounds and signed mass-difference term

See integration/B06_NONZERO_SHELL_CROSSCHECK.md for provenance, physical limitations, and low-pass covariance criterion. This directory contains exact rational interval replay. Original R3 true connected S0 and first shell S1 are the B06 worker's intervals; additional S2,S5 conservatively rounded from original MATCHED_SCALE_PREFLIGHT.md (same original zero-field stationary comparison). No physical calibration trajectory used from uniform-field path.

In B06's notation r=S0/S1-1, the actual difference term at R3 is exactly

Delta/r = 1/(9 S0_eng) - 1/r = 1/(9 S0_eng) - S1_eng/(S0_eng-S1_eng).

The physical scale here is κ=1, and S_phys=S_eng/R, V=R³. This expression is decreasing in S1. It is increasing in S0 on the certified R3 bracket: the derivative sign is equivalent to 9 S1>(1-S1/S0)², whose worst corner is verified by exact rational. Accordingly, the corners (S0lo,S1hi) and (S0hi,S1lo) give a strict, correlated interval without independently maximizing shared ratios:

Delta/r ∈ [-0.016211246378606166, 0.009812038263682522].
Together with the new actual |D|<=0.028213065495101002,
D+Delta/r ∈ [-0.044424311873707168, 0.038025103758783524].

This finite-box signed sum is a conservative envelope, not an assumption that endpoints occur together. The upper is still larger than the worker's large-R .0097 conditional stability threshold. It does not close the critical xi question and cannot be extrapolated. It makes explicit which actual combination still matters, instead of asserting Delta/r negligible. The exact nonzero-shell consistency bounds are in SHELL_RESULT.json; their overlap with original xi provides an independent finite R3 check but does not establish a pole law. No new samples or gate change.
