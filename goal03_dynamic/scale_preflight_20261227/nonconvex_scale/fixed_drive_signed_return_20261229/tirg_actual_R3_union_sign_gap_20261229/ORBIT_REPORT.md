# Strict improvement of actual R3 union and B sign upper by cubic-orbit drift variance

The true original positive-drive stationary density and the noncentral comparison Gaussian (constant mean only at zero mode, precision depending on K) are invariant under the full 48 signed spatial permutations. Therefore for Z_B=sum |D_k|² on B, Z_AB on the selected four representatives, the true expectation is exactly the expectation of its cubic-orbit average. This allows the existing original density-radius inequality to use **centered orbit-averaged Gaussian variance**, not the larger unaveraged variance. The same physical p_B and auxiliary union p_AB sign inequalities in REPORT.md then hold with sharpened drift moments.

The calculation reused the archived original moments.py contraction construction for D_k (included unchanged in upstream/ with its original exact hodge_force/check.py dependency), not a new fit. Orbit_drift.py preserves signed integer coefficient intervals rather than absolute-value bounds until after summing each orbit. For each normalized centered Wick word w of rank d, the original rounded-contraction coefficient interval in units 10^-8 is [l_w,h_w], outward integer rounding of the signed sum XX with its explicit product-rounding error EE. The script reproduces all 18 original unaveraged per-shell nonconstant rank moment upper values to their displayed outward rounding, independently checking the interval conversion. It then maps every sorted momentum-word key through all 48 signed permutations, chooses the least key, adds signed interval endpoints over the orbit, and verifies actual orbit cardinality from the distinct transformed keys. Normalized Wick covariance is diagonal in sorted momentum words with the usual repeat-factorial norm; the cubic group preserves both precisions and repeat multiplicity. Consequently the orbit-projected contribution of one orbit O is its repeat-factorial times max(|sum lower|,|sum upper|)^2/(|O| 10^16). Each nonconstant rank and orbit is computed by exact integer/rational operations; float values only display the results. The union shell weights are (1,1,2), justified because c_A,c_B have identical cubic orbit. No assumption that actual camera-conditioned weights share this symmetry: this is the **unconditional true stationary physical force norm** only.

The strict archived R3 comparison improvement is:

| Quantity | Previous bound | cubic-orbit bound |
|---|---:|---:|
| gamma centered Z_B variance | .070702940665499025 | .054442165124730717 |
| mu real B drift squared | .596241252357122144 | .568542735672438756 |
| original p_B² upper | .012138028340167896 | .011574153601259478 |
| mu real union drift squared | .738808390892559561 | .688285584227548983 |
| auxiliary p_AB² upper | .015040350111898139 | .014011828088807034 |
| union static sign upper | .009129882984757663 | .008505543414986642 |
| A-containing odd static square-root variance | .001311152819785192 | .001221490708148558 |

New conservative auxiliary five-frame sign-synergy ceiling δ <= .013924865125531838 by the previously inherited original B lower; still far too loose to prove δ=O(p_B²) on a critical family. The B upper tightens another 4.65% **using only mathematical orbit averaging**, with no new physics or confirmation. This augments the independent B06 finite anchor, not the user's other worker's newer unpublished calibration. The reference odd A-content gap 140.870 unchanged and even shape contribution still must be paid.

Reproduce locally (Python+NumPy, no data acquisition):
```sh
python -B check.py
OPENBLAS_NUM_THREADS=1 python -B orbit_drift.py
python -B orbit_price.py
sha256sum -c SHA256SUMS
```
The orbit log is a recorded diagnostic, including variable runtime; rerunning writes ORBIT_RESULT.json but does not regenerate the archived log unless redirected. True physical density-radius and original moment conditions are inherited as before. No Gate D pass.
