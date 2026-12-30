# R5 matched original zero-field development: completed 96000/96000
2026-12-30 Shanghai. Owner approved 15:24:52. Original protocol frozen dced1754: two specified τ, R5 same physical time/step and paired rates, 4 independent chains, common noise across masses, no confirmation, no A/B, no rerun. R5 receipt elapsed 258.88s. R6 separately running under the same combined authorized cap, not complete in this commit.

| τ | R4 χ | R5 χ | χ5/χ4 | R4 xi | R5 xi | xi5/xi4 | R4 loop gain | R5 loop gain |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| −.234 | 3.0903 | 3.7140 | 1.2018 | .5982 | .6994 | 1.1692 | .09575 | .11205 |
| −.15625 | 4.0962 | 4.9701 | 1.2133 | .6855 | .8004 | 1.1675 | .07889 | .09406 |

Fine nominal physical xi uses L_box=2πR/9 with the second-moment proxy; this still cannot exclude cutoff cusp artifact or measure true asymptotic length. χ increases ~20%, not flat, but less than R² benchmark 1.5625 (not a claimed exponent). ξ increases ~17%, not proportional to R on these two points. q clock increases from 2.784/4.032 to 3.888/4.752 s. The actual restoring feedback still only ~9–11%, not near total cancellation. At the two masses R5 (ell,B0)=(.36933,.04138),(.27659,.02602); signed B_A=.05615/.03642 dominates, B_G=−.01300/−.01040 opposes, B_C=−.00177/−.00001. Held-out cubic conditional drift risk .03553/.02410 vs empirical critical floor .11756/.07845. Increasing relative to R4, not yet a proof either of divergence or saturation. R5 finite burn/step/chain uncertainty remains; all individual/split diagnostics preserved. No change to original first gate INCONCLUSIVE. R6 next, no added step budget.
Full raw 15943887 bytes privately backed up and checked by SHA256; Git contains receipt and all reproducible diagnostics, no unauthorized binary export.
