# Sensitivity to subtracting the spatially constant zero mode
2026-12-30. Independent check of d6cfd50; no trajectory or change to the sampled observable. The full connected finite-box covariance legitimately includes the constant fluctuating zero mode. The flat real-space first e-fold does **not** assert that all nonzero-mode tails are identical. For each recorded filter and fixed distance, algebraically remove only that constant:
```
C_nonzero(r)/C_nonzero(0) = [C_full(r)/C_full(0)-z]/(1-z)
z=C_zero/C_full(0).
```
At filter l=.15, fixed r=1.0:
| τ | R4 z | R5 z | R4 nonzero normalized trace | R5 nonzero normalized trace |
|---|---:|---:|---:|---:|
| −.234 | .08856 | .05439 | .02358 | .05113 |
| −.15625 | .10965 | .06834 | .02801 | .05756 |

This nominal nonzero-mode tail *increases* whereas the full trace drops slightly, showing sensitivity to finite box constant and long-distance profile. A zero-mode-excluded periodic covariance has exactly zero space integral; it cannot be treated as an exponential positive-tail estimator or used to claim criticality. Complete fixed-distance/filter point estimates retained. The existing statement remains valid precisely for the **full** connected finite-box first e-fold diagnostic; neither full nor subtracted trace in two small boxes certifies the independent physical ξ. P1/P0 still below .5 at both sizes, so half-width unresolved. No new data and first gate remains INCONCLUSIVE.
