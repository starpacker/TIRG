# R4: independent physical clock, whole-chain held-out force residual, robustness audit
2026-12-30 15:12. Same already authorized R4 archive; no new integration, direction test or acceptance criterion. Inspired by independent score-moment audit. Core result: the finite R4 has positive nominal restoring and ordinary finite physical relaxation, but no cross-scale or population error certification.

For any fixed q-only predictor p, exactly in a true invariant law:
```
D_force=V E Var(b_q|q) <= V E[(b_q-p(q))²]
V E[(b_q-p(q))²] = V E[b_q²]+V E[p(q)²]+2 E[p'(q)] .
```
The exact centered affine coefficient is −1/χ, yielding D_force≤V E b²−1/χ. Empirical plug-ins can be negative because stationarity is not attained exactly by finite data; never report negative as variance. All predicted residual risks are evaluated directly and nonnegatively on each held-out *whole chain*, coefficients from the other 3 chains. Degrees 1 and 3 both preserved; no choosing a degree for acceptance. Record moment-form discrepancy separately; single-chain discrepancies are large, roughly −.13 to +.17, so risk estimates are descriptive rather than strict CIs. Masses and coarse/fine share noise; only chain seeds are independent.

| τ | pooled held-out linear D | ratio to nominal critical floor | pooled cubic D | ratio | q e-fold (s=R²t_eng) | first shell e-fold s |
|---|---:|---:|---:|---:|---:|---:|
| −.234 | .04755 | .428 | .02793 | .251 | 2.784 | 1.344 |
| −.20 | .04355 | .479 | .02353 | .259 | 3.216 | 1.344 |
| −.175 | .04007 | .506 | .02045 | .258 | 3.648 | 1.344 |
| −.15625 | .03711 | .514 | .01831 | .254 | 4.032 | 1.344 |

Fine rows. All four held-out cubic-chain risks are below their respective pooled nominal thresholds, but do not certify a population upper. Affine pooled moment plug-ins .04947,.04398,.03996,.03678 agree direction; individual chain plug-ins at deepest point include negative and above-threshold values, exposing finite-window estimation error. Existing direct feedback ledger: across 32 chain/mass/step estimates (not 32 independent samples), loop gain .0698–.1025, net restoration .2356–.3538; across 16 pooled half splits, loop gain .0621–.1112, net .2331–.3346. The 16-bin D/thresh across whole chains .3024–.3572. All are finite sample descriptive.

Physical clock estimated from q and original first Fourier shell connected autocovariances (fixed lags and fixed integration cutoffs). q e-fold/χ ranges .901–.984, consistent with ordinary relaxation at this size. Integrated pooled q ACF to fixed s=8 is 2.77,3.10,3.32,3.46; first shell 1.24–1.36. Individual q e-fold estimates vary substantially (1.63–9.50), no independent dynamic exponent. Nominal spatial ξ/L remains .214–.246, independent of ACF but not of finite cutoff artifact. Gate D still OPEN, actual first gate not passed.
