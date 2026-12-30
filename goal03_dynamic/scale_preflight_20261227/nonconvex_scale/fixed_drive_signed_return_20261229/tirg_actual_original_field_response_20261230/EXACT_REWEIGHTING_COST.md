# Original finite-step field response: exact reweighting cost and linear-response range
2026-12-30. Based solely on stored original R4/R5 coarse transition-score analysis e747a26, no new propagation and no calibrated branch run. This explains why an apparently cheap reweighting shortcut cannot replace actual independent field calibration, if the user later chooses that branch.

For an externally prescribed uniform physical drift change h over n original coarse transitions, the exact conditional likelihood ratio with the *same initial state* is
```
L_h = exp(h S_n - h² J_n/2),
S_n = Σ_j B (q_{j+1}-q_j-B b_j)/v,
J_n = n B²/v .
```
B and v are the actual deterministic split coefficient and q noise variance already recovered from original protocol. Under the original field, the reconstructed innovations are independent standard-normal innovations in the full step kernel conditional on past; S_n is Gaussian N(0,J_n). Thus exactly E L_h=1, E L_h²=exp(h²J_n). The ideal population importance-weight effective fraction is exp(-h²J_n), before any dependence, finite burn or initial stationarity mismatch. This is a variance diagnostic, not a theorem forbidding all variance-reduction schemes.

At |h|=.13, the approximate physical counterfield magnitude suggested by earlier independent static preflight (not itself a certified critical h), the matched mass endpoints give essentially identical costs:
| R | physical s horizon | h²J_n | ideal effective fraction |
|---|---:|---:|---:|
| 4 | 8.016 | 4.335 | 1.31e−2 |
| 4 | 15.984 | 8.644 | 1.76e−4 |
| 5 | 8.016 | 8.467 | 2.10e−4 |
| 5 | 15.984 | 16.883 | 4.65e−8 |

Thus even at R5 and only s≈16, virtually none of the available effective reweighted sample survives. The original zero-field archives cannot safely be promoted to finite counterfield equilibrium evidence. Actual infinitesimal response remains extractable, as done in e747a26.

Moreover the exact L² linear-response remainder obeys
```
E[(L_h-1-h S_n)²] = exp(h²J_n)-1-h²J_n.
```
For any square-integrable endpoint observable f, centering f and applying Cauchy,
```
|E_h f-E_0 f-h E_0[(f-E_0 f) S_n]|
<= sd_0(f) sqrt(exp(h²J_n)-1-h²J_n).
```
This quantifies why extrapolating the observed infinitesimal q response of order 3–4 to finite h≈−.13 is uncontrolled. All numerical costs computed from the original saved split coefficients, no fitting and no new trajectory. The values for h=.01,.025,.13 and both fixed horizons are in JSON. The real criticality and conditional feedback on the original h=0 physical path remain INCONCLUSIVE. This note does not authorize or execute any field adjustment.
