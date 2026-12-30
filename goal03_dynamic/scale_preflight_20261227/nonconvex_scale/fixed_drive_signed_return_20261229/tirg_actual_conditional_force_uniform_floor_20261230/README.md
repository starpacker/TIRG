# First gate: strict actual uniform critical-force floor, with no measured Lambda substituted
2026-12-30 15:19. Combines actual unconditional Lambda lower (d4b2971) with actual directional Fisher score projection and the actual conditional force inequality (5dd664e), not the nominal R4 Lambda. No new stochastic integrations. For any sufficiently-large original stationary M1 zero-field box:
```
Lambda² / K >= c(t),   K=I_q/V,
```
on mass window -t≤τ≤0. Therefore every conventional continuous critical candidate with actual marginal Fisher u=I_m/V→0 must satisfy liminf D_force≥c(t), where D_force=V E Var(b_q|q).

| original mass window | strict uniform lower on Λ²/K (rounded down) |
|---|---:|
| τ≥−.234 | .027769 |
| τ≥−.20 | .045457 |
| τ≥−.175 | .060740 |
| τ≥−.15625 | .074596 |
| τ≥−.30 | .001409 |

These are substantial explicit lower thresholds on the actual conditional force amplification that any regular critical family must supply. They are not a lower bound on the net restoring rate or an upper on D_force, nor an original M1 no-go.

## Proof
Let z=E∫ψ², Y=E∫(ψ²-z)². For the original q derivative, active gradient force has no q derivative. Consequently the actual Fisher bound is sharper when **the same actual Λ and Y are retained**:
```
K <= [Λ + sqrt(Λ²+Y/36)]/2.
```
Use 018c2e0 physical full-field actual sqrt(EQ)<9.230 for τ≥−.30, hence Λ≤9.230/6<1.55 for τ≤0. The direct unconditional λ lower at each mass window is d4b2971. For any λ interval [l,h] in that range, actual z=6(Λ−τ)∈[6l,6(h+t)]. The nonzero real Fourier score projection gives J≥j, g*≥b via signed.py exact geometric integration with Λ≤h. Also m²≤z−J. The actual radial equation from a27605f gives
```
(1-a²/8)Y <=18n+18t z−z²−(162−18am)g*.
```
Iterate lower J,g* seven times, using maximum of the concave radial polynomial in the feasible z interval and m≤sqrt(z_upper−j). All arithmetic is rational except outward rounded integer square roots; Y rounded upward to 1/8 before floor_pair. The actual g upper .526/.553 from 018c2e0 used only eventually in large R. On each nonempty interval, use the resulting true Y_upper and the elementary monotonicity of
```
2λ²/(λ+sqrt(λ²+Y/36))
```
(increasing λ>0, decreasing Y≥0). Thus the actual Λ²/K≥2l²/(l+sqrt(l²+Y_upper/36)); take minimum over all intervals of width .0025. Exact results are .027769706, .045457462, .060740170, .074596247, .001409787 respectively. Geometry and integer checks are from original signed.py; run python check.py. For critical with u→0, (Λ-u)^2≤D_force(K-u) from 5dd664e; uniform upper K and positive Λ lower justify the limit.

## Relevance to actual R4
Same-data held-out cubic predictor risks are .02793, .02353, .02045, .01831 at four R4 fine mass points (d4b2971). The newly derived **uniform large-R theoretical** force floor is near the deepest R4 numerical risk, then respectively ~1.9, 3.0, 4.1 times the subsequent R4 risk. This is a concrete target for an independently verified critical path or no-go. Do not compare these finite-burn empirical risks to an eventual bound as if they were certified cross-scale actual values. Need prove or independently verify uniform D_force upper and regular marginal u→0, or construct actual genuine critical family with independently diverging physical ξ. First gate remains OPEN.
