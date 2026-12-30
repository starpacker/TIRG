# First gate: exact single conditional-force threshold for actual restoring cancellation
2026-12-30 15:03 Shanghai. Directly targets actual full model; eliminates the need to individually estimate the three signed thermal/active/relative-score terms in a1b8050 for a sufficient no-go test. No extra physical acquisition. Use actual finite original invariant law rho, physical V=R³, b=b_q original drift, s=∂_q log rho, s_m=E[s|q], bbar=E[b|q]=s_m/V. Let
```
Lambda=τ+E(q²+A)/6 = -E ∂_q b,
u=V E bbar² = I_m/V,
D=V E Var(b|q),
K=I_q/V,
I_q=E s².
```
Stationary IBP gives E[b s]=−E∂_q b=Lambda. The true zero-mode marginal current vanishes; E[bbar s_m]=u. Therefore **exact actual conditional score pairing**
```
E[(b-bbar)(s-s_m)]=Lambda-u,
(Lambda-u)^2 <= D*(K-u).
```
No hidden Gibbs approximation, no reversibility, no approximation to the active relative score. In fact this is the sharp Cauchy condition for the one actual conditional force/score pair. K is bounded by actual controlled-path Fisher; the known deep window K<1.37 (018c2e0) applies eventually. For an ordinary continuous critical candidate with χ→∞ and uniformly bounded Fisher of (q-m)/√S, u=I_normalized/χ→0; equivalently u→0 is a direct actual condition to test if a true marginal average restoring rate vanishes. In this case it is **necessary** that D ≥ Lambda²/K in the limiting sense. Hence if liminf Lambda≥d>0, limsup D <d²/K_bound excludes this conventional critically broad marginal family. This is not an exclusion of arbitrary highly spiked mixtures or unverified non-regular critical candidates; no assumption of bounded normalized Fisher is silently made. The actual covariance stiffness ell−B0=1/χ differs from Lambda−1/χ for a non-Gaussian marginal; both definitions are kept distinct. At regular continuous S→0 with bounded standardized fourth, ell−Lambda→0.

## Exact finite-R score caps (not asymptotic replacement)
Use actual all-mode score bootstrap from 018c2e0 with exact Fourier sphere counts and lower sums (rational arithmetic). n=N/V, c=1/18−a²/16, true G≤(n+t²/(4c))/8. Iterate deterministic x≥√EQ caps using the actual discrete lower sum ∑κ²/[9κ²+x/6+fee]/V, fee=a²Gcap/27 plus t²/(4(9κ²+x/6)) only where 9κ²<t. Then c x_actual²−t x_actual−n+8G≤0. The corresponding true Z lower also sharpens B_q≤t²−t Z_lower/3+x²/36. Exact rational endpoint/square checks verify upper K: R4 t=.234,.20,.175,.15625 -> 1.225,1.148,1.093,1.053; R5 -> 1.233,1.156,1.101,1.061; R6 -> 1.245,1.169,1.114,1.074. These are actual mathematical finite-volume upper caps, not measured data.

## R4 same-data development test
The population D can be upper bounded by conditioning only on a finite q bin partition (law of total variance), while the corresponding binned u is a lower, not an upper. Use 8/16/32 empirical quantile bins as *posthoc finite-burn descriptive* estimates, not confidence or population upper certificates. Preserve all chain/split rows. The true physical target is one scalar D and marginal shape u, not multiple separate approximations.

| τ | nominal Lambda | strict finite R K cap | necessary D if u→0 (at nominal Lambda) | empirical 8-bin D | empirical 16-bin D |
|---|---:|---:|---:|---:|---:|
| −.234 | .36894 | 1.225 | .11112 | .04994 | .03599 |
| −.20 | .32298 | 1.148 | .09087 | .04300 | .03089 |
| −.175 | .29411 | 1.093 | .07914 | .03831 | .02721 |
| −.15625 | .27577 | 1.053 | .07222 | .03535 | .02489 |

All evaluated D-bin point estimates are far below the corresponding necessary conventional critical threshold (16-bin ratio .324–.345); the trend must change materially across scale for conventional criticality. Thermal conditional variance and signed gradient-thermal term estimated from these same bins are also archived without representing the residual as an exact score measurement. This connects directly to the 7.9–9.6% loop gain in 0e5c276.

**Still missing:** a true uniform upper on D over the original mass path and a true marginal critical-shape/physical ξ certificate. R4 numerical quantities are finite-burn point estimates. Do not report no-go or PASS from them. No new trajectory, confirmation or protocol change.
