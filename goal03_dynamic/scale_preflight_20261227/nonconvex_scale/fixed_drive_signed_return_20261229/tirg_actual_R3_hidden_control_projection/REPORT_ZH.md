# R3 hidden cubic control: exact polynomial projection order and actual stationarity requirement

Continuation of independently verified original R3 direct-source positive certificate and actual hidden third-chaos floor, no new physical data. The previous exact floor 0.003622957417347... in variance cannot be removed by projecting only onto visible power moments. Here build a specific reference-visible polynomial basis for a true actual stationarity control, and quantify exactly how much of the obstructing hidden Wick triple can be represented at increasing degrees. This is a comparator calculation, not a claim that the actual drift control is paid.

Frozen mass-free invariant angular f=Z Q^−3/2 w(ξ,η) from prior direct-source proof, q=∇f. Reference γ original R3 q_i=K_i+2.974 and independently verified actual density radius and powers. Hidden Wick triple force K3=q contracted with pure hidden third Hermite chaos; variance coefficients v_i from exact hidden charge enumeration. Reference visible complex powers S_i independent exponential λ_i, phases uniform; Z=Re(X_e X_b barX_c), ∥Z∥²=1/(2∏λ_i).

## 1. Exact radial Laguerre basis with physical triad charge
For multi-index n≥0 define
  φ_n=Z Π_i L_{n_i}^{(1)}(λ_i S_i),
where L_n^(1) generalized Laguerre (coefficient polynomial exactly generated). Because Z contains each visible amplitude once, γ weighted by Z² has independent gamma(shape2) powers after phase average. Thus φ_n orthogonal with
  ||φ_n||²=||Z||² Π_i(n_i+1).
It is an actual reference OU multivariate eigenfunction, each mode eigenvalue λ_i(1+2n_i). Proof individual Laplacian in two real quadratures and Hermite/Laguerre radial polynomial identity, or direct Gaussian orthogonality. Partial gradient functions ∇_i φ_n are orthogonal for different n; each has squared norm λ_i(1+2n_i)||φ_n||². Gaussian IBP yields
  〈∇_i f,∇_i φ_n〉=λ_i(1+2n_i)〈f,φ_n〉.
Thus projecting f into this scalar basis also projects the physical phase-one radial part of each q_i into its differentiated basis, with exact common coefficients. The chosen f can have additional phase harmonics; those remain in residual, not silently removed. Visible scalar degree 3+2|n|, derivative degree lower by one.

## 2. Exact hidden-cubic represented variance
Under independent reference hidden and visible variables, hidden third-chaos covariance diagonal in visible mode components by translation. Using v_i per real pair from prior exact script, represented K3 variance is
  Σ_{i,n} v_i λ_i(1+2n_i) |〈f,φ_n〉|²/||φ_n||².
The exact angular rational integral engine computes each overlap (reference phases and Dirichlet moments, positive binomial tails), independently replays original per-mode q norms and all hidden charge sums, no nominal truncation errors. Results in LAGUERRE_PROJECTION.json:
| Max scalar visible degree | Captured variance | Remaining isolated K3 variance |
|---:|---:|---:|
| 3 | .0009232349882 | .0026997224291 |
| 5 | .0015051458840 | .0021178115333 |
| 7 | .0018830543312 | .0017399030862 |
| 9 | .0021449802532 | .0014779771642 |
| 11 | .0023364505326 | .0012865068848 |

These are exact certified intervals in the script; rounded table is descriptive. The degree11 residual strictly lies (.00128,.00130). At fixed combined comparator mean magnitude ~.0175 and radius .425192, the isolated floor must below about .00169 even before all other chaoses. In this particular phase-one polynomial family, the degree≤7 scalar approximation still leaves too much isolated hidden cubic error if the remaining piece is only charged by the previous radius; degree9 crosses that nominal necessary threshold. This does NOT establish that degree9 suffices: actual mean changes, other hidden chaoses and drift correction still matter. No universal lower on arbitrary polynomial controls is claimed.

## 3. Actual stationarity control candidate and unpaid product
For projected vector q_i^(n), pair its visible polynomial derivative with each actual reference hidden Wick triple output, apply inverse of full reference OU. The eigenvalue is λ_hidden_sum + λ_visible_total − λ_i, all positive. This gives explicit finite polynomial U_control with Lγ U_control=−K3_projected, no near-origin singularity in that polynomial control. True original stationary law gives Eρ L U_control=0 (all polynomial moments). Replacing target K by K+L U_control exactly cancels represented hidden 3-chaos in reference expansion but leaves actual (L−Lγ) U_control product; unlike simply subtracting reference residual, this is an authorized exact control of same physical expectation. It can raise other chaos components. Companion full OU control has ||U||γ<.000781 and ||∇U||γ<.006536, but actual drift weighted-product variance is still unpaid; the present finite polynomial projection provides a tractable order choice for exact Gram/chaos control. Original actual p_B magnitude and critical dominance remain open. No experiment or gate change.
