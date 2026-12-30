# Actual static source-current cross: exact adapted filter identity and quantitative growth test
2026-12-30 original fixed-drive zero-field stationary M1. Complements 215b258 (actual current filtered-force equivalence). This pays the unknown instantaneous mixed term in the polynomial static-source ledger in terms of actual current power and a directly testable one-time variance. No new data.

## 1. General identity without a time-spectrum derivative
Write j=v_q for the actual stationary probability current in the zero-mode direction. E j=0. Define its adapted unit filter U_j(t)=∫_0^∞e^{-u}j(t−u)du, so dU_j=(j−U_j)dt, EU_j²=P(j). Let f be a smooth real observable of the full original state with f and L_gen f square integrable, and E||∇f||² finite. The original generator equation has df=L_gen f dt+dM_f. Since U_j is adapted and finite variation, the mixed quadratic variation is exactly zero. Stationarity and product rule give the exact identity
$$
 0=E[U_j L_{\rm gen}f+f(j-U_j)],\qquad
 \boxed{E[fj]=E[U_j(f-L_{\rm gen} f)].}
$$
This is not Itô isometry with a future kernel. A precise localization needs no high score moments: use bounded smooth θ_M(U_j) with |θ_M'|≤1, θ_M→identity in L² and θ_M'→1 pointwise. The product θ_M(U_j)f has integrable martingale because θ_M is bounded and E||∇f||² finite. Stationarity gives 0=E[θ_M(U_j)Lf+f θ_M'(U_j)(j−U_j)]. Let M→∞ by Cauchy–Schwarz and dominated convergence using f,Lf,j,U_j∈L². Thus
$$
 |E[fj]|\le\sqrt{P(j)\,\mathrm{Var}(f-L_{\rm gen} f)}.
$$
In contrast to a crude ||j||₂ bound, this pays precisely the original filtered current power. Centering is legal because EU_j=0.

## 2. Apply to the exact hidden polynomial observable
Take f=cA/2+c²C/6 and H_m+Lf=R+constant from 4db8978. Its gradient has exactly zero q component, hence by the actual symmetric Dirichlet form
$$
 C_H:=\mathrm{Cov}(q,H_m)=\mathrm{Cov}(q,R)+E[fj].
$$
Consequently with U_R=Var(E[R|q]) and T_f=Var(f−Lf),
$$
 \boxed{C_H\le\sqrt{S\,U_R}+\sqrt{P(j)T_f}.}
$$
R here is the exact reaction/projected residual, not a replacement dynamics. U_R is the actual conditional mean variance of that residual; its q-dependence must be retained.

For this specific f, T_f is uniformly O(1) on the original mass window used above. Indeed f is bounded in L² by the actual Q4 radial moments. The generator formula for LA, LC has bounded L² using the actual coarse path good event for Q, Z and ||Πψ³||₂ from round5/r4/conditional/CONDITIONAL_ZH.md §§3,7. The only degree-five reaction expression is a true pairing with P_Hψ³, bounded by ||P_Hη²||₂||Πψ³||₂. The gradient term R2 is bounded by Q and bandlimited L4 Bernstein; all lower moments, q factors and G are bounded on the same event. On arbitrary-polynomial rare complement one pays polynomial moments from finite band and radial moment ledger. No unjustified uniformly bounded spatial L6 norm. This shows only T_f=O(1), not T_f=O(1/V).

## 3. Quantitative consequence for the actual critical-growth decision
Use the source/current equivalence 1+χ≍1+V[C_H]_++VP(j), χ=VS, and the actual quadratic spectral equivalence in 215b258. The displayed inequality yields
$$
 \chi\le C\left(1+\sqrt{\chi VU_R}+\sqrt{VP(j)\,VT_f}+VP(j)\right).
$$
Absorbing the first square root by Young,
$$
 \boxed{\chi\le C'\left(1+VU_R+\sqrt{VP(j)\,VT_f}+VP(j)\right).}
$$
So three independently interpretable actual inputs suffice for uniform χ: VU_R, VT_f, VP(j) all bounded. If only VU_R and VP(j) are bounded but the inherited T_f=O(1) estimate is used, one still proves χ=O(√V). Thus this weaker pair cannot coexist with any proposed susceptibility growth strictly faster than √V. This is a conditional growth exclusion, not proof that the actual original M1 satisfies the two bounded inputs.

Under a candidate VS²→∞ and VP(j)=O(1), |E[fj]|/S≤C/(√V S)→0. This removes the instantaneous mixed static current term relative to S without an assumption about a sharp time-frequency projector or slow-band derivative of f. If χ grows more slowly, this limit is not established. The stronger T_f estimate or a direct signed mixed-current bound remains needed.

## 4. Auditable next inputs, not claims
The exact current-growth quadratic form in 215b258 pays VP(j). The residual conditional mean variance U_R and centered variance T_f are one-time actual quantities for the exact scalar polynomial expression; they distinguish a hidden feedback from current compensation. Use only actual previously authorized negative-mass receipts, or pursue analytical estimates; no passive or Gaussian substitution and no new physical acquisition. The finite-R constants do not transfer to the critical limit without those estimates. Gate D remains OPEN.
