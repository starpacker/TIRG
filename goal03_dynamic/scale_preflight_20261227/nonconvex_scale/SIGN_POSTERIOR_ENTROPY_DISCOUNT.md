# Sign-posterior entropy discount for same-initial modeled reverse

An exact alternative to global reverse-model drift fee, applicable to the original camera A sign lift whenever both true and modeled sign-specific camera distributions respect the known symmetry. This is a mathematical reduction, not a new physical KL bound. 

True sign component path laws P_σ and reference Q_σ start in the same density for each σ=±. Both use noise √2. Write true drift b_σ=b_e+σ b_o; modeled drift c_σ=c_e+σ c_o. Set δ_e=b_e−c_e, δ_o=b_o−c_o. Equal sign prior, marginal path law P=(P_++P_-)/2, Q likewise. Camera A cannot distinguish label by the exact sign+translation symmetry. With finite relative entropy/localization and same initial density, exact chain rule
    D(P||Q) = 1/4 E_P ∫[||δ_e||²+||δ_o||²+2d_t δ_e·δ_o]dt − E_P D_Ber(π_T||π_T^*),
where d=2π−1 and π,π* are true/reference posterior probabilities of sign along same path. Relative entropy of projected camera ≤ D(P||Q). Unlike directly replacing the model posterior by true posterior, this subtracts exactly the information about the model discrepancy that ends up only in hidden sign.

Let ℓ=logit π and ℓ*=logit π*. Girsanov sign log likelihoods satisfy dℓ=b_o·(dX−b_e dt), dℓ*=c_o·(dX−c_e dt). Initial log odds coincide. Under the true marginal own-filtration Brownian W, dX=(b_e+d b_o)dt+√2 dW. Thus
    Δℓ_T = √2∫ δ_o·dW + ∫[d δ_o·b_o−c_o·δ_e]dt.
If the model error is dominantly odd, first term captures much of joint error energy, while cross term is smaller at short time. No assumption that model posterior is actual posterior.

For A(x)=log(1+e^x), D_Ber=A(ℓ*)−A(ℓ)−A'(ℓ)(ℓ*−ℓ). Since A''=(1−tanh²(ℓ/2))/4, derivative of log A'' has absolute value ≤1:
    D_Ber ≥ (1−d²)e^{-|Δℓ|}(Δℓ)²/8.
Clipped version, for any ρ>0:
    D_Ber ≥ (1−d²)e^{-ρ} min(|Δℓ|,ρ)²/8.
This holds by monotonicity of divergence away from the true logit, so avoids assuming a global score L4 moment. In the unclipped small-error limit, martingale expectation E M²=2∫E||δ_o||² yields posterior discount near 1/4 of odd drift-error energy, apart from weighted sign posterior and finite-variation shifts. Need actual lower estimate of clipped quantity, not infer from average d² alone. Exact thermal sign overlap prior bounds d²≤.0651757 (mean, original 123-modes) do not control error correlation.

Independent Gaussian sign mixture quadrature with sign-component means ±a vs ±(a+.01) under variance1 verifies joint KL=mixture KL+posterior loss. For a=.05, joint5e−5, true mix3.0056e−7, hidden-sign loss4.96994e−5; explicit point bound gives mix≤1.80525e−6, clipped ρ=.05 gives≤3.73904e−6. For a=.10, true mix1.07810e−6, point bound≤2.50864e−6. Synthetic only.

## Actual scope and negative parity budget

Prior original formal residual rank energies R0 (Gaussian centered) sum4.77909e−6. Under centered sign inversion plus half translation, a translation-covariant vector field Wick term of degree n acquires sign parity (-1)^(n+1), because input/output momentum phases cancel. Thus raw polynomial residual sign-odd even-degree energy ≈2.281417e−6 vs sign-even odd-degree ≈2.497671e−6. It is NOT dominantly odd (and this is only Gaussian proxy, not actual s residual). Even a hypothetical perfect removal of raw odd residual would not by itself guarantee adequate actual fee. The full actual e score ball .00327755 remains current strict bound, model fee≥~.17 μnat compared to illustrative leading A ~.0167 μnat. No unjustified new sharper fee.

A static parity-weighted alternative uses true sign density pair p_s and reference q_s, m,m* mixtures, d,d* posteriors, u=log(m/m*), w=atanh d−atanh d*, A0=(d*−d)∇atanh d*. Component relative scores s_s=∇u+A0+(s−d)∇w. Exact conditional energy split
    E_{π}||s_s||² = ||v||²+(1−d²)||∇w||², v=∇u+A0.
For weak score identity E p_s[(s_s+F_s s_s−R_s)·∇f]=0, F_s skew sign-decomposed, test common f=u for both signs. Then
    ||∇u||_(2,m) ≤ ||R_e+d R_o||₂ + ||(I+F_e+dF_o)A0||₂ + ||(1−d²) F_o ∇w||₂.
This follows because skew contribution on ∇u itself vanishes; sign-odd leakage is weighted by posterior gradient and skew. It directly identifies needed static mixture score proof rather than paying all component error. Yet raw even residual sizable, model posterior mismatch and skew action require strict prices; no physical bound promoted. Combined with exact posterior discount may be useful if correct even score first and price weighted odd residual. Do not use toy as physical sign history.
