# Actual original b,c power: directional coexact Hodge cost and remaining physical current

Original H=0 R3 continuous stationary M1, r=u=1,g=.02, original 123-mode Fourier basis and actual camera b,c; h=.004 unchanged. No trajectories/physical acquisitions, no old large graph re-run. All actual density prices conditional on the recovered original mathematically certified density radius (not calibrated nonconvex snapshots).

## 1. Exact decomposition, signs and directional norm

Define row-output k, input a Fourier matrix action (real conjugate-symmetric Fourier isometry) `(H z)_k=Σ_a h(a,k)Y_{k−a} z_a`, where Y=X−.824δ0, h(a,k)=2g(K_a−K_k)/(q_a+q_k+q_{k−a}) if the remaining leg is retained. The real matrix H is antisymmetric: h(k,a)=−h(a,k), Y_{a−k}=conj Y_{k−a}. Original reference q=K+2.974. Recovered original hodge_force/check.py proves U=δ_γ H, where output `(δ_ρ H)_i=−ρ^-1∂_j(ρ H_{ij})`; hence exactly δ_ρH=U−H s with s=∇log(ρ/γ), v=δ_ρH+R, R=T+H s, T=v−U. Both δ_ρH and R are divergence-free in true ρ, distributionally. Signs: ∫ u δ_ρH·∇f=∫ ∂_j u H_ij ∂_i f=−∫∇u·H∇f. Therefore for the true energy Dirichlet dual norm, ||(δ_ρH)·∇f||_-1 ≤ ||H∇f||_ρ. No gap or Gaussian actual dynamics. For two powers f_i=S_i/P_i−1 (S_i=|X_i|², real pair convention), gradient Fourier input ±i is X_±i/P_i, all other zero. H∇f exactly quadratic: sum of ≤2 products for every output mode.

Split output into L={±b,±c} and complement Hh. For arbitrary u (not necessarily low), the coexact bilinear upper uses separate ||P_L H∇f||_2 ||P_L∇u||_2 and ||P_Hh H∇f||_2 ||P_Hh∇u||_2. In actual b,c observable pair initial/evolved exact semigroup contraction energy, for propagated u=P_t f_j a bound with fixed initial f_i gives ∫₀ʰ |<u,δ_ρH∇f_i>|dt ≤ ||H∇f_i||√(h Var(f_j)/2), no uniform gap. This is one-sided propagation only; general two-propagated current requires actual ||H∇P_s f_i|| L² time bound and cannot assume H bounded. No sign or pJ inference.

## 2. Actual finite R3 coexact price

Exact ordinary Wick sources |sum_{a=±i}h(a,k)Y_{k−a}X_a|² summed over output. Real Parseval sums over both ±k, no extra factor2. For k=0 contraction is included; if k−a=−a then Wick constant s_a; real field centered mean only zero mode. Norm calculation exact rational, cubic projection and old g4 bound reused, intersect σ=.4251917227372341 Gaussian centered density-ball bound, g4 residual ε=.345526233362120686, then divide by independently certified true P lower (old actual P interval). No uncertainty about coefficient h. Input code reuse imports algebra prefix only, not old full current-price script.

| true L² cost upper | b power | c power |
|---|---:|---:|
| low output (4 rows) | .028072438537 | .042167218677 |
| hidden output | .122667798109 | .109136611712 |
| all | .125592786045 | .116306726347 |

All decimal displays outward; exact squared numerator rational in HODGE_DIRECTION_PRICE.json, divided by P lower only after root outward. Full expressions 133/105 distinct Wick words; much smaller than old global Hodge graph.

These costs are genuinely actual rho, not merely gamma. Hidden dominates for this coexact representative, but no inference that its actual skew projection dominates nor that its contribution is of order pJ. Antisymmetry gives zero same-function form, and all diagonal equal-K H entries vanish exactly. In particular b,c within-slot self-terms vanish; cross between b and c can involve hidden sum/difference modes. No p source has entered this estimate.

## 3. True residual and observed projection

Remaining exact signed form <u,R·∇f>=−<f,R·∇u>, R=T+H s. For fixed f_i and H¹ test u, one possible actual R3 bound via true gap λ≥1 is ||R·∇f_i||_-1≤λ^-1/2 ||R·∇f_i||_2, centered by solenoidality. The T term needs weighted E[S_i|T_i|²], not paid by old T_i L². H s term is −s·H∇f_i; needs weighted conditional score in the explicit quadratic H∇f_i direction (or a direct signed dual bound). The previously paid δ_i^score bounds conditional low score variance unweighted only; it does not control hidden score nor products with unbounded S_i and H. Thus **no complete current upper** from these inputs.

For genuinely low tests u,f, high-output H entries disappear identically from the coexact form: ∫u δρH∇f=−E_ρL[∇u·barH_LL∇f], barH_LL=E[H_LL|L]. Equivalently E[(δρH)_L|L]=δρL barH_LL (weak distribution). High score term cancels high derivative under conditional integration rather than being a new fee. The actual marginal residual E[R_L|L]=E[v_L|L]−δρL barH_LL. This is exact conditional high-current cancellation, but E[R_L|L] is not controlled by old low unweighted Fisher: requires real conditional hidden mean in H_LL or true projected current, and relative H^-1 norm for power pair. Propagated u=P_t f_j is not actually L-measurable, so hidden output bound cannot be dropped at fixed .004.

## 4. Critical-family obstruction quantitatively

Formally same physical reference mass positive, general |h(a,k)|≤2|g_R| as rates q_a=K_a+m_R with m_R>0. Exact Cauchy on two input legs yields ||H∇f_i||²≤16 g_R² E[S_i Z_Y]/P_i² (sum over k, two translations, Z_Y=Σ|Y|²); no independence. With even additional favorable conditional moment E[S_i Z_Y]≲P_i R and physical g_R²~R^-1, coexact cost² is O(1/P_i), comparable to own power energy 2/P_i. It is not a positive RG suppression, still less a signed pJ upper. This clarifies that low-high Hodge row norm alone is insufficient even under mild moment bounds. Low-low coefficients individually O(g_R), but propagators leak into hidden legs. Need directional weighted active score compensation or signed parity transport, not another global Hodge norm. Gate D unchanged.

Reproduce `python fn_field_bc_hodge_cost/hodge_direction_price.py` from recovered original sources. No original physical source modified. Input lineage old exact source hashes recorded in fn_field_active_bc_calibration_price/ACTIVE_BC_SCORE_PRICE.json and SHA256 manifest here.
