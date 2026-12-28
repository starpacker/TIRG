# 原 R3 true field derivative at h=.004: two-pole signed ODE improves absolute price 142×

Original actual stationary continuous M1 H=0,r=u=1,g=.02,123 real Fourier coordinates, b,c centered power fixed baseline, h=.004 unchanged. No physical acquisition, integration, parameter change, confirmation or calibrated branch transfer. Uses original true density radius and previous exact two-pole proof. Conditional on same archived mathematical actual-density certificates. Still not signed small response or critical family proof.

## 1. True score moment bounds (not Gaussian field scores)

Let s_H=∂_H logρ at original H=0, mean zero. Existence/energy tangent follows previous actual finite-R analytic response and actual original uniformly contracting drift. Stationary score equation L†s_H=div_ρ e0 (derivative of stationary Fokker–Planck; δ=-div convention gives same energy). For n≥1, test with truncated odd power s_H^{2n−1}; stationary skew part vanishes under scalar test and boundary cutoff. Weighted Cauchy implies E[s^{2n−2}|∇s|²]≤E[s^{2n−2}]. Specifically use smooth Lipschitz monotone truncations whose derivative is (2n−1)min(|s|,M)^{2n−2}, apply finite energy and approximate via compact cutoff; then monotone convergence using already paid lower moment. Actual original Poincare gap≥1 yields E s²≤E|∇s|²≤1. Apply Poincare to truncated s^n, take limit, with E[s^n]²≤E s² E |s|^{2n−2}; obtain M_{2n}≤(n²+1)M_{2n−2}. Thus **M₂≤1,M₄≤5,M₆≤50,M₈≤850**. These bounds are actual score moments, not ordinary susceptibility or field calibration. No extrapolation to nonconvex scales.

## 2. Static slope derivative from exact fixed reference source, no stationary-control derivative leak

From `fn_field_bc_static_preflight/ACTUAL_BC_STATIC_SIGNED_SOURCE_PREFLIGHT_ZH.md`, true M_bc=μ Q_bc, where
 Q=2/(q_b+q_c)[q_b(S_b−1/q_b) Re(X̄_c D_c)−q_c(S_c−1/q_c) Re(X̄_b D_b)].
D=(L+q)X exact reference residual, q=K+2.974 fixed. Extra uniform H only affects zero drift and D_i for i=b,c unchanged explicitly. At any nearby H same true stationary product identity gives M(H)=μ_H Q with same polynomial. Cube average Q̄ under physical spatial cubic symmetry is also H-independent. No stationarity control is used; differentiating such a control would in general require its ∂H polynomial, so prior root optimized Q cannot silently be used. Therefore M_H=μ[s_H Q̄], absolute ≤||Q̄||₂,ρ via score L². Exact sparse Wick orbit contraction and actual comparison density L² transfer by Gaussian HC on rank groups gives ||Q̄||₂,ρ≤.009090409441. Q̄ Gaussian mean exactly zero; exact rank squares in FIELD_ODE_PRICE.json. This price is coarse, but valid.

## 3. Exact differentiable two-pole ODE, centered means preserved

Raw F(h)=μ[f_b P_h f_c−f_c P_h f_b], true stationary centered powers f_i=S_i−μS_i. α_i=2q_i fixed comparison constants. Previous exact ODE
 (∂t+α_b)(∂t+α_c)F(t)=S(t)=〈R_b^-,P_t R_c〉−〈R_c^-,P_t R_b〉,
 R=(L+α)f, R^-=(L†+α)f. F(0)=0,F′(0)=2M. Let R0=(2 Re X̄(D−2U)) centered, T=v−U; then R^-=R0−4(Re X̄T) centered. Actual L†=−b∇+2∇logρ∇+Δ. At H derivative,
 ∂_H R_i=−α_i ∂_H P_i (constant only), ∂_H R_i^-=2∇s_H·∇f_i−α_i∂_H P_i,
 since ∂0 f_i=0. Differentiate S: density score, changing reverse term and propagator insertion; all constant derivatives drop because paired with exactly centered opposite source (stationary P preserves mean). This does not assert separately centered residual pieces are uncentered. In S derivative T branch explicitly subtracts its actual mean. At fixed initial X, true contraction gives ||∂_H P_t R||_p≤t ||∇R||_p by synchronous field sensitivity from zero initial tangent, stationarity and Jensen. We use this on baseline source (its explicit constant derivative already removed).

For arm i→j, set x_p=||X_i||_p,t_i=||T_i||₂,r_{j,p}=||R_j||_p,r0_{i,p}=||R0_i||_p,G_{j,p}=||∇R_j||_p (centered). Absolute bound on the signed derivative E[s R_i^- P R_j]+ reverse derivative + prop:
 density ≤ min(r0_i4 r_j4, s4 r0_i2 r_j4, s4 r0_i4 r_j2)
       +4 t_i[min(s6 x6 r_j6,s8 x8 r_j4)+x2 r_j2],
 reverse score grad ≤2 sqrt(2) x4 r_j4,
 propagator ≤t[r0_i2 G_j2+4 t_i(x4 G_j4+x2 G_j2)].
 Extra x2 terms explicitly price centering of Re X̄ T_i: its mean ≤t_i x2, then Cauchy s2×R2 or derivative L2. No weighted T² needed. Score moment root powers s4≤5^1/4, s6≤50^1/6, s8≤850^1/8. Reverse score cost uses ||∇s||₂≤1 and ∥∇f_i∥=√2|X_i|. No actual Gaussian semigroup assumption.

Use old actual R2,R4,R02,T2,X4 bounds from BC_RECOVERED_TRANSPORT_FEE.json. Recompute only small polynomial R,R0 rank higher HC: actual Lp via density L2 ratio, factor (1+σ²)^(1/(2p)) times sqrt(Σ(2p−1)^d rank²), true constant shift γ mean−μ mean controlled σ sqrt(centered norm²). Gradient rank uses sum q along Wick word as previous. X6,X8 from ||ρ/γ−1||₂ radius and independent comparison shell average of S^n; actual symmetry and nonconjugate count n_b=6,n_c=12, exact variance [(2n)!−(n!)²]/shell_count. All exact arithmetic. Directional component values and source norms in output JSON.

Summing both arms gives **|∂_H S(t)|≤5.005802801919+1.711279518426 t**. Thus integrate ODE with fixed kernel K(t)=(e^(−α_b t)−e^(−α_c t))/(α_c−α_b)≥0, using previous directed rational K(h), H(h)=∫K upper. No Taylor of actual dynamic; derivative bound
 |∂_H F(h)|≤2K(h)|M_H|+H(h)(S0+h S1).

| contribution | actual upper |
|---|---:|
| static two-pole | .000055302203 |
| source density/reverse | .000033423260 |
| dynamic field insertion | .000000045705 |
| **total raw** | **.000088771166** |

Rounded component sum may differ by last decimal; exact Fraction total in FIELD_ODE_PRICE.json. Original direct tangent envelope .012607726746 improved ~142×. Raw response normalized by frozen true P_bP_c lower gives **.089186465451**. Even improved bound still far above microscopic signed arrow target (~1.84e-5 normalized resonance), cannot infer derivative sign or suppression relative Jp. Cubic generated slope via exact zero-mode Ward ≤2× raw bound at r=u=1; second response involves actual mass. No dynamic data at distinct H and no existing calibrated 512 tangent identifiable. At nonconvex critical scales gap1 and all source moments do not transfer. Keep result as rigorous finite-R price only; Gate D not passed.

Reproduction `python fn_field_bc_field_ode/field_ode_price.py`. Imports only old original exact arithmetic code prefix, no old graph computation or acquisition. Full dependency lineage same as earlier actual R3 field response and static Wick source. SHA manifest included.
