# 实际 b,c 原帧距的独立 λ/J 物理响应：score-current 双线性核与无全场 gap 的传输费

原 M1 actual 3D finite Galerkin、h=.004、原 b,c power observation。Vλ=∇∫φ|∇φ|²（physical gradient），VJ=2PφΔφ（physical irreversible knob, not assumed static-solenoidal），允许独立物理 mass/field Schur compensation。零新增物理积分。与 root ACTUAL_BC_PURE_J_HESSIAN_SCORE_KERNEL_ZH.md exact kernel 独立交叉核对，以下新定价是 directional relative form/no-gap，以及非零驱动整条 chart 的严格充分接口；不把局部 Hessian 直接当作 fixed drive 结论。

## 1. Actual physical flux Hessian (all finite parameters)

True stationary ρ, v=b−∇logρ, flux j=ρv, physical parameter α drift derivative F_α and score s_α=∂α logρ. Define t_{αβ}=ρ^-1 ∂αβρ=∂β s_α+s_αs_β. Actual finite-R analytic response domain previously proved. Differentiate div j=0:
 W_α=(∂α j)/ρ = F_α+s_αv−∇s_α = P_sol^ρ(F_α+s_α v),
 W_{αβ}=(∂αβ j)/ρ
 =F_{αβ}+s_β F_α+s_α F_β+t_{αβ}v−∇t_{αβ}
 =P_sol^ρ(F_{αβ}+s_β F_α+s_α F_β+t_{αβ}v).
Equivalent to root formula with s_β v_α+s_α v_β, since difference ∇(s_αs_β) is killed by projection. No hidden density ratio to Gaussian. v,W_α,W_αβ all ρ-solenoidal at each baseline. F_{αβ} may include physically compensated mass/field derivative. These are exact physical parameter directions, not readout-fitted p.

For fixed (uncentered or baseline-centered) powers f=S_b,g=S_c,
 F_h=〈f,(P_h−P_h†)g〉_ρ=2∫₀ʰ〈P_{h−t}f,v·∇P_tg〉_ρdt.
This is exact finite-time orientation arrow, detector independent cross-frame power product preserves it. Direction derivatives use actual P_t, no time Taylor.

At gradient chart line J=0, v=0, true reversible interacting μ and selfadjoint P. Vλ gradient, compensated Fλ gradient, sλ=Uλ−E Uλ (including gradient physical adjustments). Let V=v_J=F_J−∇s_J true μ-solenoidal first physical current response. If F_{λJ},F_{JJ} are gradient compensation only, projection kills them. Then
 W_{λJ}=P_sol^μ(sλ V), W_{JJ}=2 P_sol^μ(s_J V).
In physical semigroup first derivative F_J∇=(V+∇s_J)∇, the pure V-V term in second orientation derivative cancels exactly because V∇ is skew and second simplex Duhamel insertion selfadjoint by reversal of integration order; equivalently pure solenoidal opposite sign pair with μ fixed gives same even powers. No independent bare current² term at this reversible-line Hessian. The true pure-J contribution is static score contamination × actual current, not necessarily independent thermal p.

## 2. One exact interacting finite-lag kernel (cross-check convention)

Define D_s(t)=∫₀ᵗ P_{t−u}[(∇s)·∇]P_u du and
 B_h(s,V)=2∫₀ʰ [〈P_l f,P_sol(sV)·∇P_tg〉+〈D_s(l)f,V·∇P_tg〉+〈P_l f,V·∇D_s(t)g〉]dt, l=h−t.
Exact at reversible line:
 **F_{λJ}=B_h(sλ,V), F_{JJ}=2 B_h(s_J,V).**
Thus SH cancellation in a compensated source does not set this actual full-lag kernel overlap zero. Source matrix from actual B differential rank proves s_J static contamination cannot globally be removed by λ/r/H; it doesn't prove the specific b,c overlap nonzero.

Use δ^-_μ W=−μ^-1 div(μW), so 〈∇s,W〉=〈s,δ^-_μ W〉. Then B_h(s,V)=2〈s,O_{h,V}〉 in true μ, where
 O=∫₀ʰ V·P_sol[(P_l f)∇P_tg]dt
   +∫₀ʰ∫₀ˡ δ^-_μ[(P_{l−u}(V·∇P_tg))∇P_u f]du dt
   −∫₀ʰ∫₀ᵗ δ^-_μ[(P_{t−u}(V·∇P_lf))∇P_u g]du dt.
K=root 4 O, hence FJJ=4〈s_J,O〉: root signs and factors agree. The prior message with opposite sign used δ=+div_μ. All weights may be interpreted in weak Dirichlet pairing and cutoff until full divergence domain verified; no pointwise unsupported differentiations. At λ=J=0, f,g inversion-even, V even vector, O odd scalar. This is **specific physically reachable static-score kernel**. It combines current insertion with gradient-response propagation and Hodge correction, not just equal-time triangle SH. With actual passive score s_F=A^-1 δ^-F,
 〈s_F,O〉=〈F,∇A^-1 O〉
when O is centered finite-energy source, else use original weak pairing. Thus a precise independent physical observable to price is the compensated-F_J response against A^-1 O. No A/B information ratio used to define thermal p.

## 3. Genuine finite-h relative energy sufficient condition, no global gap

Let E(u)=E_μ||∇u||², f,g centered at baseline; projecting constants is legitimate since probability arrow invariant under constants and V∇, P_sol(sV)∇ divergence-free. Suppose exactly on the needed true reachable pairs:
 |〈u,V·∇w〉|≤j sqrt(E(u)E(w)),
 |〈u,(∇s)·∇w〉|≤p sqrt(E(u)E(w)),
 |〈u,P_sol(sV)·∇w〉|≤k sqrt(E(u)E(w)).
These are physical *directional relative form* fees (second form not skew). They may only need hold on the finite semigroup/forced-function pairs in B; no full-field gap or global L∞ drift assumed. Constants j,p,k are placeholders for actual bounds, not independent Wilson values by definition.

True selfadjoint passive energy identity ∫₀ʰ E(P_t f)dt≤||f||²/2. Define P0 center projection, u_s(t)=P0 D_s(t)f. Then ∂u_s=L u_s+P0[(∇s)·∇]P_t f, u_s(0)=0. Actual forced energy:
 ½ d||u_s||²/dt + E(u_s)≤p sqrt(E(u_s) E(P_t f))
 ≤½ E(u_s)+½ p² E(P_t f).
Hence ∫₀ʰ E(P0 D_s(t)f)dt≤p²||f||²/2 and similarly g. Constant D_s output vanishes in B terms by solenoidal current on either side. Cauchy in time for each term:
 first integral ≤k||f||||g||/2,
 each derivative integral ≤jp||f||||g||/2.
Thus exact sufficient bound
 **|B_h(s,V)|≤(k+2pj)||f||||g||.**
This applies at original h=.004 without exp(|r|h), even for true nonconvex passive finite R. No gap or high derivatives of explicit power polynomials. For compensated s_J use same formula to price pure J contamination; for sλ mixed thermal direction. If v=δ^-_μ B with actual antisymmetric two-form B (normalization consistent), T_v pairing is a contraction of ∇u,∇w with B, so projected antisymmetric form norm is a concrete way to pay j. Likewise sV's projected flux must be separately controlled, and gradient multiplication p requires actual score energy/coupling. Current results don't give all three uniform on this propagated subspace; no assertion these are small.

## 4. A genuine high-shell operator payment, and exact limitation

At actual reversible μ, split Fourier modes H fixed fractional shell (|q|≥ηR), L rest includes b,c. Given low field, actual quartic conditional Gibbs has Hessian_H≥η_H I, η_H=9η²R²+r>cR² in established physical parameter envelope when η chosen accordingly. Conditional BL/Poincaré valid for true passive even when global r<0. Let Π_L=E_μ[·|X_L], Q_H=1−Π_L. Then
 ||Q_H u||²≤η_H^-1 E||∇_H u||²≤η_H^-1 E(u).
Consequently actual conditional-center high source satisfies
 **||Q_H O||_{H^-1(μ)}≤η_H^-1/2 ||Q_H O||₂**,
 since pairing with any test sees Q_H test and high derivative of that test. Similarly
 **∫₀ʰ||Q_H P_t f||²dt≤||f||²/(2η_H)**.
These are actual decaying R^-1 / R^-2 high conditional inverse/time coefficients, no Gaussian or full gap. In physical source pricing, |〈s_F,Q_H O〉|≤||F||₂ η_H^-1/2 ||Q_H O||₂ via passive score equation. This separates genuinely high hidden contribution from unproved **low conditional O projection Π_L O**, whose overlap with s_J is not necessarily small. B static differential rank shows actual J contamination not dismissible as invisible purely high field. Also source norm ||F||_2 and O magnitudes may grow; coefficient alone doesn't prove normalized pJ. This conditional gap is NOT transferred to actual nonzero active ρ.

## 5. Exact finite-drive chart and general actual relative form Hessian

If physically calibrated λ,J chart obeys gradient J=0 line and simultaneous (λ,J) sign parity (r even, H odd under field reversal), F(λ,0)=0, F(λ,J)=F(−λ,−J). For true parameter differentiability along chart:
 F(λ,J)=λJ∫₀¹∫₀¹ F_{λJ}(sλ,tJ)dsdt+J²∫₀¹(1−t)F_{JJ}(0,tJ)dt.
Independent actual p_R,J_R matching to physical source chart still must be proven. Local reversible Hessians need the above full line transport at actual nonzero tJ; no truncated weak-drive conclusion.

There is an honest (conservative) full-drive relative form price avoiding global gap. At each true baseline actual generator L with stationary ρ, define a_i,a_ij as relative form upper constants of F_i·∇,F_ij·∇ on centered reachable pairs, and j0,j_i,j_ij of solenoidal T_v,T_{W_i},T_{W_ij}. Let U_i(t)=P0 ∂_i P_t f and U_ij=P0 ∂_ij P_t f. Constant input killed by any drift derivative. Real actual contraction with skew cancels in energy:
 ∫E(U_i)≤a_i²||f||²/2;
 ∫E(U_ij)≤(a_ij+2a_i a_j)²||f||²/2.
The latter by forced equation with P0(F_ij∇P f+F_i∇ U_j+F_j∇ U_i), triangle in time L² and same energy proof. Differentiating exact forward flux integral twice yields nine terms, including two U_ij, two U_i/U_j cross, four flux first-derivative/source first-derivative, and one W_ij. Taking relative bounds and time Cauchy gives
 **|F_ij|≤[ j0(2a_ij+6a_i a_j)+2(a_i j_j+a_j j_i)+j_ij ]||f||||g||.**
All metrics at actual baseline ρ and actual time interval h; detector normalization separate. This sufficient upper can lose signed pure-current cancellations at nonzero drive (at reversible line exact B is sharper), so failure doesn't prove contamination dominance. To make critical statement must pay independent physical normalization of these effective directional form/Hessian terms *along actual compensation line*, or more sharply sign their sum. No automatic uniform sector estimate from static calibration, actual finite-R score rank, previous R3 tiny source graph, or one-loop exponents.

Conclusion: exact interacting static-score/current kernel and no-gap energy comparison isolate physically specific necessary low/ high projected overlap. Actual high conditional passive block has uniform inverse suppression, but independent low static score contamination and actual nonzero-J propagated form remain unpaid. No added trajectories, no fixed-drive Gate D PASS.
