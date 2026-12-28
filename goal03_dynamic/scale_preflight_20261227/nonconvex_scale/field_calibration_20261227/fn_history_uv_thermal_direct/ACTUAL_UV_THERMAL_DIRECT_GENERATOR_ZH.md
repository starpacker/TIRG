# 真实高壳热算符的直接生成元、严格正平均噪声增量与低模条件流

2026-12-28；同一实际 3D interacting Galerkin，固定物理驱动与原 detector。仅数学，零新增物理轨迹。补充 ACTUAL_UV_THERMAL_CORRECTOR_MATCH_ZH.md；不将 Gaussian OU 参考替代 actual steady。

## 1. 无参考生成元的精确热算符等式

固定非零 low k，H={p∈W_R: |p|≥ηR}, 0<η<1。I={p∈H: k−p∈H}，ordered，换 p↔k−p 对称。Y=P_H φ。定义
 E_k = (Y²)_k/2 = ½ Σ_(p∈I) X_p X_(k−p),
 T_k = (Y P_H φ³)_k,
 U_k = (Y P_H |∇φ|²)_k.
K_p=9|p|²。实际 b_p=−(K_p+r)X_p−u(φ³)_p/6+g(|∇φ|²)_p (高 p≠0)，H external field only zero mode。Real Fourier orthonormal complex extension Γ(X_p,X_q)=∇X_p·∇X_q=δ_(p,−q). Therefore Δ_state E_k=Σ_I δ_(p,−(k−p))=0 for k≠0. Product rule and p↔q symmetry yield exact
 L E_k = −½ Σ_I(K_p+K_(k−p))X_pX_(k−p)−2r E_k−(u/6)T_k+g U_k.
Actual HH contribution β_HH,k = g Σ_I (−9 p·(k−p)) X_pX_(k−p), using −9p·q=(K_p+K_q−K_k)/2. Thus
 **β_HH,k=−g[L E_k+(2r+K_k)E_k+(u/6)T_k−g U_k].**
No OU mass, no replacement of projectors. k=0 requires exact trace compensation not used here.

Define corrected mathematical coordinate Z_k=X_k+g E_k; actual physical readout still X_k. Let C_k=(φ³)_k and β_rest=β_k−β_HH,k. Then
 **L Z_k=−(K_k+r)Z_k−(u/6)(C_k+gT_k)−g r E_k+g²U_k+β_rest,k.**
This explicitly exposes thermal/mass term and local quartic/active feedback. In particular g r E cannot silently be dropped, r may contain large compensating physical mass. The high projection inside T,U retained exactly. Under original field flip×πx translation, E_k has opposite parity to X_k for any fixed k because it contains two fields at total k. Therefore independently defined hidden energy-like operator enters actual visible coordinate mathematically, not a proof of nonredundant camera mixing or RG p.

## 2. Actual stationary lower as well as upper for added quadratic variation

Γ(X_k,bar X_k)=1. E depends only high modes, Γ(X_k,E_k)=Γ(X_k,bar E_k)=0 pointwise once |k|<ηR. exact
 Γ(E_k,bar E_k)=Σ_(p∈I)|X_(k−p)|²=:Z_I;
 Γ(Z_k,bar Z_k)=1+g² Z_I.
Martingale quadratic covariation density =2Γ for actual √2 noise.

Use prior actual theorem tirg_static_drift_draft/nonconvex_scale/field_calibration_20261227/ACTUAL_REFERENCE_CURRENT_ROW_LOWER_ZH.md, §1–2, **same actual family** g²=3/(2500R), stationary EZ≤16R, |r|/R²≤.17, |H|/R^(5/2)≤.15, previous actual physical moment bounds. It establishes E||b||²≤223.352 R⁵ via true stationary Fisher identity, not Gaussian comparator. For any symmetric Fourier shell J, N_J real dimensions,
 N_J=−Re E Σ_(q∈J) bar X_q b_q,
 E Z_J≥N_J²/(E||b||²).
Choose a=η+(1−η)/3, b=η+2(1−η)/3, J={aR≤|q|≤bR}. If |k|/R≤(1−η)/3, then q∈J ⇒ ηR≤|k−q|≤R, J⊂I (also J=−J). N_J/R³→(4π/3)(b³−a³)>0; for sufficiently large R N_J≥(2π/3)(b³−a³)R³. Accordingly c_η R≤E Z_I≤16R,
 c_η=[(2π/3)(b³−a³)]²/223.352>0.
Thus actual stationary **mean** added complex bracket positive uniformly:
 2g² E Z_I∈[6 c_η/2500,96/2500]=[positive,0.0384].
This lower uses exact actual shell theorem, conditional only on same published physical parameter envelope/asymptotic family; no statement for arbitrary unconstrained parameter scales. It is for transformed mathematical observable Z, not extra detector noise on X. No bracket concentration, no Brownian limit, no assertion time symmetric.

Also real part of true stationary energy identity on E_k:
 Re E[bar E_k (−L E_k)]=E Γ(E_k,bar E_k)=E Z_I∼R.
Consequently exact signed dissipative pairing
 Re E[bar E_k β_HH,k]/g =
 E Z_I − (2r+K_k)E|E_k|² −(u/6)Re E[bar E_k T_k]+g Re E[bar E_k U_k].
Genuine stationary thermal energy fee; feedback terms may cancel, no positive β-HH covariance inferred. For corrected Z:
 −Re E[bar Z_k L Z_k]=1+g²E Z_I,
 so transformed actual drift must pay corresponding O(1) extra noise. Not dynamical relaxation-scale identification.

## 3. Mixed low spin/thermal derivative is pure actual antisymmetric current

Actual steady ρ, v=b−∇logρ, true symmetric A_ρ=−ρ^-1 div(ρ∇), L=−A_ρ+v·∇, weighted divergence 0. As Γ(bar X_k,E_k)=0 exactly,
 E[bar X_k L E_k]=−E[E_k L bar X_k]
                 =E[bar X_k v·∇E_k]=−E[E_k v·∇bar X_k].
First equality stationary product rule, last true antisymmetric IBP. No passive contribution in this mixed derivative. Define H^-1(ρ) norm against Dirichlet sqrt(E|∇ψ|²) with mean zero (nonzero charge imposes center). Then actual scaled term
 |g E[bar X_k L E_k]|≤ |g|√(E Z_I) ||v·∇bar X_k||_{H^-1(ρ)}
 ≤ sqrt(48/2500) ||v·∇bar X_k||_{H^-1(ρ)}.
True row H^-1 uniform bound not established: prior source provides explicit **reference** coexact row norm, not full actual v. Finite-R positivity/regularity do not justify uniform actual inverse bound. This is a structural fee conditional on a distinct unresolved actual row. Transformed mixed current not automatically reversible thermal counterterm.

For every smooth low-only F (including fixed camera variables), Γ(F,E_k)=0, so
 E[F L E_k]=−E[E_k v_L·∇_L F].
With marginal ρ_L, distributionally
 **E[L E_k|X_L=x]=ρ_L(x)^−1 div_x(ρ_L(x) E[E_k v_L|X_L=x]).**
Thus actual projected HH drift splits into
 E[β_HH,k|X_L]
 =−g{ρ_L^-1 div_L(ρ_L E[E_k v_L|X_L])+
      E[(2r+K_k)E_k+(u/6)T_k−gU_k|X_L]}.
Concrete actual conditional thermal/current coupling, potentially relevant to marginal λ slope theorem. No projection closure assumption: conditional high-mode current covariance and signed mass/quartic response remain. Divergence term can be priced H^-1(ρ_L) by |g| ||E[E_k v_L|X_L]||₂ if finite, not paid uniformly by known total moments.

## 4. Exact parity pairing with joint stationary ± drives

Use true ρ_s,d, σ label, Lσ=L0+σ B, B=b1∇ includes fixed g. β_HH is +drive coefficient, E is same high heat operator independent of σ. For k≠0, high external H no role,
 σ β_HH=−Lσ(σ g E)−σg[(2r+K_k)E+(u/6)T]+g²U.
For any low-only F, stationary joint Leibniz eliminates crossed Dirichlet:
 <F,d β_HH>ρs =
 g<d E,L0 F>ρs+g<E,B F>ρs
 −g<dF,(2r+K_k)E+(u/6)T>ρs+g²<F,U>ρs.
Because B E=g U, the apparent d-independent terms combine g<B(EF)>ρs. True odd stationary equation L0* d+B*1=0 in ρ_s gives
 g<B(EF)>ρs=−g<d,L0(EF)>ρs.
Both terms jointly carry true parity d in signed pairing, not independent bare J² arrow. Since Γ(E,F)=0, L0(EF)=E L0F+F L0E: direct cancellation recovers original conditional HH identity, no extra smallness. This shows why treating UV self-feedback independently from thermal matching can create spurious competing scaling. Does not prove overlap scale of d, actual projected conditional law, or ξ exponent. All signs complex bilinear; use conjugate F as appropriate in real pair.

Existing moment/Dirichlet control pays mean bracket and pure-anti mixed identity but not nonlinear feedback or actual time spectrum. Further require actual current inverse projection, thermal/energy operator matching and true bracket concentration; neither Gaussian Wick anchor nor raw coordinate change replace this. Gate D NOT PASS. No new physical runs.
