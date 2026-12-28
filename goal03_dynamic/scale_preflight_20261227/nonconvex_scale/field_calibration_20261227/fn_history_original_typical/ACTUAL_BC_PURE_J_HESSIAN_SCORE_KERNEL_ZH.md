# b,c 原帧距的 pure-J Hessian：实际相互作用可逆参考上的单个物理 static-score × current 有号核
2026-12-28。针对用户指定 fixed h=.004。上一轮 Gaussian compensation fixture 表明单个 SH/curl 静态消项不够。这里从真正 interacting physical generator 的独立参数响应出发，不把 Gaussian 替代实际固定点。无物理采样。以下 Hessian at J=λ=0 是数学物理响应；与原非零固定驱动的精确矩形积分连接，未声称由局部 Hessian 得到全部非微扰界。

## 1. Physical parameter chart and true flux derivatives
实际漂移 b_{λ,J}=−∇U+λVλ+JVJ，Vλ=∇∫φ|∇φ|²，VJ=2PφΔφ；允许独立物理 r,H 补偿曲线，固定 u,UV/readout。J=0 line gradient, detailed balance (finite R)。实际 stationary ρ, v=b−∇logρ, j=ρv, ∂_α stationary score s_α=∂_α logρ; physical drift derivative F_α, score equation from original actual proof. Let P_t=e^{tL}. f=S_b,g=S_c (随参数不重新定义; any constant center cancels arrow). For measured noisy powers product cross frames conditional unbiased as proven, same F_h.
 F_h=⟨f,(P_h−P_h†)g⟩_ρ =2∫₀ʰ ⟨P_{h−t} f, v·∇P_t g⟩_ρ dt.
No h expansion. Signed first-order flux current j_α/ρ=P_sol^ρ(F_α+s_α v) by actual ∇·j=0, since v_α=F_α−∇s_α. Exact mixed second-order flux:
 j_{αβ}/ρ=P_sol^ρ(F_{αβ}+s_α v_β+s_β v_α+(∂_β s_α+s_αs_β)v).
Each gradient source correction removed from flux by actual Hodge, not from semigroup derivative P′. At reversible line v=0, J direction has true v_J=F_J−∇s_J solenoidal and j_J/ρ=v_J; j_JJ/ρ=P_sol(F_JJ+2 s_J v_J). If compensation adds only mass/field gradient to F_JJ then first term is zero. No independent current² term in bare flux Hessian.

## 2. Explicit signed scalar kernel at actual reversible interacting reference
Fix λ=J=0, actual equilibrium μ ∝ e^−U (u>0, real finite-R); time semigroup P symmetric. Use actual static score s=s_J (after independent physical first-order compensation if present) and solenoidal response V=v_J. All terms mean zero as appropriate; smooth domain via actual finite-R response and polynomial moments. For brevity a=h−t, u_s notation below is time variable r' not physical quartic.

Differentiate F twice. Terms with v=0 drop, j_JJ term as above; pure V-only semigroup insertions cancel (L0±ε V∇ share μ, adjoints; A even powers invariant under field parity which changes V sign; even second Duhamel also selfadjoint by simplex reversal). Gradient part of physical first derivative is ∇s∇ because F_J=V+∇s.
 P'_t|grad =∫₀ᵗ P_{t−r}[(∇s)·∇]P_r dr.
Hence
 F_{JJ}(0,0)=4∫₀ʰ {⟨P_a f,P_sol(sV)·∇P_tg⟩
             +⟨(P'_a|grad)f,V·∇P_tg⟩
             +⟨P_a f,V·∇(P'_t|grad)g⟩}dt.
All terms can be integrated by parts to move ∇s off the unknown score. Define δ_μ W=−μ^-1∇·(μW), ℘=actual μ-solenoidal projection. Let
 K1=4∫₀ʰ V·℘[(P_a f)∇P_t g] dt,
 K2=4∫₀ʰ∫₀ᵃ δ_μ[(P_{a−r}(V·∇P_t g))∇P_r f] dr dt,
 K3=−4∫₀ʰ∫₀ᵗ δ_μ[(P_{t−r}(V·∇P_a f))∇P_r g] dr dt.
Then exact **F_{JJ}(0,0)=⟨s,K1+K2+K3⟩_μ**.
Derivation: orthogonal solenoidal projection selfadjoint moves P_sol in first; use reversible semigroup selfadjoint to move P_{a−r} in second; use div_μ V=0 and reversible semigroup for third; integrate ∇s against δ_μ. If divergence domain of weights is not yet verified, interpret as the signed Dirichlet weak pairing (same equality before integration by parts) and use legitimate cutoff. No full derivative expansion in time or arbitrary future degree10 moment required.

This is one concrete actual reachable static-score direction for the b,c power arrow, already integrated over original h and with pure-current² algebraic cancellation. A pure J physical source can still produce s_J (true static contamination). An ordinary static test χ=SH or uniform mean cannot certify ⟨s,K⟩ small: the kernel is a sum of propagated current/thermal terms, not a fixed SH. Fixed stationary Hodge gradient directions not automatically vanish once paired with genuine V. No evidence here that K belongs to a previously paid scalar mass/field span. A rigorous conditional bound on this single signed scalar at equilibrium would be meaningful, but would still have to transfer along fixed physical nonzero J.

## 3. Exact rectangle to fixed drive and necessary p_R matching
If independently physically calibrated r(λ,J),H(λ,J) preserve simultaneous sign parity (r even,H odd under field flip), powers even => F(λ,J)=F(−λ,−J), while F(λ,0)=0 (gradient line). At any finite physical endpoint:
 F(λ,J)=λJ ∫₀¹∫₀¹ F_{λJ}(sλ,tJ) dsdt
         +J²∫₀¹(1−t) F_{JJ}(0,tJ)dt.
This exact identity requires genuine parameter differentiability along chart; not weak-drive extrapolation. The second term is real competing static contamination × current / higher physical response, not simply bare v². To obtain ≤p_R J_R subpower normalize by actual power/detector covariance, identify λ chart with physical p only after independent eigenfield matching, and bound both normalized cooperations: mixed F_{λJ} subpower and pure-J signed average ≤(p_R/J_R)ξ^{o(1)}. If J decays slower than p, last condition requires a real extra small factor. A one-loop eigenvalue, static full-state score rank, or exact finite-R curvature cannot supply it by itself. Actual fixed-drive score/camera and relative propagator bounds remain. Gate D NOT PASS, zero new integrations.
