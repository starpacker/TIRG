# 真 actual parity mixture：reversible 插入 D_t 的无梯度、无谱隙 reached 有号 kernel

原实际 stationary parity mixture μ=ρ_s，L=L_s reversible generator in engineering coords (diffusion D, set D=1 in X), P_t=e^{tL}. d=(ρ+−ρ−)/(ρ++ρ−) bounded |d|≤1. 上一次 one-frame λθ 的 exact actual 混合公式包含 D_t=∫₀ᵗ P_{t-s} (D∇d·∇) P_s ds，其中直接估计全局 ∇d 或 high gap 昂贵。下面提供一个**dimension/time-uniform bounded density-insertion theorem**，将它变为对 d 本身的 reached kernel signed pairing，无 ∇d 或 Ld norm，且不需要 low/full gap。适用于原 h=.004 数学生成元，非更改真实驱动。

## 1. exact split integration by parts

任意 f,g∈L²(μ)（先 smooth cutoff/domain），令 F_s=P_{t-s} f, G_s=P_s g，B_t(f,g)=〈f,D_t g〉。
由 diffusion product rule [L,M_d]=M_{Ld}+2D∇d·∇，D_t=½(P_t M_d−M_d P_t)−½∫ P_{t-s}M_{Ld}P_s。自伴 L 形式把 Ld 移到实际 products F_s G_s，不收费 ‖Ld‖。又
 ∂_s (F_s G_s)=−(L F_s)G_s+F_s L G_s.
在 s∈[0,t/2] 用 L(FG)=2(LF)G+∂(FG)+2D∇F·∇G；后半用 L(FG)=2F LG−∂(FG)+2D∇F·∇G。积分导数得到端点，结合原 commutator endpoints，严格
 **B_t(f,g)=E_μ[d K_t(f,g)],**
 K_t=(P_t f)g−(P_{t/2} f)(P_{t/2}g)
       −∫₀^{t/2} (L P_{t-s}f)(P_sg) ds
       −∫_{t/2}^{t} (P_{t-s}f)(L P_s g) ds
       −D∫₀ᵗ ∇P_{t-s}f·∇P_sg ds.
每个 L 只出现在时间至少 t/2 的安全 arm；保持正确有号积分。E K_t=0 (constant d leaves D_t zero), parity of K from f,g. 对 f,g∈L²，L_s spectral calculus & stationary energy estimates 以下确保 kernel L¹, 可从 core by density extend exact bounded bilinear map. 原形式积分若 ∇d U not initially paid，右侧给其 validated finite L² weak extension；finite R true polynomial tails/domain 已知对实际 smooth detector f, g 合法。

## 2. 真统一 L² operator bound

对 t>0, ||L P_s||₂→₂≤1/(e s); P contraction. ‖boundary K‖₁≤2||f||||g||. 两 safe-arm integrals each ≤(log2)/e ||f||||g||. Gradient cross energy:
 D∫₀ᵗ E|∇F·∇G|≤[D∫||∇F||²]^{1/2}[D∫||∇G||²]^{1/2}≤½ ||f||||g||.
因此
 **||K_t(f,g)||₁≤(5/2+2log2/e)||f||||g||<3.011 ||f||||g||**
及 **||D_t||₂→₂≤3.011 ||d||∞**, all t>0,dims, no spectral gap and no logscore derivative. On reversible density tilt at λ away from0 same bound with d/(1+λd) bounded by 1/(1−|λ|); does not automatically integrate the endpoint λ→1. Fixed t, actual conditional probability normalization still applies; no population density parameter changed in proofs.

This eliminates potential huge engineering high Fisher/derivative factors of D_t. For original A/B even f,g, P_t preserves parity, K parity matches product, so if both even B_t=0 exactly; λθ pairs D_t f (odd) with Va acting on even = odd, so nonzero allowed. 
## 3. Actual coupling to directional coarse-graining (remaining physical debt)

For arbitrary actual P_L=conditional low projector, exact B_t=E[P_L d·P_L K_t]+E[Q_L d·Q_L K_t]. Low source could be controlled on truly reached kernels using actual physical p or independent standardized sign response; high residual requires actual Q_L K_t prices. The uniform estimate only controls K L¹, thus bounded d globally; it does not by itself imply p_R suppression, since full microscopic d may saturate. No unjustifiable L² high norm assumed. 
More refined: each product in formula has actual propagated bounded camera arm and a regularized arm or gradients. For projection loss, one can use genuine Q product identities and previous actual reached gradient tail / weak Q variance. Crucial new feature: high d enters *only as scalar on reachable signed kernels* (no large ∇d at all). For actual Vs direct term prior identity Vs=P_sol(d b1); testing with f_{h-t}∇g_t and using adjoint solenoidal projection turns that term into another scalar d pairing. To prove true Jp and exclude pure J², still need relative directional source on these actual kernels, especially current T=Va·∇ reached tests and low projected d vs physical p. Full current T may fail uniform operator norm.
No new physical integrations. This is strict actual math bound, not claim Gate D passed.
