# 真原主动场的精确 eigenshell 条件可逆性：非可逆性全部来自跨壳不相容/概率流

非微扰数学，原 finite Galerkin M1 physical normalized variables，D=noise diffusion (1/V in physical normalized shell, 1 in original engineering)。写 full drift b=−∇E_pass+g P|∇φ|²（原固定 λ=J）。不用 Gaussian、弱 J、条件 low static matching。该结果只是物理结构分解，尚未定价 critical signed flux / camera exponent。

## 1. 任意固定其余场下，单 Laplacian eigenshell 精确 gradient

把 y restrictions 为一个完整实 Laplacian eigenspace E with K=κ* on E，x 为**任意**其余 Fourier 模（不需要是 bounded finite low 或 slow）。令 P_E projector。恒等

    P_E|∇(x+y)|²
      = P_E|∇x|² + P_E((Kx)y)
        + [P_E M_x P_E,K_E]y +(κ*/2)P_E y².

K_E scalar implies commutator=0 exactly。Pure rest term P_E|∇x|² constant in y (不需假设其 high projection vanishes). Symmetric multiplication M_{Kx} gives quadratic gradient; self term gives cubic gradient. 所以 clamped y generator is exact gradient drift with potential

    E_E(y|x)= E_pass(x+y)
             −g <P_E|∇x|²,y>
             −(g/2)∫(Kx)y²
             −g κ*/6 ∫y³.

Regardless of x, original quartic dominates at infinity in finite dimension, unique smooth conditional clamped Gibbs ν_E(y|x)∝exp(−E_E/D), detailed balance. For arbitrary rest this ν_E may not strongly convex (large x), but exact reversibility does not require global gap. 若 x bounded and safe stiffness, earlier cubic Hess lower yields gap, not asserted for arbitrary x.

Full real physical active Jacobian curl between basis e_i,e_j:

    <e_i,Db_act e_j>−<e_j,Db_act e_i>
       =2g(K_j−K_i)∫φ e_i e_j.

Proof direct differentiation 2g∇φ·∇ e_j, integration by parts and eigenvalue equations. Passive Hess symmetric. Thus within any exact eigenshell deterministic drift curl identically zero for **all fields**, across shell generically nonzero. Different shell clamped potentials need not be compatible conditional Gibbs specification; cannot multiply their normalizers and declare full equilibrium. Across-shell incompatibility is the source of irreversibility; no within-shell clamped circulation.

## 2. True actual stationary conditional law vs clamped Gibbs

Let ρ full true active stationary, x=rest, ρ_x marginal, ρ_E(y|x) true conditional, full current velocity v=b−D∇logρ. Define h_E=ρ_E/ν_E. All shell derivatives see x fixed.

    v_E = − D ∇_E log h_E.

This is exact because b_E=−∇_E E_E and ν_E true clamped Gibbs. Full stationary divergence decomposes:

    div_E(ρ v_E)=−div_x(ρ v_x).

Substitute ρ=ρ_x ν_E h_E. With clamped reversible generator
    L_E^ν=D ν_E^-1 div_E(ν_E∇_E),
we get exact conditional Poisson equation in ratio

    L_E^ν h_E = div_x(ρ v_x)/(ρ_x ν_E),
    E_{ν_E} h_E=1.

Right source has zero ν_E mean by marginal current stationarity. Thus intrashell deviation from clamped Gibbs is **literally driven by external shell flux divergence**, not independent nongradient drift within E. If clamped ν_E has η_E gap and source form dual paid, solve h_E−1 by exact −L inverse. Cannot assume source small or η uniform at all x. Curvature scale earlier at x=0, actual conditional x may include all other high-ish modes.

Entropy production (true diffusion D constant) decomposes into exact shell terms:

    EPR = Σ_E (1/D) Eρ||v_E||²
        = D Σ_E E_{ρ_x} E_{ρ_E}||∇_E log h_E||².

This is full current norm identity, not observed KL equality (camera information is coarse-grained). For each shell energy, conditional divergence source also gives log-ratio test:
    D Eρ||∇_E log h_E||² = Eρ[v_x·∇_x log h_E].
Sign follows full Eρ v·∇log h_E=0 and v_E=−D∇_E log h_E. Positive RHS is signed external current transfer; cannot discard it. All sums/tests through finite-R tail/domain localization. This exposes specific dynamic debt in moving from reversible clamped shells to real active conditional distributions.

## 3. Implication for fixed-frame signed propagation and caution

Physical thin-shell reversible comparator theorem previously indicated residual width suppressed. Exact eigenshell now gives a sharper generator reason even if other modes are not slow: every shell individually clamped reversible; only mixed-shell conditional flux carries arrow in full dynamics. But a thin shell may receive substantial probability flux from other shells, not controlled by intrinsic local remainder or count. Need uniform physical scaling estimate on inter-shell flux (or specific camera reachable directional pairing), where real dynamics can preserve long memory. A b,c powers lie in different K shells; this does not imply their arrow zero.

This is exact nonperturbative structural physics, not proof of universal exponent or I_A/I_B. All original experiments unchanged, no new sampling, Gate D NOT PASS.
