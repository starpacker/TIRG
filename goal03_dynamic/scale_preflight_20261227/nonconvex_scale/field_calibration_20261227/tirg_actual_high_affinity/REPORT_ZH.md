# 原实际 active：conditional high coercivity 的 affinity–weighted Fisher 充分方向账本

对象原真实 active stationary density ρ，正参考 γ（原 R3 recovered Gaussian q=K+2.974, mean .824），高/低 Fourier 切分 T/L。这里不假定真实 active density log-concave 或被动 BL 可转移。设 h=dρ/dγ，h_L=Eγ[h|L]，h_c=h/h_L (ρ high conditional ratio)，a(L)=Eγ[√h_c|L]∈(0,1] 为 conditional affinity，s_T=∇_T log h 是 true relative score。参考 γ 的高条件独立 Gaussian gap η=min_{T}q_k。

## 1. 精确 weighted high Poincare transfer

任意真 active conditional-centered w (Eρ[w|L]=0)，令 z=w√h_c，在参考 high space 有 ⟨z,√h_c⟩=0、||z||²=Eρ[w²|L]。投影几何给 |⟨z,1⟩|²≤(1−a²)||z||²。故参考条件 Poincare

    η a(L)² Eρ[w²|L]
      ≤ ||∇_T(w√h_c)||²_{γ|L}
      = Eρ[|∇_T w + ½ w s_T|²|L].

这是 actual high energy 投影，不是把 Γ gap 直接赋予 active。积分真实低 marginal, 任意 δ>0：

    η Eρ[a(L)² w²] ≤ (1+δ) Eρ|∇_T w|²
                       +(1+1/δ)/4 Eρ[w²|s_T|²].

若后来对某个真实 reachable high direction（或全 Q form）独立证明
    Eρ[(1−a²)w²]≤d ||w||²,
    Eρ[w² |s_T|²]≤C_s Eρ|∇_T w|² + c_s η ||w||²,
且 1−d−(1+1/δ)c_s/4>0，则得到真实高 coercivity
    η_eff≥η[1−d−(1+1/δ)c_s/4]/[1+δ+(1+1/δ)C_s/4].
在 previous signed resolvent 中可以用这个真实 η_eff，而不是假设 active Hessian convex。注意 affinity 与 weighted score 两项都有物理成本；仅无权 Fisher 或密度 L² 不能推出全 Q gap。

## 2. 原 R3 真实 density certificate 对 affinity debt 的实际价格

利用 L² radius σ²=Eγ(h−1)²，条件全方差恰给

    E_{ρ_L}(1−a(L)²) = E_{γ_L} Var_{γ|L}(√h)
        ≤ Var_γ(√h) ≤ σ²/(1+σ²).

最后一步由 Hölder (Eγ h=1) ⇒ Eγ√h≥(Eγ h²)^−1/2，故不需要 pointwise ratio lower。原 R3 已核验 σ≤.4251917227372341，真实平均 conditional affinity deficiency ≤.153112 (direct rounded exact formula; see numeric). 这不是 a(L) 的逐条件下界，更不是 full gap。

对任一 w∈L⁴ρ，
    Eρ[(1−a²)w²] ≤ √[σ²/(1+σ²)] ||w||₄².
取 w=Qρ P_t f，真 full Markov stationary L⁴ contraction 给 ||w||₄≤2||f||₄。因此 affinity debt 可直接由已证明的 actual density radius 与固定 observable moment 付上界，无需假设 low component Gaussian。对任意 Q compressed semigroup 的 L⁴ 则不能未经证明移植 Markov contraction。上述 inequality 数学上有效但原 R3 的绝对费用可能太大；active weighted score term s_T 仍未定价，尤其不可由旧 unweighted low score 证书代替。

此结果给实际 active high coercivity 的具体可验证 sufficient route，未证明关键 weighted score 或 uniform critical affinity，更不是 actual h=.004 complete signed upper。没有新积分、确认或 Gate D PASS。
