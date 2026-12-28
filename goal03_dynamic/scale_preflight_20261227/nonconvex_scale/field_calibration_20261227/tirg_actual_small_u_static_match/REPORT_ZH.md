# 真相互作用的正确静态匹配：pure J² 非零的有限 R 存在性证明

原请求是排除 b,c fixed h=.004 的 J² 竞争。此前已有实际 small-u compensated SH 反例以及现在 Gaussian 正确 static target (M=0, C=ξ/L=.280) 的严格非零 coefficient。本项把后者严格推进到 **real u>0 interacting finite Galerkin** 且真实质量/场独立匹配，而不是 Gaussian-only。它是必要性反例，不是原 u=1、真实固定驱动或 R→∞ 的 Gate D 判决。

## 1. 真静态 calibration continuation

取固定 R3 或 R4（原 b,c geometry），true polynomial drift
    b =−(K+r)X−uPφ³/6+J VJ(X)+H e0,
pure eigen-direction λ=0，h=.004。定义真实 stationary M=E X0 和 C=√(S0/S1−1)/(2π)，S0=Var(X0), S1=first-shell mean power。C 使用实际 centered zero-mode。Gaussian point u=J=H=0 时

    M=0, C=3/(2π√r), r*=9/(4π²(.280)²)>0.
    M_H=1/r*, M_r=0, C_H=0, C_r=−C/(2r*)≠0.

此处 M,C 为真正 equilibrium Gaussian 静态 quantities。于是两静态 observable 对 r,H 的 Jacobian nonsingular。有限 R 在该正质量邻域的 stationary polynomial responses 可用前置真实 flow tangent proof（见 fn_history_bc_small_u/ACTUAL_SMALL_U_COMPENSATED_BC_COUNTEREXAMPLE_ZH.md）：添加数学 κJ² conservative quartic stabilizer建立统一 u≥0,J small 的 contraction 与所有固定阶矩、参数导数连续；在每固定 real u>0 的足够小 J 邻域原未稳定化模型自身合法。M,C 及其 derivatives 连续，C root denominator 保持正。

故先在 J=0,u≥0 小范围通过 implicit function theorem 得真实 r(u)>0 使 C=.280（H=0 真实 passive sign symmetry 保证 M=0）；再对每个 u 小范围，在原 drift real J,H,r 上局部 IFT 得 r(u,J), H(u,J)，**真实 independent static constraints M=0,C=.280 exactly**。不从 arrow 选择任何参数。对 stabilized family 同理，静态路径的一阶 J derivatives 相同，二阶 conservative 变化不影响下文 arrow coefficient。

## 2. 真 fixed h coefficient 的稳定性

全场 sign symmetry (X,J,H)→(−X,−J,−H)，r,u invariant，M odd/C even。IFT uniqueness ⇒ H(u,J) odd、r(u,J) even。因而 r′(u,0)=0，H′ determined solely by M=0: at u=0 H′=−Γ VJ,0 (field normal-order). r″ gradient tangent、auxiliary stabilizer J² quartic gradient tangent 在被动 additive-noise family 的 first signed time-arrow 均严格为零。真实 F_bc(J,u) 沿 exact calibration curve 为 even, F(0,u)=0，

    F_bc(J,u)=c₂(u)J²+o(J²).

c₂(u) 连续于 u=0：真实 stationary pullback tangent moments及 fixed finite h flow derivatives连续，r(u),H′(u) IFT响应连续。已有 small-u proof 的 polynomial chain arguments 同样适用于 C based on finite second moments。对于 u>0，去掉 auxiliary stabilization只改变 order J² 的 pure gradient tangent，故 c₂(u) 不变。

最新 exact Gaussian matched response 证明 c₂(0) strict negative：
    R3 [−.000062373464762,−.000062373464761],
    R4 [−.000078777425537,−.000078777425536].
因此存在 u_*(R)>0 及对每个 0<u<u_* 的 J_*(u,R)>0，使 0<|J|<J_*：

    真实 u>0， M=0, C=.280 exactly， F_bc(J,u;.004)<0.

这是存在性证明（未给 numerical u_*），不交换 u,J,R limits，不将 low charge tree Gaussian recurrence 用于 u>0 数字。

## 3. 科学边界

它排除了「只需 exact independent field+mass static calibration、真实 quartic interaction 与 fixed original geometry 就能普遍推出 pure J² 消失」的逻辑。它没有反驳原 frozen u=1 / physical u_R∼R、actual fixed g、critical exponent；真实临界 RG eigenoperator/whole-history cancellation 仍有可能，必须另证。这与新的薄壳 actual generated local gradient、residual O(n²) 证明相容：后者控制高壳产生的局域机制，不会自动消除低尺度 intrinsic pure J competitor。未调原物理验收，零新增积分，Gate D 未通过。
