# 有限驱动下一阶、二阶稳态项的精确场剥离（结构与可行性负结果）
延续 actual calibrated R3/4/5，epsilon 同乘冻结 g_R 主动力及均匀共轭场 H_R。这里不读主动数据、不修改 protocol、不宣称有限驱动 KL。H_R=-2.2997887474,-4.1198158188,-7.7047318772（工程量）；其绝对值不是小参数。

设 A=-L_p, δμ=-div_μ，β_g 已含冻结 g_R，β_total=β_g+H e0，J=β_g−∇χ，Aχ=δμβ_g, Eμχ=0。偶被动 μ0 的均值零。平稳密度展开若成立，H1=Hx+χ，A H2=δμ(β_total H1)。利用
 A(fg)=fAg+gAf−2∇f·∇g，
 A x=U_x,
 δμ(β_g x)=xδμβ_g−β_g,0,
 δμ(e0 χ)=χ U_x−∂xχ
逐项得到去常数的严格代数恒等式：
 H2 = H²/2 (x²−E x²) + H (xχ−E xχ)
      + A⁻¹ δμ(β_g χ) − H A⁻¹ J0.
这里 A⁻¹ 的源中心化，J0=β_g,0−∂xχ。δμJ=0 及测试所有低 x 函数给 ∂x[p(x)E(J0|x)]=0；积分有限性迫使该常量为0，故 E(J0|x)=0。于是已证明 high-conditioned neutral gap 2η 可用于该源的变分逆范数，尤其 <J0,A⁻¹J0>≤||J0||²/(2η)。不能直接说完整 ||A⁻¹ J0||_2≤||J0||/(2η)，因为 A 的低投影分量可能非零。

## 非微扰均匀场的重写
对任意固定 H′，定义真实 tilted passive μ_H′ ∝ e^{H′x} μ0。A_H′=A−H′∂x、δ_H′ β_g=δμβ_g−H′β_g,0。仅对活动强度展开，χ_H′ 解 A_H′χ_H′=δ_H′β_g 且中心化。于 H′=0 微分：
 A (∂_H′χ_H′)|0 = −J0，
 归一化常数由 Eμχ=0 的导数决定。这正与 H2 中 mixed residual 一致，故纯共轭场及 Hχx 可全部吸收进 tilted measure（并非消去所有真实交叉），避免把 H^k 的纯梯度响应粗当成不可逆流。

数学 nominal Hartree feasibility（仅求解给定参数的有限维代数方程，没有数据或轨迹）：
|R|H|center x0|matched mass a|sum variance|
|--|--|--|--|--|
|3|-2.29979|-.73224|3.31950|3.19811|
|4|-4.11982|-1.30995|3.90766|4.26310|
|5|-7.70473|-2.09246|6.11458|5.33703|
方程 a=r+u/2(x0²+Σ(K+a)^−1)，H=r x0+u x0³/6+u x0 Σ(K+a)^−1/2。不是 actual μ_H 认证估计，只说明 R5 从 even Gaussian reference m≈2.9078 到强共轭场的变化不应忽略，直接 Taylor around H=0 的绝对 H²、H³ 费用会远超已证微小弱余量。需要独立 tilted 密度比较+实际新 Poisson 控制，不是重新采样物理系统。

## 高阶 endpoint 消元的正确边界
对每阶 U_n=direction-density difference，有 E[U_n|X0]=E[U_n|Xt]=0；最高 H_n endpoint 恰可由正交投影消掉。三阶内部 Z3=H2 M+H1(M²−Q)/2+(M³−3MQ)/6 仍含 mixed drive/field 项。上面的分解可解析取消纯 H 部分；真实 gH²、g²H、g³ 项无法因全局 parity 或 endpoint 约束直接删。更重要的是在 epsilon=1 的 KL 下界需要统一 remainder，而单独算 H1/H2 与 d³(0) 仍不够。一个可能路线：固定 actual H′，直接对 β_g-only 的被动 Poisson 做同样 Hodge、density 与 finite-gap 证书，再证明 small-g 的 uniform signed remainder，不再试图把大均匀场扩展到1。本 note 不声称此路线完成；待证明 tilted μ_H′ 的密度/Poisson/半群边界以及 active perturbation 的统一收敛。旧 R5 weak lower 6.1658e-7 没有可用的统一三阶上界，不能宣布 finite-drive pass。
