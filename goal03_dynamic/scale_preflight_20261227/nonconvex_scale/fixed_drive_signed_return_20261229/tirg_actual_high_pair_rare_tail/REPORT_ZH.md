# 真实被动条件高场：双传递与 dressed inverse 的所有阶集中及稀事件尾

扩展 6df8d9c 中两个实际条件方差定理，从二阶到任意 p≥2 并给出 p 依赖。这一步可用于原 critical 的有限幂稀有质量，而非只给均方诊断。仍仅原真实**被动** safe high conditional Gibbs，物理体积 V=R³、高 Hessian≥cV；不能直接套 active conditional law。设 m=E_H ψ，ξ=ψ−m。所有常数（含 p 前因子）依赖安全凸性、固定维数、傅里叶物理归一化和有界乘子，而不依赖 R 或给定低场。

## 1. 高条件 Lp Poincare 和点值中心矩

真实条件强凸给对任意光滑实/复函数 Z，
    ||Z−E_H Z||_p ≤ C sqrt(p/V) ||D_H Z||_{L^p(H;L²)}.
可用条件 reversible diffusion 的终端 martingale证明：physical coordinate generator Δ_H−D_H U·D_H，梯度半群收缩 e^(−cVt)，按 martingale representation 与 BDG（p 依赖 O(√p)）积分；令终端时间→∞，常数由 ∫ e^(−2cVt) 给出。也可用标准强凸 LSI 的 Lp-Poincare 推论。点值 ξ(x) 是 Lipschitz 常数 O(√V) 的中心线性泛函，因此
    ||ψ(x)||_{p,H} ≤ |m(x)|+C√p
通过 Herbst 高斯集中。没有使用真实 ψ∞ 一致有界。

## 2. 中心高 pair 的 p² 尾，避开 sharp球 Lp multiplier

令 f₀=ψ²−E_H ψ²，S 为任意前页规定的 phase×Fourier multiplier（或其转置）且 kernel K 满足 ∫|K|²≤C V。逐点 E_H Sf₀=0，由 Lp Poincare 及梯度链式规则
    ||S f₀(x)||_{2p,H}
      ≤ C sqrt(p/V) [∫ |K(x,y)|² (m(y)²+p)dy]^1/2.
推导在高坐标梯度中先投影（L² 收缩），再用 Minkowski 空间 L² 混合范与实际 pointwise ψ 的 2p 矩。并非用 S 在空间 L^(2p) boundedness，故任意不光滑 Fourier mask 也合法。

乘 ψ 取条件 Hölder，空间 Minkowski：
    || ||ψ S f₀||₂ ||_{p,H}²
      ≤ C p/V ∫ (m(x)²+p) [∫ |K(x,y)|² (m(y)²+p)dy] dx
      ≤ C p (||m||₄²+p)².
最后用 |K|² 的 L¹≤CV 与真实空间 L² Young。若 S 复合固定相位，|K| 不变。

所以 C_δ=∫ e^(-iδx) f₀ T f₀ 的全高物理梯度满足
    || ||D_H C_δ||₂ ||_{p,H} ≤ C √p (||m||₄²+p),
再一次 Lp Poincare 即
    **||C_δ−E_H C_δ||_{p,H} ≤ C V^-1/2 p (||m||₄²+p).**
取 p=2 恢复原方差量级（统一常数略松）；p 可增长。用 Markov 选择 p≈x（x≥2）或整 p，得
    P_H(|C_δ−E_H C_δ| > C V^-1/2 x (||m||₄²+x)) ≤ e^(−x).
例如若 ||m||₄²=O(1) 或 polylog，x=A log R 即得任意事先指定的 R^-A 稀有概率，实际幅度仍 R^-3/2×polylog。若 m 较大，保留真实 m 依赖。这个结论逐给定低场成立、允许任意固定几何高通 T，不需高频随机相位独立。归一化外壳行平均可用 Lp 三角，行间相关无关。

## 3. 真实 full dressed inverse normalized trace 的 subexponential 尾

前页任意实际随机安全 positive Hessian inverse 外壳迹
    F=R^-2 Re Tr[T P_O L_I(ψ) P_O], |O|≤C R², ||T||op≤C,
已经确定性证明
    ||D_H F||₂≤C R^(3/4)||ψ||₄.
条件 pointwise 高斯中心再用空间 Minkowski（p≥4；p∈[2,4] 用 p=4），
    || ||ψ||₄ ||_{p,H}≤||m||₄+C√p.
因此
    **||F−E_H F||_{p,H} ≤ C R^-3/4 √p (||m||₄+√p).**
对有限多个相对移位迹差仍适用三角，不需要逐阶展开内域逆。尾部 E_H 事件 e^-x 对应尺度 C R^-3/4[√x||m||₄+x]。这只覆盖 inverse/Schur covariance 的 normalized trace，不是裸 stiffness return 或含高场权的任意测试。

## 4. 实际临界子目标边界

被动中心 pair 的真正 heat fluctuation 尾现在在 polylog 条件下可付有限幂稀有质量，而不是仅靠 Chebyshev。由 Jensen ||m||₄⁴≤E_H∫ψ⁴；原全场径向四次尾可进一步筛选实际低场高条件矩过大的概率，但带真实低权/active likelihood 的尾仍必须单独定价。条件期望含物理能量型低响应及 nonlocal even 相对壳裁剪，不能删去。对 fixed-drive active actual conditional Gibbs/LSI 不成立的潜在问题，另页 Stein-current transfer 给出精确待支付项。本页未证明 θ、完整 A/B KL 或 Gate D PASS；无新物理采样。
