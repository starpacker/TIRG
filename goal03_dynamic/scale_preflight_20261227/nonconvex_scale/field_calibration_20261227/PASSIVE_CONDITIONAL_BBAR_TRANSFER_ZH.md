# R5 条件源中心化误差的真实总体严格上界

独立共轭场/质量校准路径、真实偶被动 Gibbs；非原始 MH。定义与 PASSIVE_CONDITIONAL_BBAR_CONTROL_ZH.md 相同：
||a−a_w||²≤ E_mu[(B0+B1 x²)(β0−A_yψ−w)²]。
使用固定 energy basis 两个 cross-fit 试验（reg=1e−4），精确磁量 g 的 sqrt(3/5) 与代码 IEEE 值差单独计费。

Gaussian homogeneous chaos I_n(f) 的第四矩乘积公式，r=0 的完全对称化范数由 binomial 组合精确计数；其他 r 上界使用 unsym contraction。Momentum block Frobenius 质量 M_r(q) 给出 ||f⊗_r f||²≤max_q M_r(q)·||f||²。逐 pair/三元整数卷积计算 M、严格有向 sqrt；R2 独立直接枚举验证三/四次全部块及方差。使用与 fn_field 严格条件 Gaussian BL 密度比较完全相同的参考质量 2.9078145815721927。精确 Gaussian weighted L4 envelope 两冻结根 .158661145/.169601461（旧粗 HC .384）；单组真实密度 L2≤3.317198887694387；新6壳逐层条件 BL 与整数 NTT+CRT 正卷积严格改进至 L2≤1.743719147264641。同一 Gaussian L4 经 Cauchy 导出实际 ||a−a_w||₂≤.209512/.223959（保留旧单组 .288972383/.308898177），包含代码 g 语义差。这个界不依赖条件 spline 或 bbar 导数，且不使用物理轨迹。

它仍不等于完整真实 a_w、R0 的矩积分证书，也不是实际弱 KL、θ 或 Gate D。此次结果仅封闭条件平均近似的一项误差；继续用条件 BL/带符号矩证书控制其他统计量。
