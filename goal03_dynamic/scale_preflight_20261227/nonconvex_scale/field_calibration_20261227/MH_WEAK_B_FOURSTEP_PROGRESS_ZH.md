# 原始离散 MH 真实四步：严格有符号残差部分与准备源控制

原有冻结 B 相机 witness、h=.001、实际四次 Gibbs 和真实 MH 门保持不变。L4 密度改进后参考四倍单步严格下界 4.0751185169e−6。此 REF 不等同于实际 K^4。

## 严格签名传播残差的一组进展

独立 agent 在固定 8351 真实 K/J 的试探矩阵上，使用 A_j=d_a^j a、B_j=d_b^j b（精确参考衰减），D_i、G_i 为确定性双试探（不重新拟合真实物理）。通过详细平衡恒等式，18个有符号 residual 一次内积可写成真实 source poly、unadjusted Gaussian joint increments 和真实 rejection。全部物理立方48方向投影后再计算精确 Wick；共同 rotation，非数学节点化替代。joint increment Q 对交换源/候选严格对称，反向 J-divergence 使 rejection squared price 有严格 √2 改进。完整 signed orbit projection 真实一次修正下界 **−7.220493e−7**（早期未投影−3.515404e−6），主项剩余 **3.353069e−6**。真实 dual propagation residual 以及 EJF 交叉项仍未付，不能宣称真实四步正号。独立完整报告 MH_WEAK_B_FOURSTEP_DAMP_DUAL_ORBIT_ZH.md 及21项SHA。旧 empirical Galerkin 粗价与此不同，不混用。

## 准备项

冻结 h_trial×F_trial 的真实 Gibbs 零模 Stein 控制已完成 exact rational construction+有向系数导出和 guarded 乘积审计。c2.5 的有符号 trial preparation interval [−1.0791e−6,5.607e−7]；此前普通 CV 下界−3.803e−6。该区间只支付两个 trial 的乘积，不付 δh、F_err 及其交叉项。

另外从真实 proposal tangent 中可分离精确常量零模 force c=1363400583/585244660。若 f=c e0，则真接受边 t_f−t_r=χ(y)−χ(x)，χ=c(x0−hG0/2)。故其 J 恰为 [K,χ]，启动源 S=(I−K)χ，完整四步循环与准备项的该部分合为 −<K^nχ,F_true>；不可仅删掉源或认为有限启动无梯度力贡献。剩余 centered force f−c e0 的精确 Gaussian force² variance 与较紧CV给 μ force²≤2.082984641，S_centered Hminus1≤.045639727，n=48/52/56/60 H_centered L2 上界分别 .203600/.211847/.219791/.227464（前全源 .398–.445）。证明源负一阶控制严格，但未严格界定 K^nχ 与实际 F。

## 负结果与开发
冻结参考 F4 相同 cubic coefficient 精确有理数约4.19e−16（仅来自有限小数 c，不假装精确零），Gaussian F_ref L2~6.64e−20；真实 F_trial 主要来自真实传播偏差。确定性第一阶 e_det 经过 reference KG Wick 传播的 F_det L2（实际数学根显示）约1.18–1.21e−5，而 F_trial~2.63–2.73e−5，差仍2.45–2.47e−5，不能用 F_det 代替实际。端点 cubic 的不同参考/实际数值诊断符号并不稳，不宜替换用户核心物理量。
目前另独立 agent 推进冻结 h_trial 与实际 F_true 的六聚合 dual 签名误差，root 开发全部准备60步 residual 的 cubic 投影聚合。这都是数学条件积分，无物理路径采购；跨尺度 Gate D 未更新。
