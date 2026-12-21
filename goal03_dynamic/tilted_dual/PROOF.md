# 新混合矩下的早端分部费用

原三维连续稳态的双漂移费用，在固定 [late 绝对质量](../late/combined.json) 下由 $5.658184$ 降至 $5.050202$，单位为 $10^{-6}$。这两个数是采用同一个旧参数作的费用比较。双漂移只是整个余项的一部分，不能单独判号。

[upper.json](upper.json) 按 [原 344 格](../collapse/two.json) 排序，每项为可直接替换 [tilted/prices](../tilted/prices.json) 中同序 drift 的十进制字符串。126 格改善。所有行都适用于原 b 转移族的任意系数。程序没有载入 tilted 的新控制系数。

## 静态输入

[prepare.py](prepare.py) 在全新进程安装 [tilted/install](../tilted/install.py) 的共同支持线和实体混合矩。逐项取原位移单项式和加强角向上界的较小值，重算 [late_dual 第二节](../late_dual/PROOF.md) 的 $M_j$ 行、$M_j e_{-i}$、同刻 $U^m|X_i|^4$，以及 [方向分块](../pair_orbit/PROOF.md) 的所有场幂。保留完整 $U=Y^2+.115\|X_\perp\|^2$ 权。输出与原上界分别取小。场幂缓存与现有行程序共用同一组参数，调用前检查缓存为空。

[bound.py](bound.py) 以 [tilted_jac](../tilted_jac/PROOF.md) 的完整列平方矩、tilted 的 single、force、early 和 prices 表重新计费。early 的 force 加绝对中心只用于三条场腿已经全部到达 t 的 $L(t)$。$X(t)$ 到 $Y(x)^6$ 的时距仍由该表覆盖。direct、terminal 中只含真实终点 $Y^{2m}$ 的矩不能换作较早时刻含 U 权的矩。它们和反向得分 source 的作用仅保留在上游已有的对应费用中。新前向分部项没有使用反向得分，也没有把两时刻场的联合律换成静态律。

## 时间积分与系数

逐格使用 [late_dual 第一至三节](../late_dual/PROOF.md) 的同一恒等式和切流上界。设 $p,q$ 为 [second](../collapse/second.py) 的 x、t 格编号。早端至 x 的最大片距为 $p+1$，t 至 x 的最大片距为 $p+1-q-1_{\rm t\_high}$。每个中间 m 腿开始移动后，至 x 最多 $p+1-m$，至 t 最多 $q+1-m$。向前移动过程中较早的腿会一起移动，场幂应用当前两个至 x 上端的较小者。所有 Q 只用零至相应上端的闭区间。对单一时刻已有的同刻力矩只在该腿确定与标记力同刻时才启用。

有中间腿的格保留条件指数积分。无中间腿且不受 b 改变的格仅依原核重建 Bernstein 绝对控制系数和重心。对于两条余腿都位于 t 且 $p<3$ 的全部 45 格，直接使用统一最大时距上界。该上界对 b 独立，控制向量改变时这些格应乘重算后的核绝对质量。最后与原 [late_dual](../late_dual/bound.json) 中独立于 b 的 upper 列及 tilted/prices 的 drift 列取小。其他各列价格保持不动。

从仓库根执行 python -B goal03_dynamic/tilted_dual/verify.py。在两个新进程逐项复算 prepared.json 和 upper.json，核对 344 格并以旧 late 质量给出上述对照。
