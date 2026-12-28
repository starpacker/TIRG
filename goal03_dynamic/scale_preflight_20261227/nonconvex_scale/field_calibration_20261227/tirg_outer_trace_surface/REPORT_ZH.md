# 真 Gibbs 高低迹合并后的外 cutoff：严格表面积系数

继承 `tirg_passive_high_trace/REPORT_ZH.md` 与 `fn_field_high_mixed_schwinger/ACTUAL_GIBBS_KINETIC_TRACE_LOW_G_ADDENDUM_ZH.md`。高 G_T 与低 G_L 分部积分（最终针对真实低权重）产生相同符号的 trace n_T(a)+n_LT(a)。T 内部人为壳层交界严格不再出现；合并为 n_out(a)=#{p∈T : a−p∈B_R}，B_R={整数 Fourier k:|k|≤R}。其余低权重导数、真正加权散度（普通 div 消去不等于 μ-weighted div 消去）、r/u、谱传播项都保留。这里仅处理此 trace 的精确几何，不替代完整 mixed kernel。

设 T={αR≤|k|≤R}, α<1 固定。对任何固定 a，当 (1−α)R>|a|，任何 p∈B_R\T 移动 a 仍在 B_R。因此精确

    n_out(a) = N_T−L_R(a),
    L_R(a)=# {p∈B_R : p+a∉B_R}.

对 a 非零整数向量，写 a=d v, v primitive, d≥1。Z³ 分解成沿 v 的格点串；投影到 v⊥ 得 rank2 lattice，基本面积 1/|v|（将 primitive v 扩充为整数 unimodular basis，体积投影证明）。每串与球的交集为连续整数区间，平移 a 离开球的点数恰 min(d,该串点数)。距球的投影圆周超过 O_a(1/R) 的投影格点串具有至少 d 个点；短串只在边缘区域。用投影 lattice 基本单元覆盖给半径 R 圆盘点数 π|v|R²+O_v(R)，边缘 O_a(1/R) 却可能含 O_a(R) 的格点，计入误差。故严格

    L_R(a)=π|a|R²+O_a(R),
    n_out(c)−n_out(b)=−π(√5−√2) R²+O(R).

此系数的数学极限约 −2.58193。注意它并不趋零：原有号 volume term O(R³) 消去，真实 sharp ultraviolet cutoff 还留下**有确定 leading 系数的面积项**。因此若归一化 mixed kernel 需比 Jp 更弱，必须证明对应真实跨模 covariance 或其它剩余项再次抵消/压低；不能凭「高壳层边界可消」忽略真实 cutoff。没有修改任何原物理截止。

只计数的 trace_outer.py（R3–48，所有点确定性）可复算。外 cutoff 损失 b/c/difference 表：

|R|loss_b|loss_c|difference/R²|
|---:|---:|---:|---:|
|3|43|63|−2.222222|
|8|279|439|−2.5|
|16|1125|1783|−2.5703125|
|24|2547|4027|−2.5694444|
|32|4543|7171|−2.56640625|
|48|10223|16155|−2.57465278|

R3 shell 本身未必满足 (1−α)R>|a|，故表中全外 cutoff 损失不是 R3 high T 合并 trace 值；只用于上述充分大的 R 极限。

该 leading surface 系数乘 2 Covμ(S_b,S_c)（中心化未归一化 power）。实际 covariance 的精确 interaction Ward 已封存；它在高斯参考为零，而真 Gibbs 未证统一临界阶。本文数学结论适用几何任意物理势，但 trace 进入真实 fixed h / fixed-drive 的全有号组合仍有条件。零物理采样，Gate D 未通过。
