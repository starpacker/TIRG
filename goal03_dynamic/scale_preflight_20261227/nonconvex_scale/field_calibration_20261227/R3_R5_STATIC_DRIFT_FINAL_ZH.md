# R3–R5 独立静态漂移诊断完成：真实低模归一化漂移矩显著下降，Gate D 未通过

## 执行状态（固定预算完成）

Jiahe 于 2026-12-27 21:02 上海明确批准本批独立 static-only 诊断。执行遵循 5e67ebc 冻结方案及 750df7a 启动收据：R3/4/5 各2独立根、每根4链、paired coarse/fine h=.004/.002，相同 Brownian，burn=6/sample=6、每.04留下 unordered snapshots。**6/6 roots 正常终止、rc=0，216000 chain-step，7200 完整静态快照**（两级共享 Brownian，不是7200独立样本）。6条原始数组均完成 SHA256 校验并私有持久化；R3/R4归档见前两次提交；R5见本提交。固定预算无重跑、无任何新时间箭头、无调参，R6 未动。所有42个低 shell 实 Fourier 方向分别报告，不择优删掉负值。一级均值、独立8链 jackknife、paired level 差、同快照高阶矩俱全。

## 最重要的观测：量纲一致的 B/D

B=真实未 tamed 连续漂移低方向平方期望。下表为细步长有限 burn 样本估计，括号内为独立链 jackknife SE，绝不是连续真实 invariant certification。

|物理尺度|shell9 B/D|shell18 B/D|shell45 B/D|
|---|---:|---:|---:|
|R3|11.8259 (.2575)|20.9968 (.2415)|47.8873 (.3575)|
|R4|7.1218 (.0822)|11.6651 (.1822)|26.9810 (.1521)|
|R5|4.4312 (.0624)|7.5125 (.1120)|17.2978 (.1849)|

R3→R5 降幅分别62.53%、64.22%、63.88%。乘 κ²=(R/3)² 后得到工程 B_eff：

|R|shell9|shell18|shell45|
|---|---:|---:|---:|
|3|11.8259|20.9968|47.8873|
|4|12.6610|20.7380|47.9663|
|5|12.3089|20.8679|48.0495|

这与 B_phys/D∝κ^-2 的静态开发趋势相容（更强于此前仅要求 B/D=O(1)），但三个有限尺度、同工程壳与匹配 noise/静态参数**不证明渐近幂律**。R3/4/5 的 E physical M2 分别3.24281、3.37090、3.56718。所有 shell 的 fine−coarse B/D 差小于.0031，个别实方向最大.00831/.01280/.01412，明显小于不少采样误差；不能将 paired 差视为严格连续步长误差。

## 真实不可逆流上端的有限样本 plug-in

使用预推导 \(E v_i²/D\le B_i/D+(3S_i+\sqrt{G_i})/2\)（真驻态均值才是定理），本次 shell 平均 nominal 上端：

|R|shell9|shell18|shell45|
|---|---:|---:|---:|
|3|−.1726 ± .2458|−.0333 ± .2390|−.1669 ± .3503|
|4|.5618 ± .0751|−.0185 ± .1698|.0627 ± .1588|
|5|.3641 ± .0618|.1060 ± .1139|.0910 ± .1862|

负的 plug-in 如实保存：并非 v² 为负、不是零流证明，而是有限采样/步长/burn 尚无严格误差封闭。R4/5 shell9 上端非零也**不是下界或测得的真实 current**。为说明量级而非验收：所有相机模式的 pair 平均 plug-in+2 nominal SE 最大值 R3/R4/R5 = 2.7743/2.6485/1.4868；所有独立实方向最大 9.2823/4.6929/3.5670。勿把2SE称为严格或多重比较后的置信区间。实际上一条定理所要求的 across-scale 真 stationary B/D upper 仍需严格数值误差/解析证明。

## 同一批快照 higher moment 与 orbit 诊断（无新增物理调用）

预先列出的 p=2,4,6,8 的 normalized drift p-root，shell9:
R3 [3.4389,4.5399,5.4178,6.1617]；
R4 [2.6687,3.5127,4.1787,4.7344]；
R5 [2.1050,2.7828,3.3418,3.8360]。三个 shell 的 8th roots 皆下降，物理全列 Jacobian moments 也下降。真实反向 arm score 的固定阶解析界因此有明确静态诊断接口，但这仍不证明 v/√D 的全尺度 L⁴ 一致性。

Same snapshots 探索性 orbital ridge（不改变验收）：
|R|A E η/(λmin+η)，η=1|B 同量|
|---|---:|---:|
|3|.015248|.025792|
|4|.013459|.023756|
|5|.013971|.024893|

探索性强 pair 之和上界约.158–.170；不能用有限样本估计未正则化逆 Gram 无限尾，也不能据此把 Gram residual 判为随 κ 渐近衰减。具体数学 sharpening 单列下面。

## 真实 A/B rank-loss 修正（Dreamer 数学建议独立核对）

A/B 三个 q 的每一对均独立。对真实 whitened Gram \(G=\sum r_i²q_i q_i^T\)，由任意两向量 Gram 最小特征值与 Cauchy–Binet，
\[
\lambda_{\min}(G)\ge c\,s_2,\quad c=(7-\sqrt{45})/2,\qquad
\det G=\sum_{i<j}\det(q_i,q_j)^2r_i²r_j²,
\]
其中 s₂ 为三个 r_i² 的第二大值。真正退化需要两模式同时小，不是某一个模式变小。上式有效于 strongest pair 依赖 x；实际所有6×1200 per-level snapshots 核验 margin 非负，三个 R 最小 margin .5385,1.3707,.08985（有限样本核验）。

在任意实际四实维两模式边缘，记 whitened Fisher I_ij。对 smooth p 的 \(\operatorname{div}[x/(|x|²+a)]=2/(|x|²+a)+2a/(|x|²+a)^2\)，积分分部与 Cauchy 得 \(E[(|x|²+a)^{-1}]\le I_{ij}/4\)，令 a↓0 得四维 Hardy。无独立性/高斯假设。于是
\[
E[1/\lambda_{\min}]\le\sum_{i<j} I_{ij}/(2c),\quad
E\|P-P_\eta\|^p\le\min(1,\eta\,\sum I_{ij}/(2c)),\ p\ge1 .
\]
实际白化 stationary directional Fisher 上界仍可能为 O(κ²)，故这不是 ridge 消失定理。无需估计 singular inverse 的工具：
\[
\eta/(\lambda_{\min}+\eta)\le\sum_{i<j}\frac{2\eta/c}{r_i²+r_j²+2\eta/c}.
\]
可直接使用本批 unordered snapshots 的 bounded smooth secondary statistics，或对 physical four-coordinate pair \(\varphi\)（各 D 相同）用正则化 radial log 的真实 stationary identity
\[
-D^{-1} E\frac{b_{pair}\cdot\varphi}{|\varphi|²+a}
=E\left[\frac{2}{|\varphi|²+a}+\frac{2a}{(|\varphi|²+a)^2}\right].
\]
以 \(a=(2\eta/c)\sigma_{\max}²\) 可价格 whitened pair 逆半径，既保留 actual stationary drift 又没有 raw reciprocal tail。实际 R3–R5 exploratory radial identity RHS/LHS（乘 σ_max²/2 并对三 pairs 求和，η1）A分别 .01920/.01959、.01894/.01807、.01896/.01873，B .01926/.01924、.01886/.01814、.01890/.01881；这是有限样本一致性诊断，不是严格界。两模式结果只是价格 soft projector error，未控制剩余 radial 相对相位和完整 time signed cancellation。

**最终判定：批准的静态诊断执行全部完成、诊断趋势正面，科学 Gate D INCONCLUSIVE。** 不开放确认集、不启动 R6 或新箭头；下一步沿真实 joint Fisher 的 radial/closure 中性源与严格 static bounds 推进，不重复本批 raw acquisition。
