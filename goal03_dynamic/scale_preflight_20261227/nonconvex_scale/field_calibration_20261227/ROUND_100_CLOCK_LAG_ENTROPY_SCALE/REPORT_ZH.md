# R100：短时物理 clock 控制与二维 lag entropy 的联合尺度必要条件
2026-12-31。纯解析，承接 R92 的实际流上界、R94 高能二维 projected KL、R99 真实低模流下界。原 M1 原零场和独立校准严格分开。0 新物理积分、0 新电影、0 确认集。Gate D NOT PASSED。

## 1. 实际 soft current 的尺度与物理 clock 矩直接相连
记 V=R³,D=1/V,s²=χ/V，C0=τ+E∫X²/6 为瞬时恢复；B=V E b_q²，K 为相对于初始斜率 clock χ 的真实零模短时归一化曲率。真实稳态 R99 精确有
```
K=χ(2C0−B),   U_R=V E j_q²,
(B−C0)²/(B−1/χ) ≤ U_R ≤ B−1.5C0+.5 sqrt(B0),
B0=E||Db e0||².
```
当分母为零时 lower 解释为0。R92 真实紧参数窗口 C0,B0 一致有界。若真正 critical family χ→∞、真实短时 K=o(χ)（特别是 K=O(1)），则 B=2C0+o(1)，因此 U_R=O(1)，||j_q||₂=O(V^-1/2)。如果原零场的实际 C0≥.098 已证明的条件仍满足，则还严格 U_R liminf≥.049。不是把有限 R 的 K∼1 拟合当作 proof，不是说整个低块的 current 是 OU，更不是由长时动态指数 z 自动得到 K=o(χ)。

## 2. 将 R94 的绝对尺度替换为实际 current budget
沿 R94 的 cube high block、紧支撑 witness 和真实二维 high energy 观测 Z_obs=(sqrt W1,sqrt W2)。真实 high conditional μ_ℓ 对真正 active clamped ν_ℓ 的二维投影相对熵均值为 ̄d；低背景 imprint M_j = ||E_νℓ W_j−E[E_νℓ W_j|q]||₂。R94 的无 ε 损失条件 variance 界及 R91 试探 qA 微分，实际人口直接给
```
|J|≤ C sqrt(U_R)/(sqrt(V) s³)
         [ V^(-1/2)+sqrt(̄d/V)+M_1+s² M_2 ].            (1)
```
这是 high qA trial 的低 current correction，不是高 C/G 或交互残差；证明只取 q-current 的 Cauchy norm，其他同 R94。式(1) 保留真实 U_R，而不是先套较粗上界。
在候选 χ∼c R^(2−η)（0≤η<.5）中，若 U_R≤C R^γ，且 γ<3−3η，则 fast 固有项趋零。假如 |J|沿子序列≥固定正数，则沿相应子序列至少有一项：
```
̄d ≥ c V² s⁶ / R^γ  ~  c R^(3−3η−γ),
或者
M_1+s²M_2 ≥ c sqrt(V) s³ / R^(γ/2)  ~  c R^(−3η/2−γ/2).
```
这个一般形式统一了前几轮。R92 无条件实际 U_R≤C V s+O(1)，γ=3−(1+η)/2，立刻退回 R94 的 η<.2 与 R^(.5−2.5η) entropy threshold。

**关键强化：** 本轮第1节如果真实 K=o(χ)，则 γ=0，对全部 R83 η<.5 有 
```
|J|≤ C R^(3η/2) [ R^(−3/2)+sqrt(̄d/R³)+M_1+s²M_2 ].
```
若 high qA 的 current correction 不消失，则至少要么仅两个高能量观测量的 conditional lag KL 就达到 R^(3−3η)（η=0 时 extensive）；要么其 clamped 可预测低背景波动不小于 R^(−3η/2)。旧实际 clamped relative EPR 证书 Σ_lag≥(2/C_H)̄D≥(2/C_H)̄d 使第一分支也提供正滞后 EPR 子项的同阶下界。若 ̄d=o(R^(3−3η)) 与 M1+s²M2=o(R^(−3η/2))，則 J→0，即使实际 q current 非零且 U_R 有正下界。此为清楚区分**真实软模不可逆流存在**与**该流是否能供给高模 cubic screening**的严格物理条件，不是原 A/B 相机 KL。

## 3. 为什么该条件比强制高模 Gaussian 更有作用
R94 反例中软非零低背景 p∼s 造成 clamped imprint M∼s²∼R^(−1−η)，不能满足 R93 较强的 o(s^5/2)；现在 η<.5 时 1+η>3η/2，该 imprint **足以满足**新较弱阈值 R^(−3η/2)。所以若实际 true time-even clock condition 被验证，普通软背景的二次诱导本身不再是 high qA current correction 不能趋零的障碍。需要控制的是其他更慢的可预测热背景或二维 entropy mismatch。
已有 R92 独立校准 R8 的 U_R 上界表达式点值 .10790、K 点值1.08488；它们只提示这种更强的实际尺度目标值得检验。R95 根级高阶稳态 closure 未过，R96 current bound 表达式 .03925 仍非总体界，不能认定 K 的 critical uniform condition 成立或 projected entropy 有任何已证上界。原 zero-field branch 不应用这里的独立校准数值。

## 4. 连接 Gate D 三关但不偷换结论
真实临界 χ、瞬时恢复 C0、实际短时 curvature K、q-current 与 conditional lag entropy / low imprint 有了明确尺度约束；R97 又给出了原固定工程 camera 的联合 low-SNR 极限与领先 Hermite 竞争的必要条件。全模型 irreversible current 与相机可观测信息并不相等：要真正确立 Gate D，仍必须证明实际 critical family、同固定物理驱动的有限帧差异和高阶矩/relative contrast，以及 J² 与 Jp 的竞争。这些尚未被当前数据认证，也无 Gate PASS。后续不应再追加同一 Hartree 预测器的大规模静态匹配；需要针对上述实际量的独立 proof/辨识。
