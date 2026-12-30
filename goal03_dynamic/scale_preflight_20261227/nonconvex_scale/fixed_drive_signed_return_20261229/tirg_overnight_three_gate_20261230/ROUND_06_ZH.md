# 夜间并行轮 06：局域 UV 信息容量的真实上界、有限局域背景正交 EPR、无相位噪声强度读出

**Gate D OPEN。** 原真实固定驱动稳态、谱 cutoff、物理时间及相机保持不变。无新增物理积分、无 confirmation。本轮终于给出一种隐藏信息机制的真正上界，而不是再将条件解码下界改写：在任何 genuine regular slow critical candidate 上，有限个固定物理局域线性探头的有限时窗不可能承担轮04的高精度隐藏 q 解码；另用相同熵界付清有限局域 UV 背景下 soft EPR 残差的统一性。仍不能将“有限局域”替代全部高模。

## 1. 真实局域探头的有限成本空间/时间移位

在保留谱的固定物理内部开集（可选真实 high annulus 内部）选择光滑偶对称窗口 W(k)≥0，某开集正。任取有限个真实局域线性 probes L_i（原场或 annulus 投影在固定物理位置的实值、固定阶导数等），要求其 Fourier exponential-polynomial symbols 在线性意义独立于窗口开集。其有限 Gram
```
G_ij(R)=V^-1 sum_ret W(k/R) l_i(k/R) conjugate(l_j(k/R))
```
趋于严格正定的积分矩阵（固定 distinct local probes 的 exponential-polynomial 不可能在开集恒为零，除非线性依赖）。因此可构造 actual retained real packet φ_j=windowed Gram dual, L_i(φ_j)=δ_ij，且
```
||φ_j||_2²+||Dφ_j||_2²+||Kφ_j||_2²=O(1/V),
||φ_j||_∞+||Dφ_j||_∞=O(1).
```
空间 norm 取原 normalized inner product。不同局域点固定位置/独立平移保持常数一致。不适用于全局零模或全局 Fourier 测量，也不声称无限多个探头的 Gram 条件数一致。

设 Y 是固定数量、固定物理时间窗中的上述真实测量（可多个固定时刻）。为任意 shift δ∈R^d，在首次测量之前一个固定正长度时间开始，选确定性 smooth Φ(t) 的有限个 φ_j 组合，使开始时 Φ=0、各测量时的 output shift 精确为 δ。对于 |δ|≤L（任意固定 L），原实际漂移
 b=-9KX−tau X−P X³/18+a P|DX|²
使 X+Φ 的额外适应控制 u=b(X)+dotΦ−b(X+Φ) 满足
```
V E∫||u||² ds <= C_L .
```
逐项线性 KΦ、三次差 X²Φ、XΦ²、Φ³、主动差 DX·DΦ 和 |DΦ|²，用原真实空间平移不变局域 E X^4=E Q、E|DX|²=E G、P 的 L² 收缩和以上包 norm。无高阶局域矩或 clamped high/条件独立假设。停止能量 Girsanov（与 5e4a929 同）给真 local observation law μ 的**所有有限幅值平移 entropy bound**：
 D(μ_δ||μ)≤C_L。初始可用真实 slow label f(Z_start) 倾斜（同一初始分布，Φ_start=0），对各固定正质量 f 上界依赖 f/p0 但与 R 无关。

对于零模 q 的 actual regular slow critical slices，可以进一步使 limsup 常数独立于任何**固定** f：f(Z_start) 空间平移不变，真实 weighted Q,G cap 已由慢切片 stationary moment identity 支付。实际 f(Z_t) 与 f(Z_start) 在每固定 t L² 差→0，global Q,G moments uniformly integrable；故固定时间窗 weighted local moments 的 limsup 统一，只需先固定任意正质量 slice。固定区间 indicator 在 normalized q TV→density 与 slowness 下通过 Lipschitz 逼近（边界零质量、global moment UI）继承相同结论。这里没有声称对随 R 收缩 bins 的 uniform constant，也不需要它。

## 2. Gate 1：实际有限物理局域探头连正概率的高精度 q 解码也不可能

先给一般 entropy lemma。κ 是 d 维单位球均匀分布。实际 μ*κ density ≤1/|B_1|，而 shift entropy 与 KL 在第二参数凸性给
```
D(μ || μ*κ) <= ∫ D(μ || μ_δ) κ(dδ)
 = ∫ D(μ_(-δ) || μ) κ(dδ) <= C_1 .
```
因此 μ 绝对连续，h(μ)≥log|B_1|−C_1。均匀二阶矩又给 h(μ)≤C_d（maximum entropy Gaussian）。对每一个固定 normalized q bin 的真实 conditional local Y law（标签在真正观测开始前固定时刻定义），上一节 limsup C_1 不随 bin 而变。可先固定任意数量 K 的 equal-probability limit quantile bins，边界选择在连续 limiting density 的零原子点；实际 bin 概率→1/K。于是该离散标签 L_K 与 Y 的 MI 满足
```
limsup_R I(L_K ; Y_R) <= C_d*
```
其中 C_d* 与 **K 无关**。此处先 R→∞，再 K→∞，完全不偷换成 shrinking-bin Fisher 界。若标签是 slow nonzero Fourier mode 而非零模，对独立均匀空间中心 U 的 local measurements 可用相同论证：control 能量及局域 moment 对 U 平均后恢复真实 global weighted cap，h(Y|U,L) 取平均，I(L;U,Y)=I(L;Y|U) 因 U 独立标签。对固定非零 mode、固定两片，粗 bound f/p0 足以供下节。

假设某仅依赖这些固定数量局部 probes 的 estimator `Zhat_R(Y)`，在某 δ_R→0 有 liminf P(|Zhat−Z|≤δ_R)=p>0。观察前标签 Z_start 与 Z 的差→0 in probability（实际 microscopic slowness），所以对每固定 K，量化 estimator 预测 L_K 的成功率≥p−o(1)（固定 bin boundaries 的邻域质量→0）。Fano
```
I(L_K;Y_R) >= (p−o(1)) log K−log2−o(1).
```
取 R→∞再 K→∞，与统一 entropy 上界矛盾。故 **P(|Zhat(Y_R)−Z_R|≤δ_R)→0 对任意 δ_R→0**；甚至不是只排除全概率解码。允许 estimator 任意复杂、样本标签本身相关；不允许 probe location 自适应依赖未观察的全局状态从而泄漏位置标签。

对比 ROUND04 的 actual root decoder，真慢临界要求两个**全局**隐藏时间平均 (A_T,B_T) 在固定物理窗上正概率渐近解析 Z。故不可能用任何固定有限局域线性 probes 通过任意后处理替代它们并保留同样解码精度。避免将 UV 局部增强视为全球反馈本身：真正反馈必须汇聚随体积增长的测量范围/数目，或其他真正非局部/长时信息。未证实际 H_m 只能局域，因此此条排除一个具体机制，而非原固定驱动实际临界全否定。

## 3. Gate 3：有限局域 UV 背景被严格剥离后，实际 soft-labeled current 保持临界量级

沿用 47f64f7 原高 annulus H、T=P_H[K,M_e]P_H、λ_e> .0043 Vκ²、真实 curl-work row。取 e 为 soft 实 mode，S_e=Eψ_e²、Z_e=ψ_e/sqrt S_e，φ=tanh Z_e。若它是 regular slow critical soft mode，取固定两片 f_+,f_-∈[0,1] 的 Z_e 支撑分别落在分隔区间、mass≥p0，令 Y=L(H) 为固定有限个真实局域 high-annulus linear probes 的**瞬时**观测。用 observation 前固定时间的 shift entropy 转移到实际 t0 标签（真实 slowness）。对任一片，conditional shifted law μ_f 满足对 |δ|≤L 的 KL bound, uniform second moment（可用 f/p0 粗界，无需非零 mode translation invariance）。

**严格重叠 lemma（不同于仅弱收敛或 Fisher cap）**：选 M 使两片 Y law 各在 B_M 内质量≥1/2。κ_{2M} 均匀球平移混合，对 y∈B_M，μ_f*κ density≥1/(2|B_(2M)|)，故 μ_f*κ=c U_{B_M}+(1−c)ρ_f，c=2^(-d−1)。另一方面 D(μ_f*κ||μ_f)≤C_(2M) by shift entropy convexity。Mixture information identity 给
 D(U_{B_M}||μ_f)≤(C_(2M)+h(c))/c。
于是任一集合 A 若 U(A)≥1/2 则 μ_f(A)≥exp(−2(C'+log2))，否则 U(A^c)>1/2 相同。两片分布任何判别有 **统一正 Bayes error**。实际 t0 label 因 slowness 与早 label weighted observation law TV 差→0，保留正界。因此 E Var(φ|Y)≥c>0（对任何 predictor threshold tanh 的两片分隔值，平方损失至少 gap²/4×分类错误）。用 conditional monotone 1-Lipschitz tanh 得
 E Cov(φ,ψ_e|Y)≥sqrt(S_e) E Var(φ|Y)≥c sqrt(S_e)。

设 p(Y)=E[φ|Y], φ_perp=φ−p(Y)，w=T(∇_H φ_perp+φ_perp s_H)。因 Y 线性，测试任意仅 Y 函数 g：
```
E[(∇_H φ_perp+φ_perp s_H) g(Y)]
=−E[φ_perp L^*∇g(Y)]=0 .
```
故 E[w|Y]=0，严格正交所有这些有限局域数据可预测的高 current（不是仅独立 UV）。选 L^* range 的正交基，conditional score derivative 同47f64f7 得 E||∇_H p||²≤E||s_H||²，denominator 界同旧证书。真实 curl-work gives
```
J_perp^Y >= 10^(-10) V κ² [E Cov(φ,ψ_e|Y)]²
          >= c' χ_e / R² .
```
因此若真 χ_e=R^(2−eta_stat+o1)、独立 T_corr=R^(z+o1)，在剔除任意固定有限的原局域 UV measurements 的整个函数空间后，投影 EPR per corr time ≥c' R^(z−eta_stat+o1)。这是**真实 soft-dependent EPR 的局域背景正交一致条件下界**；相比全 annulus H conditioning，明确仅剔除有限局域测量，不能据此宣称 total analytic UV background 已被全部扣除。Section2 排除有限局域解码，Section3 支付这个限定背景下的真实残差，距完整 Gate D 仍有 actual scaling 和 total singular subtraction 两项。

## 4. Gate 2/3：原 shared J² 的强度径向电流可在 noisy intensities 内检验，无需 phase

原各 mode circular Gaussian detector Y=z+N∈R²，N variance σ² I 独立每 frame/mode。观测 intensity |Y|² 的 conditional law 仅依真实 intensity s=|z|²；给定 full latent movie，各 slot 独立。精确 Laplace:
```
E exp(−t |Y|²)|z = (1+2σ²t)^−1 exp(−t s/(1+2σ²t)).
```
因此此 product noncentral-χ² channel 对任何 latent intensity 有限签名 measure 注入：若 noisy signed law 零，则 latent multi-Laplace 在开盒 (0,1/(2σ²)) 零；解析延拓和唯一性得 latent law 零。结合 ROUND05 real shared marginal current 纯径向、ROUND02 R3/R4 bare J² weak current 严格非零，**该弱短-lag 时反方向不需要相位测量也不被原 noisy intensity channel 消灭**。实际 weak signed finite measure 可用已有 Poisson/semigroup differentiability；仍不声称原固定 h 已验收。

更直接的无偏强度矩检测：标准 Laguerre L_n(x)，生成函数 (1−u)^−1 exp(−xu/(1−u))，代入上式严格得
```
E L_n(|Y|²/(2σ²)) | z = (−s/(2σ²))^n / n!.
```
多 slot product 条件独立，任何真实 intensity-monomial time-odd contrast 因而有精确 noisy estimator（无浅层高斯动力学假设）。例如各 mode/不同 frame 的 (|Y|²−2σ²) product cross-covariance 的时反差完全等于 latent intensity 时反差。对 shared 两模 noisy movie、任意实际反演统计 O，midpoint d=(p−q)/(p+q) 给
 I_shared ≥ (E_P O−E_Q O)^2/(E_P O²+E_Q O²)。
若实际线性 intensity cross covariance 偶然为零，不据此断言整个径向流不可见；应扩大 Laguerre degree/时间组合（有限阶在正则缩小信号下可按 ROUND01 正交层级控制，shared 最低可用 intensity degree 2，即原信号阶4）。

本节提供真正不依赖相位的共同 J² 检测机制；原 frozen h、固定非零 a、跨尺度 actual intensity tensor 的 uniform rate 仍需证明。Gate2 原 R3 固定驱动条件排序不改变；三关完整验收仍 OPEN。