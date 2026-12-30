# 夜间三关并行轮 03：独立 Abel 物理时钟、真实隐藏谱相干性、方向性相机 KL 上界

**Gate D OPEN。** 原真实稳态、固定主动驱动、原噪声和冻结物理帧协议，零新增轨迹/物理积分、未打开 confirmation。全部公式使用原 M1 物理时间 s=R² t_engineering（此前记为 9 t_phys）及原 V=R³，D=1/V。没有把 R 当作独立物理相关长度。

## Gate 3：给出不依赖 z=2 或单指数拟合的真实物理时钟

任取原真实稳态一个中心化实观测 Fourier 坐标 F，S=E F²>0，χ=VS。其中心 stationary covariance spectral measure ν_F 总质量 S。定义
```
m_F(T)=(1/T)∫_0^∞ e^(−t/T) E[F_t F_0]/S dt
      =(1/S)∫ [1/(1+T²ω²)] dν_F(ω).
```
对原有限 R 非退化扩散唯一稳态、中心相关混合，ν_F(0)=0（无原点原子）。m_F(T) 严格单调连续从1到0。因此唯一 **T_F: m_F(T_F)=1/2**。这是真正可独立定义的物理时钟；不要求时域 C(t) 全正、单指数、严格单调，不按名义帧距反向定义它。

记真实 stationary solenoidal velocity j=b−V^-1 ∇logρ，j_F 为该单位实坐标分量，E j_F=0。对任意中心标量过程 Y 定义
 P_lambda(Y)=∫(lambda²+ω²)^−1 dν_Y。
λ=1/T。真实正反向 martingale 恒等式（974a00d），在独立 t~Exp(mean T) 的联合 L² 中直接取三角和反三角：
```
|sqrt(S[1−m_F(T)]) − sqrt(P_lambda(j_F))| ≤ sqrt(T/V).       (1)
```
证明 E_t E(F_t−F_0)^2=2S(1−m_F)；E_t E(∫_0^t j_F ds)^2=2P_lambda(j_F)，因为 E_t cos(ωt)=λ²/(λ²+ω²)；正反向 martingale 方差各 2t/V，差的一半 L²≤sqrt(2T/V)，再除 sqrt2。无需独立正反 martingale。以普通真实漂移 b_F 替代 j_F，正向 SDE 给完全相同的 (1)（同一个方差预算）。

特别在 T_F:
```
|sqrt(S/2)−sqrt(P_(1/T_F)(j_F))| ≤ sqrt(T_F/V).
```
若真实物理时钟快于静态尺度 T_F/χ→0，就有 **V P_(1/T_F)(j_F)/χ→1/2**，真实 b_F 亦然。故不能用“只有热噪声或静态涨落就造成了快时钟”解释这种跨尺度行为。

进一步令 L=−S_op+A，S_op 自伴非负、A skew；K_lambda=λ+S_op。在有限 R form domain 上，真实 real resolvent 对角值
```
C_lambda=<F,(λ−L)^−1 F>
         =<F,(K_lambda+A* K_lambda^-1 A)^−1 F>
         >= S²/[λ S+1/V+H_lambda],
H_lambda=<j_F,K_lambda^-1 j_F>.
```
最后不等式以 F 本身为变分试探，〈F,S_op F〉=1/V（单位线性 Fourier ）, A F=j_F。严格的 real form identity 可用闭形式/Galerkin resolvent，并在固定 R 真实有限矩下取极限；等价由反正向方程的能量分解得到。T_F 时 C_lambda=S/(2λ)，故
```
H_lambda >= S/T_F−1/V,
V E j_F² >= χ/T_F²−1/T_F.
```
另因 j_F resolvent 的 symmetric 上界 P_lambda(j_F)≤T H_lambda，若真有 H_(1/T_F)≤C/V，则 (1) 给 **T_F≥χ/[2(1+sqrt(C))²]**。这是准确的、仅一方向的 form-norm 目标，而不是假设全平稳谱隙。特别若标准静态 S~R^(-1-eta_stat)、T_F~R^z（同一真临界族），一个这样的真实 uniform bound 排除 z<2−eta_stat；若 z<2−eta_stat，必须有上述非平凡放大的真实电流谱。没有由它确定 z 的上界，也未宣称真实 H_lambda 上界已建立。

## Gate 1：真慢临界候选必须在其独立恢复时钟前出现近乎完全同号的真实隐藏低谱相干

沿 974a00d 已证的原 deepest-window 实际零模表示 W=q−m：
 b_q=δ(H_m)−δ(KW)，δ 为中心化，原实际 E(KW)²≤C² S。在 regular slow critical candidate 下，固定物理时窗的 restoring lower-tail theorem 联合真实 slowness 给 E K W²≥d S+o(S)（d>0，已付该固定窗条件）。令
 ℱ_lambda=λ/(λ²+ω²)^(1/2)
为实际 stationary path Hilbert space 的自伴有界 Fourier multiplier（不假设过程 Markov）。m_W(T)=||ℱ_lambda W||²/S。如果处于 pre-decorrelation 时尺，即 m_W(T)≥1−δ0，其中 δ0 固定足够小取 C sqrt(δ0)≤d/4，真实 covariance
```
< ℱ W, ℱ δ(KW) >= <W,KW>−<(1−ℱ²) W,δ(KW)>
 >= (d−C sqrt(δ0)+o(1))S .
```
因 0≤1−ℱ²≤1，|| (1−ℱ²) W||²≤δ0 S。故 ||ℱ δ(KW)||≥c sqrt(S)。由上一节 (1) 的 forward actual b 版：
```
||ℱ [δ(H_m)−δ(KW)]||/sqrt(S)
 = λ sqrt(P_lambda(b_q)/S)
 <= λ sqrt(1−m_W(T)) + sqrt(λ/χ).
```
沿任一真慢候选、λ_R→0 且仍在上述 pre-decorrelation 时尺，右端→0，而 KW filtered norm≥c sqrt(S)。于是
```
||ℱ δ(H_m)||/||ℱ δ(KW)|| ->1,
<ℱ δ(H_m),ℱ δ(KW)>/(||ℱ δ(H_m)|| ||ℱ δ(KW)||) ->1.
```
这是**真实隐藏源与实际恢复项的低频同号相干性**，不是仅协方差非零、不是谱质量来自任意频率。任何固定充分大 M，KW filtered 高频 |ω|>Mλ 的 norm≤C sqrt(S)/sqrt(1+M²)；因差为 o(sqrt S)，hidden filtered 高频也小。因此 const M,c'>0 有
```
ν_Hm(|ω|≤Mλ_R) ≥ c' S .
```
真实微观 slowness 对每固定 t 给 m_W(T)→1 对所有固定 T，故存在 T_R→∞ 的 pre-decorrelation 序列，不要求预先知道 z。此命题把真正低频隐藏反馈限制在独立物理恢复前的窄谱窗，要求实际低频输入同号对齐，不能只堆 UV EPR 或高模瞬时方差。若能证明原 actual hidden source 在这些窗的谱量 o(S)，则排除此 regular slow 临界候选；此真正谱上界仍欠，未证真实临界点。

## Gate 2：在原固定帧距上给真正方向性电流谱的 noisy-camera KL 上界

原五帧实模式单位坐标 F_i 的 centered variance S_i、χ_i=VS_i；令 T=4 h R² 对应原最大真实 frame separation。对任意 0≤t≤T，
```
E(F_i(t)−F_i(0))²
<= (5/2) E_Exp(mean T)(F_i(t')−F_i(0))²
<= 5 [sqrt(P_(1/T)(j_i))+sqrt(T/V)]² .
```
第一步使用 1−cos ωt ≤ (5/2)(ωT)²/[1+(ωT)²]，可直接按 |ωT|≤2 或≥2 分支验证。第二步 (1)。这是使用 actual variogram 的真 upper，未假设固定 frame fraction of T_F。

即使不假设规则高阶矩，原独立 Gaussian readout、真实 forward/reversal 同一 latent path 耦合和 KL joint convexity 已给 I_C≤.5 E||U−T_rev U||²。因此原 detector whiten 内每个 mode 的系数若为 σ_i^{-1} times 原 raw conversion，就可逐项代入上式获得真 direction-current resolvent movie KL 上界（可与直接 variance 上界取 min）。不以全态 UV entropy production 作 loose 上界。

若采用 53ddc39 所述真实规则缩小信号 family：U=epsilon X，标准化坐标 W_i=F_i/sqrt(S_i) 的固定阶 moments 一致，实际 whiten amplitude 比值有界，则定义
```
d_C²(T)=max_measured_i min{4,5[sqrt(P_(1/T)(j_i)/S_i)+sqrt(T/χ_i)]²}.
```
完整信号 normalized movie 实际 same-path reversal difference 的 L² norm ≤C d_C；tensor telescoping 和 Cauchy-Schwarz
```
||M_n|| ≤ C_n epsilon^n d_C .
```
因为 ||X^⊗n−(T_rev X)^⊗n||≤n||X||^(n−1)||X−T_rev X||。**只需要二阶时间增量，不需要此前更强的全阶时间增量缩放假设**。利用原 symmetry M1=M2=0、A 奇数全零，实际 Hermite hierarchy：
```
I_A <= C_m epsilon^8 d_A²(T)+C_m epsilon^(2m+2), m≥4,
I_B <= C_m epsilon^6 d_B²(T)+C_m epsilon^(2m+2), m≥3.
```
这使两相机真实低频 current power 与物理 frame separation 可直接进入信息上界，而不是把独立 z 预设为2；若 d_C²∼R^-2d，则 θ_A≥4 eta_stat+2d_A exponent，B≥3 eta_stat+2d_B exponent（按实际 raw noise convention，非必然 Jp）。原 B 额外通道实际跨尺度有符号下界、原 A 的实际 spectral current rate 仍未支付，不能据此宣称 IA<IB 跨尺度或通过 Gate D。

## 已有合法预检的反向约束复算（没有新增采样）

R4/R5 预检已储存 cutoff normalized ACF integrals G(2),G(4),G(8),G(16)。对任何真实 |c(t)|≤1（若这些是实际总体 cutoffs），每区间 [a,b] 固定积分 I=G(b)−G(a)，exp 降权的 integral 最值由 +1 与 −1 的 rearrangement 取得，正区间长 p=(b−a+I)/2：
 max=e^(−a/T)+e^(−b/T)−2e^(−(a+p)/T)，
 min=2e^(−(b−p)/T)−e^(−a/T)−e^(−b/T)。
尾 ≥16 的 absolute 贡献 ≤e^(−16/T)。这是无需线性插值或正 ACF 的诚实包围。将该公式用在原 fine-step pooled q 已存的**名义** cutoff 值，取 T=名义χ：
| R | τ | χ | m(χ) 仅 cutoffs 包围（名义敏感性） |
|---|---|---:|---|
|4|-.234|3.090265|[.28448,.63920]|
|4|-.15625|4.096216|[.30887,.64565]|
|5|-.234|3.714027|[.31064,.64695]|
|5|-.15625|4.970058|[.30089,.64497]|

四个均跨 .5。即使临时把已存 cutoff 当精确，保守区间尚不能判定 clock T_F 比 χ 快还是慢。该包围不利用所有 positive definite 约束，所以不是不可辨识反例；更不是统计置信区间。所有原 finite burn/profile 误差仍存在。附纯算术脚本与包括 within-chain/shell 的名义输出。没有选择指数拟合或增加物理预算。

三关真实核心缺口仍在：actual low-pass hidden source 上界；B 与 A 真实条件传播的签名不等式；原独立实际 T_F 幂律和 J²/Jp 同族系数。以上是严格三线共用的物理连接，不降低验收。