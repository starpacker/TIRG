# R94：实际高模二维可观测相对熵已足够；去掉 R93 的任意小指数损失
2026-12-31。仅解析，0 新物理积分、不改变实际 Galerkin M1、确认集或物理路径。继承 R92 真实 Lyapunov、R93 实际 active clamped high T2/LSI、紧支撑三阶测试及 q-current 界。Gate D NOT PASSED。

## 1. 一致指数尾界：真实总体与真实 clamped 参考（非 Gaussian 替代）
R92 在紧参数窗口 R≥3、|τ|≤.234、|F|≤.15 证明 W=U+shift≥1，W∼1+∫X⁴，且
```
L W≤−.5||∇U||²+C W,
||∇U||²≥c W^(3/2)−C.
```
物理扩散 D=1/V，取固定 0<α<1/4：
```
L exp(α V W)=α V exp(α V W)[L W+α||∇U||²]
 ≤ α V exp(α V W)[−.25||∇U||²+C W].
```
右括号在 W≥M (固定) 时 <−1，内部有统一上界。因此存在与 R 无关的 c,C>0，
```
E_ρ exp(c V W) ≤ C exp(C V).
```
严格稳态积分可用 Φ=e^(αVW) 的有界光滑凹截断 ψ_n(Φ)，0=E L ψ_n≤E ψ_n' LΦ，再由 Fatou/单调截断取极限，得到上界，无需假设先有指数矩。

R93 的固定低立方体 β=.35，高球内补块 H。ν_ℓ 是给定全低背景 ℓ 的实际 active 高参考（不是把实际条件 μ_ℓ 置为 ν_ℓ）。记 U_y=1+||y||₂²，原高径向 Lyapunov 给
```
L_y U_y ≤ −c ||y||₂⁴ + C(1+||ℓ||₄⁴),
D||∇_y U_y||²=4D||y||₂².
```
同样求 L_y exp(α V U_y)，指数上的额外项只有 4α||y||²。对 U_y≥C_α(1+||ℓ||₄²) 括号 ≤−1，在内区按上述凹截断得到
```
E_{ν_ℓ} exp(α V U_y)
 ≤ C(1+||ℓ||₄⁴) exp(C_α V (1+||ℓ||₄²)).
```
此式的常数可大但与 R 和 ℓ 无关。将它对真实 μ_L 低边际求平均，cube L4 一致界及 W∼Q+1 给 ||ℓ||₄²≤C√W；用 Young 将 C_α√W 吸收到 c W/2+固定常数，并将多项式 prefactor 吸收到剩余指数矩。故
```
E_{μ_L ν_ℓ} exp(c' V ||y||₂²) ≤ C' exp(C' V).
```
真实 μ_ℓ 端显然从完整 W 界得到同样形式。两端均有固定大阈值之外 e^(−cV) 的能量二阶矩尾界。注意这仅是**固定大阈值**大偏差型尾界，不声称临界场集中于其实际均值。

## 2. 把整个高条件 KL 换成两个标量的 projected KL
沿用 R93 W_j=Σ_H |Y_k|²/λ_k(q)^j，j=1,2，权在高带固定有界。定义高能量可观测向量 
```
Z_obs=(sqrt(W_1),sqrt(W_2)),
d_ℓ=KL( (Z_obs)#μ_ℓ || (Z_obs)#ν_ℓ ),  ̄d=E_{μ_L} d_ℓ.
```
给定 ℓ，Z_obs 是高 y 的一致 Lipschitz 映射（范数型函数，权只依赖已给定 q）。R93 已用原 actual clamped common metric 证明 ν_ℓ T2 常数 C_H/V，故 pushforward 也有 C/V；数据处理 ̄d≤̄D（完整条件 lag KL）。直接在二维推送密度上选可测最优耦合 (Z,Z')，有
```
E||Z−Z'||² ≤ C ̄d/V.
```
这一步完全不需实际 μ_ℓ 的 T2，也无需全高维分布误差小；有界的二维相对熵可以与完整高场 extensive mismatch 并存。

对每个 W_j=Z_j² 及 W'_j，当两者≤固定大阈值 B 时，|W_j−W'_j|²≤4B|Z_j−Z'_j|²；其余区域的二阶矩由第1节两边 marginal 指数尾统一压到 Ce^(-cV)。交叉项也只需 e.g. W_j≤B 而 W'_j>B 则 W_j²≤B²，互换同理。故
```
||W_j−W'_j||₂ ≤ C sqrt(̄d/V)+C exp(−cV).
```
R93 的三项分解同样成立，clamped variance O(1/V) unchanged：
```
||W_j−E[W_j|q]||₂
 ≤ C V^−1/2 + C sqrt(̄d/V) + M_j,
M_j=||E_{ν_ℓ} W_j−E[E_{ν_ℓ} W_j|q]||₂.
```
指数小项已吸收。与 R93 (★) 相比，既**去掉了任意 ε 的尺度损失，也将整个高维熵降为两个实际高能量可观测量的投影熵**。如果需要 lower certificate，在条件 ℓ 下 scalar 距离 W2²≥(m_μ−m_ν)²+(SD_μ−SD_ν)²（任意耦合 Cauchy），对任意 sqrt W_j：
```
d_ℓ ≥ c V [(E_μ sqrt W_j−E_ν sqrt W_j)²
            +(SD_μ sqrt W_j−SD_ν sqrt W_j)²].
```
这是可以用真实 clamped 条件一、二阶矩下界投影熵的证书，不是凭有限样本估计上界。

## 3. 精确改变 Gate D 的待证明目标
代回 R93 紧支撑 cubic witness、R91 的特定高 qA trial 及 R92 真实 q-current 上界，候选 χ∼R^(2−η)：
```
|J|≤C s^(-5/2)[ V^(-1/2)+sqrt(̄d/V)+M_1+s² M_2 ].     (◇)
```
对 η<1/5，V^-1/2=o(s^5/2)。若真实高 qA 流修正 |J| 在候选序列保持非零常数，则沿相应子序列至少
```
̄d ≥ c V s^5 ∼ c R^(1/2−5η/2),
或 M_1+s²M_2 ≥ c s^(5/2).
```
也就是说即使只看两个高能量观测量，前一分支的 conditional relative entropy 也必须随尺寸多项式增长；它不是完整高场广泛不可逆噪声造成的自动 extensive 宏观结论。反向：若两个高能观测保留的 lag entropy=O(1)，且 clamped 非零低背景印记是 o(s^5/2)，则 J→0，即使完整高场 lag entropy extensive。此前 R26 的 Σ_lag≥(2/C_H)̄D 结合数据处理 ̄D≥̄d 给第一分支总 lag EPR 的正下界。仍非相机 A/B 电影 KL，两种信息量不得混用。

## 4. 为什么低背景项不能仰赖快 gap 自动忽略：明确反例
扩展 R90 静态条件空腔：q=sZ，另有一个非零低模振幅 p=sU（U 与 Z 独立对称非退化、各自有限矩），高 Gaussian 给定整个低 ℓ=(q,p) 的精度 λ_n+(q²+p²)/6，λ_n≥9K²。令实际条件高 law 等同此 clamped 参考，则所有 projected KL=0，clamped 高能条件 variance O(1/V)，同时
```
m_ν(q,p)=A0−(q²+p²)/(6V) Σ λ_n^-2 +O_K((q²+p²)²).
||m_ν(q,p)−E[m_ν(q,p)|q]||₂
 = s² [sqrt(Var U²)/(6V) Σ λ_n^-2]+O_K(s⁴)
 ∼ c_K s²
```
严格系数为正（选 U² 非退化）。其阶大于所需 o(s^(5/2))。这是静态反例，不是假装 actual M1 equilibrium，也不证明 J 本身非零；它证明**即使高模条件参考精确且 gap 固定、低扰动振幅本身趋零，低背景印记仍可能不够小**。结合 R42 的真实低热背景已知不消失，不能简单以 clamped high accuracy 或低背景微小代替 (◇)。
因此 R94 获得真实模型的可检验标量熵/低背景联合界，不过实际 ̄d 及 M_j 渐近性仍未知；无真实 conditional ν 参数响应数据，不以 Gaussian 对照或有限档案点值替代。下一轮聚焦实际 low-current 对 clamped imprint 的有号作用及能否继续缩减证明债务。Gate D 原零场仍未通过。
