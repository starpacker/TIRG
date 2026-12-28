# 原 R5 dominant 平面 triad：真实条件高隙分解、加权高 flux 与低均值付费

**状态：实际条件拆分与严格费用上界；仍未认证 stationary score 符号。** 独立于上一包 MASS_SPIN_EXACT，原 triad (-1,-1,0),(0,1,0),(1,0,0) 不改，不加物理样本。原 Gaussian Poisson ψ_G 的 actual residual R=Aμψ_G−G，在 uniform weak calibration 下 degree1 线性零模完全消去；以下 R 仅保留 degree3/5。

## 1. 实际 conditional center，而非 Gaussian Wick 假定

令 I_K 是 K_p≤Kcut 的低模观测，H 其余对称高模。实际 μ(y_H|I) 的 Hess≥η_H=min_{K>Kcut}(K+r)，所以
|Eμ[eχ(R−E[R|I])]|≤||∇eχ||₂ ||R||₂ /sqrt(η_H)≤||Y||₂ ||R||₂/sqrt(η_H),
Y 是之前 exact Hodge source，eχ=χ−χ_G。这里真条件中心，不将 Gaussian 正规序当作真实条件零均值。

为严格支付低均值，逐 residual Wick 词 t, coefficient c_t，低词 Rlow 是所有腿均≤cut。每个含高腿词取 high-only F_{l,t−l}=c_t m_l/(Σ_{j∈H}m_j λ_j)。δν F=R−Rlow exact。D=∇U−λX，
R=Rlow+δμF−D·F，故 **Eμ[R|I]=Rlow−Eμ[D·F|I]**。
对任何实际低 test（特别 E[χ_cal|I]），高散度消失。D·F 的 degree1 X0 可从与 χ_cal 配对中去掉，因为 Eχ_cal X0=0；不能把其他低均值忽略。实际 high flux eχ 项≤||Y||₂||F||₂（不使用全 χ norm）；full Gaussian inverse flux 的 signed overlap Y 单列。

## 2. exact residual 展开与 guarded high flux

上游 tested rank3/2+explicit coefficients 用 actual binary u,r 生成，R3 3605 词，R5 689551 词。HIGH_FLUX_RAW.json 的 Gaussian variance 与上游 mixed rank norm 逐 degree一致：
degree3 [2.0864182976e−7,2.0864184228e−7]；
degree5 [2.4773870320e−7,2.4773871807e−7]。
对 high flux norm，∥F∥²ν=Σ c_t² mass(t)/Σ_H m_l λ_l。低 variance ratio 使用 guarded numerator upper / denominator lower。Kcut18 已有约50.256% residual variance 全部低腿；Kcut45 69.309%，Kcut126 90.850%。不能认为整个 residual 仅高速尾。

对 full Gaussian inverse ψ_R=A_G^-1 R，exact guarded signed coefficientwise overlap：
Eν[Y·∇ψ_R] = −5.57241377435e−6，guard 1.4881e−11；
degree3 −5.63656270389e−6，degree5 +6.41499295362e−8。
Y 每项由 exact full Hodge coefficient 和 D Wick3 contraction 重建，guard 同时包含 signed cancellation 内部正 abs mass。**Gaussian signed 结果尚未 transfer 到实际 μ。**

## 3. 实际 D·F 的严格 contraction 价格

以 F degree n 的 ordered symmetric tensor f_l，noise covariance s。D cubic=(u/6)Σ :XXX:_l。j 个 cross contractions 后 residual degree d=n+3−2j，系数 [(n choose j)(3 choose j)j!]。中性 charge 使 l 由 F 腿和确定；对 contraction 的 j 个变量作 Cauchy，Σs=S，余下 D charge convolution C_{3−j}≤Cmax（C0=1,C1≤1/m,C2≤Σs²,C3≤SΣs²）。因此对应 Gaussian variance≤
(d!/n!) [(n choose j)(3 choose j)j!]^2 (u/6)^2 S^j Cmax_{3−j} ||F_n||²ν。
D linear 的 no-cross/one-cross 方差界分别 (n+1)ℓ² s_highmax ||F_n||²ν、nℓ²S ||F_n||²ν。按 degree 同阶 triangle，已证 actual μ/ν Dp+vector HC transfer。所有 degree1 linear term 从 χ_cal 配对价中删去（实际校准，不是 Gaussian）。

TRANSFER_BOUNDS.json 扫描 cutoff 0/9/18/36/45/72/90/126（数学 proof budget，不挑物理样本）。
- cut0: Rlow=0，actual ||F||≤.000200740，eχ flux fee≤5.4984e−5，但 actual ||D·F||nonlinear≤.003490033，low conditional pair fee≤.001859037。
- cut18: η≥25.0184，actual high eχ flux fee≤3.78517e−5，low conditional pair fee≤.00214086。
- cut45: η≥52.0184，高 fee≤2.40359e−5，low mean fee≤.00176339。
- cut126: η≥142.0184，高 fee≤1.02864e−5，低 mean fee≤.00136701。
这些 low fees 是 actual upper（||χ_cal||₂≤.532670191 乘 Rlow/D·F），远高于 dominant triad 约5e−5 Gaussian score。即使 actual mean Gaussian scalar trial 稍后能严格排零，绝对条件均值预算仍不闭合。高 gap 费用缩小，低 sector 泄漏为决定瓶颈。未证明 actual 响应为零。

## 4. zero-only conditional 的 signed 结构复核

cut0 将所有 nonzero Fourier modes 积掉。CONDITIONAL_GAUSSIAN.json：精确 Gaussian conditional D·F = +.000208664931 :x: +.000101092253 :x³:；5/7阶为0（guard 逐系数约2.1e−10/1.1e−10/1e−18）。证明按 F 词高腿 h，D 剩下 3−h 零腿，高 Wick 必成对；乘低 Hermite 的 exact finite contraction。线性实际校准消去，但 cubic 不可消。**真实 μ_x 条件均值不等于此 Gaussian polynomial**，其未知差异由第3节粗 actual D·F bound 支付。低阶 signed conditional 仍需新的实际条件 Poisson/有号 transfer，不能假定真实 zero center。

复现：python export.py；g++ -O3 -std=c++17 high_flux.cpp -o high_flux；./high_flux > HIGH_FLUX_RAW.json；python transfer_bounds.py；g++ -O3 -std=c++17 high_flux_conditional.cpp -o high_flux_conditional；./high_flux_conditional > CONDITIONAL_GAUSSIAN.json。所有操作是 deterministic algebra，无新物理。
