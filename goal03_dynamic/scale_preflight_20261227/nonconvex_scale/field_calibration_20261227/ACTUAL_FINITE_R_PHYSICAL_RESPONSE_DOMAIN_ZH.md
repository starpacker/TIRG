# 支付真实有限 R 质量/场 stationary response 的存在性与 energy domain
本页补上一阶段 actual active physical response Gram 的前提。真实有限 Galerkin R，固定原 u>0、active quadratic g、UV projector；数学上仅在已有实际 r,H 附近对质量/field 作有限 Fourier profile 的小参数扰动 b_t=b+tF，F=∇U 为至多线性/常量（局部质量二次 potential 或 conjugate field linearly coupled），不进行任何物理新采集。目标是证明实际 score response 不是形式上可微的假设；常数全部可依赖 R。

## 1. 同一 quartic transport 尾项与参数连续性
真实 L_t 的 quartic leading drift、active degree2 drift 与 u,g 不变。此前严格 Kato tail sandwich 的 χ3,χ2 解由 U4 和 active degree2 决定，质量/field lower-order 扰动不改 χ3、χ2。对 compact 小 t 区间，quadratic/linear potential U_t 的系数 uniform bounded；tail barrier 计算余项 C0 ||X||³、外域径向 sign margin 与 cutoff 都可统一（固定 R）。真实 stationary 密度在 compact 上的 upper/lower 也可统一：径向 coercivity Lyapunov 给 stationary tightness、任意参数趋 t0 的弱极限满足 L_t0 invariance，真实 uniformly elliptic stationary law unique；local elliptic Harnack/regularity（系数在 compact uniform）与某球 probability mass 下端给正 min/max 及局部密度收敛。故对 t→0，h_t=ρ_t/ρ→1 locally，且
 0<h_t(X)≤C_R exp[C_R(1+||X||²+||X||)].
原因：quartic cubic terms χ3 与同一 χ2 在 ratio 中抵消，lower quadratic/linear perturb 及 linear tail residual 留下。由真实四次 tail 支付任意固定 moment of h_t、F 及 polynomial tests；尤其 h_t F→F in L²(ρ) by dominated convergence。即便取更粗 exp(O(||X||³)) 也足够。

## 2. 真实参考 ρ 的 finite-R Poincaré coercivity
此前 global Lipschitz remainder theorem 给 logρ=−U+χ3+χ2+W, ∇W bounded，故 X·∇logρ≤−c_R||X||⁴+C_R(1+||X||³)。对 symmetric part S=−A=Δ+∇logρ·∇，取 Lyapunov V=e^(ε||X||²), 则 −S V/V≥1 on sufficiently large outer domain，inner bounded below −C. 任意 compact smooth f，ground-state IBP
 ∫ρ f² (−S V/V)≤∫ρ|∇f|²
（展开平方 |∇f−f∇log V|²）。因 compact ball 上 ρ 有正有限 min/max，local Poincaré 对 f 减球内 weighted mean；外区 Lyapunov inequality 吸收外部平方，得 true finite-R global Poincaré ∃λ_R>0, Varρ f≤λ_R^-1 Eρ|∇f|²。可先截断后 closure；此不声称 R-uniform λ_R。

## 3. Stationary density difference 的 exact 双残差与 strong derivative
令 baseline L=−A+T, δ_ρ=ρ^-1 div ρ(·)。真实 stationarity 直接给
 (A+T)(h_t−1)=−t δ_ρ(h_t F).
t≠0 定义 s_t=(h_t−1)/t，centered since both normalized。L² tail、stationary equation 与 compact cutoff energy argument（h_t²、h_t F polynomial-weighted tails有限，boundary terms →0）给
 ∥∇s_t∥²=〈h_t F,∇s_t〉.
T skew 对 cutoff limit 通过相同尾控制（真实 stationary v polynomial bound 与 ratio tails），于是 ∥∇s_t∥≤∥h_t F∥。不同 t,u 的 equation 相减并测 s_t−s_u：
 **∥∇(s_t−s_u)∥≤∥(h_t−h_u)F∥ →0.**
前节 finite-R Poincaré 同时给 L² Cauchy。故 s_t strong converge in H¹(ρ) 到 centered true s，弱 equation
 (A+T)s=−δ_ρ F,
unique in the established energy class; T on compact tests passes by L² convergence and smooth coefficients. 若 F=∇U, RHS=A U。对任意 polynomial F0 或 L²(ρ) observable,
 [Eρ_t F0−Eρ F0]/t=〈s_t,F0〉→〈s,F0〉.
因此真实质量/场 **density tangent** 与所有这些 response derivatives 存在，且 s=∂ logρ_t 在 t=0 的 usual weakized meaning。可用局部正密度收敛将 log-ratio derivative 也在 local L² 识别为 s；不要求全场 log-likelihood 在 parameter endpoints 具有 uniform high moments。

对多物理参数 directional derivative 同一 argument，线性 F 给线性 tangent，Dirichlet Gram 的 finite-R positivity/response bound 由此获得真实解析基础。若改变 u 或 active g 则 χ3/χ2 本身改变，需要另核 ratio tail；本页仅授权范围内的数学质量/field perturbation。

**未支付** λ_R、ratio constants 或 actual inverse 的三维统一临界归一化；不从 finite-R 正定 response 声称 p_Wilson 非零或实际固定帧距 Gate D。无新采集。
