# 真主动 low conditional score 的被动 Stein 运输恒等式：消除 R* 中显式 V 力协方差

承接真实 parity mixture ρ_s、ψ normalized V=R³、真实 safe high H 的被动条件 ν_x=μ(H|L=x)。实际条件 ρ_x=ρ_s(H|L=x)，G=∇_ψ log(ρ_s/μ)。物理低位 F_i=∂_{x_i} U，ν_x 具有 Hess U_H≥c。原 active half-density mixed Q bubble 边界抵消后的 residual R_f*=Q_s[2D_eng∇d·∇f−L_s P_s(df)]；其中 Q_s L_s P_s(df) 明显含低条件 force fluctuation。此处用已经允许的被动 high Poisson 作为严格 Stein transport，不把真实主动条件等同于 Gibbs，且不要求实际 Q gap。

## 1. 真实条件协方差的精确转移

定义物理 normalized reversible high generator L^ν_H=V^-1Δ_H−∇_H U·∇_H，解
   −L^ν_H Φ_i=F_i−E_ν F_i,  E_ν Φ_i=0,
记 W_i=∇_H Φ_i。由 safe gap 存在唯一 H¹ν 解；在有限 R、quartic conditional Gibbs 和 polynomial F 下可通过局部 elliptic regularity/cutoff 处理；以下所有主动加权项有限是使用公式的精确域要求，若无证明保留为费用。可在紧支撑下先做弱恒等式并验证边界极限，不能自动从 L²ν 转移到 L²ρ。

令 g 任意 smooth reachable test。实际 ρ=hν，∇_H log h=G_H。从被动 Poisson 对 h g 分部积分（或由 ∇ρ=ρ(∇logν+G)）：
 E_ρ[(F_i−E_ν F_i) g]
   = V^-1 E_ρ[W_i·∇_H g + g W_i·G_H].
取 g=1 消除实际 vs 被动 conditional mean，得严格
 **V Cov_ρ(F_i,g)= E_ρ[W_i·∇_H g]+Cov_ρ(g,W_i·G_H).**
这两个项都在真正主动条件律下。无 h lower、无 passive→active L² 比较、无近似独立。若实际 G=0 恢复准确被动 thermodynamic HS transport。若 g 为纯低变量，两项严格 0。

## 2. 精确 active conditional derivative，真实协变量 G 的投影

s_{L,i}^cond=∂_i logρ_x=−V(F_i−E_ρF_i)+(G_i−E_ρG_i).
定义 Δ_i=G_i−W_i·G_H，真正主动偏离方向。则
 Cov_ρ(g,s_i^cond)=−E_ρ W_i·∇_H g + Cov_ρ(g,Δ_i).
因此对 q(x)=P_s g，
 **∂_i q=E_ρ[∂_i g−W_i·∇_H g]+Cov_ρ(g,Δ_i).**
相对于 G=0 的真正被动 transported derivative，实体 active defect 不是全低 conditional force（巨大 V），而是 projected high/low parity gradient Δ。注意 W_i 是被动 Poisson transport，不是瞬间 Hess^-1 U_Hi；不得替换。

取 g=df，适用于 R*_f 的 q=P_s(df)。由上式 q 的低导数拆成两个实际 reaches。对任意高 centered test r=Q_s r，真实 L_s=D_eng Δ + D_eng∇logρ_s·∇（ψ normalization），
 〈r,Q_s L_s q〉_{ρ_s}=D_eng E_{ρ_s}[ r Σ ∂_i q·s_i^cond]
   = **−D_eng E_{ρ_s}[∇_H r·Σ_i W_i ∂_i q]+D_eng E_{ρ_s}[r Σ_i Δ_i ∂_i q].**
因此
 〈r,R_f*〉=2D_eng〈r,∇d·∇f〉
             +D_eng E[∇_H r·W_{∇q}]
             −D_eng E[r Δ·∇q].
对 full/conditional filter reachable r 的这些 norm 或 signed overlap 真正定价，不需要以 V||F fluctuation|| 直接付款。可选择不分拆前两项以保留 signed cross。

## 3. 可证明的下一层和真实限制

对任意低向量 v，W_v=Σv_i W_i；若 v只依赖 low，Poisson 在每个实际 low x 仍成立。被动 safe gap给
 ||W_v||²_{ν_x}≤ V/c · Var_ν(F_v)
             ≤ c^-2 E_ν||∇_H F_v||².
真 physical quartic ∇_H F_v=(ũ/2)P_H(ψ² E_v)，E_v=Σ v_i e_i。前期薄壳 physical Witten/Schatten 提供更定向的 ν bound；但这里的 W 真正被 ρ_x 采样，故不得直接代此 ν 范数。可以用对 W_v 的 pointwise semigroup derivative/strong convex transport、实际 G_H weighted energy 与截断证明 ‖W_v‖_{ρ_x}，或对 r 的 HS 共轭 form 保留符号。若低 q 只涉及有限 camera 而其 conditional derivative 会传播到所有 retained low modes，v 的 support 也必须由实际 reachable theorem 说明；不能预设有限。

这个恒等式没有独立证明 Δ 缩放、W 实际 weighted 范数、真实 high Q gap、整体 Jp 主导；尤其低 dVa/Vs 及 full P/Q feedback 仍在。它确实把实际主动 low conditional force residual 的 V 显式大因子改写为被动 transport + 真 parity defect，允许上一份 weak Q 结果直接对实际达到方向收费。未新增物理积分、不更改协议、Gate D 未通过。

### 有限 R 域补充（避免把 ν 均值当 ρ 积分）

对每个固定 x，强凸 conditional potential 有唯一最小点 y_*(x)，||y_*||≤c^-1||∇_H U(x,0)||≤C_R(1+||x||³)。同步 derivative flow 的 operator norm≤e^-ct；Itô to ||Y_t−y_*||² 给
 E_y||Y_t−y_*||² ≤ e^-2ct||y−y_*||²+N_H/(Vc).
F_i 高导数为至多二次多项式，故
 ||W_i(x,y)|| ≤ ∫_0∞ e^-ct E_y||∇_H F_i(x,Y_t)||dt
               ≤ C_R(1+||x||^6+||y||²).
由 actual finite-R quartic tails 和已建立 polynomial stationary log-score，真实 ρ 中上述 W_i、G、polynomial tests 的乘积可积，cutoff 边界项趋零。此处常数 C_R 未声称 uniform；对于 full semigroup reached test，其实际 derivative/tail domain 依旧需要校验。域证明只使有限盒恒等式可合法使用，不提供临界价格。
