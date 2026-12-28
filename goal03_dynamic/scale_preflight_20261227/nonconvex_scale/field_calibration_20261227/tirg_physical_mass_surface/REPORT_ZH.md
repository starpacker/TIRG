# 物理尺度 r_R 不能固定：高迹与显式质量/热收缩的部分面积系数

数学-only；与原 H=0 fixed-drive Gate D 严格分离。原独立物理校准协议规定 κ=R/3, u_R=κ, g_R=.02κ^{-1/2}, r_R=κ² r_phys；不能把正质量 r=u=1 的暂时矩界当临界族结果。本项只分析被动实际 conditional kernel 已经分离的 trace 与**一腿 Schwinger–Dyson 显式质量/热收缩部分**（其余 projector missing、weighted divergence、quartic/sextic 和传播均保留）。

对固定 a=b,c，定义 T={αR≤|t|≤R}、B_R sharp cutoff，n_out(a)=# {t∈T:t−a∈B_R}，和

    W_a=Σ_{t∈T,t−a∈B_R} 1/(9|t−a|²+r_R), κ_a=9|a|²+r_R.

假设 r_R/R² 有界，且在 T 的固定厚度邻域中 9|t−a|²+r_R≥c R²（这仅是高模反系数可用条件，不要求低 κ>0）。则 W_0=O(R)。精确高壳 shifted weight 的渐近差：

    W_a−W_0=− π|a| R²/(9R²+r_R)+O(R^−1).

证明：先允许所有 t∈T，t−a 不必 retained 的 smooth positive high denominator；Taylor 一阶关于 t 奇，T 反演对称故和严格为零，Hessian O(R^−4) 乘 O(R³) 项 ⇒ O(R^−1)。再减 outer lost strip，失去点数 π|a|R²+O(R)，每点权重 (9R²+r_R)^−1+O(R^−3)，故上述精确渐近成立。内壳边界无需平滑近似。

联合显式收缩中每 a scalar coefficient （以实际低 Cov(S_b,S_c) 为权）为

    A_a=−n_out(a)+(2r_R−4κ_a)W_a.

其中第一项为高/低 G 迹，2r_R W_a 为一腿 mass 收缩；4κ_a W_a 为 quartic derivative 经真低 power Ward，且该 Ward 以非除法形式 2κ_a Cov(S_a,S_j)=−(u_R/3)Cov(Re Xbar_a C_a,S_j) 成立（u_R>0），不要求 κ_a>0。遗漏 projector cubic、剩余 quartic/sextic 和普通/加权散度差项未包含于 A_a。

故对 Δ=√5−√2，带符号 b−c coefficient

    A_b−A_c=−π Δ R² (9R²+3r_R)/(9R²+r_R)+O(R).

使用 W_b−W_c=πΔR²/(9R²+r_R)+O(R^-1)，而 [−4K_b W_b+4K_c W_c]=O(R)。若 r_R 是固定 O(1)，原 trace 的面积 leading coefficient 保持。若物理 r_R/R²→s，显式部分的 leading 归一化系数为 −πΔ(9+3s)/(9+s)；s=−3 时该部分 leading 面积恰消（仅在 α²>1/3 的安全高模条件）。按现有协议对应 r_phys=−27。这只是**数学条件**，不是从静态校准或时间箭头得到的物理质量，绝不建议为了消迹调参。实际 u_R~R，missing-projector contraction 的差可达同阶，不能将固定 r,u 的 O(R) 估计迁移，也不能宣称剩余边界已取消。

## 确定性格点复算

脚本 weighted_surface.py 使用 α²=2/3、R∈{12,16,24,32}，所有 s∈{−3,−1,0,1} 为数学对照而非新实验；精确 rational A 差及全部值在 WEIGHTED_SURFACE.json。R32（有限尺寸修正明显）：

|s| (A_b−A_c)/R² | leading prediction |
|---:|---:|---:|
|−3|0.36105117|0|
|−1|−1.12362680|−1.93644884|
|0|−1.79743995|−2.58193179|
|1|−2.36470431|−3.09831815|

得到 actual physical scaling 的必要账本，不是选择最优 s 或模型拟合。原封存物理协议没有改变；无新增积分/确认；完整 J² vs Jp 尚未证，Gate D 不通过。
