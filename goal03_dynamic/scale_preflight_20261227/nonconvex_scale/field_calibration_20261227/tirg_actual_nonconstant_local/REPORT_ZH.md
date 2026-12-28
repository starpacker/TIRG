# 真条件 Gibbs 的非常数固定低模式：bounded-u 局域梯度 leading 的 Schwinger–Dyson 证明

数学-only。继承 fn_history_actual_high_compression/PHYSICAL_SCALE_CONDITIONAL_LOCALITY_CRITERION_ZH.md 的 exact extracted mean+gradient tensor。这里不要求真实 connected spatial L1 tightness，而对固定 bounded u>0, |r|=O(R), safe high η≥cR² 的真相互作用条件 Gibbs 在低背景 x=0 证明所有固定外部 charges 的 leading 同一。原物理临界 u_R≈R/3、r_R=O(R²) 不满足 bounded-u，故结论不可直接移植，χ_rem 亦未付。

## 1. 条件 Gibbs 的 uniform Fourier moment bounds

T={αR≤|k|≤R}, x=0 high Gibbs μ_T 为真 even、translation invariant，强凸高 Hessian≥η≥cR²。定义投影 M_a=P_T e_a P_T（bilinear complex Fourier notation；实 sin/cos 等价），
Z_a=∫ e_a y², C_a=∫ e_a y³, O_a=∫ e_a yKy,
Q4_a=〈M_a y,P_T y³〉，Z=Z_0。固定 a,p,q，所有 volume integral 使用原 normalized torus。

实际条件 BL/strong logconcavity：线性 y(s) 的 variance proxy N_T/η=O(R)，固定阶 moments E|y(s)|^{2n}=O(R^n)，不假设 Gaussian。若 a fixed，boundary field b_a=(I−P_T)e_a y 只有平移越出 T 的 O(R²) 模，方差代理 O(R²/η)=O(1)，所有固定 moments O(1)。因此 EZ=O(R)，E||b_a||²=O(1)。对任意 charge k：

    Var(Z_k) ≤ η^-1 E||2P_T(e_k y)||²=O(R^-1).

非零 charge E Z_k=0。C_k 为 odd，gradient 3P_T(e_k y²)，Var C_k=O(1)，且 ||∇C_k||_{L4}^4 ≤81 E∫y^8=O(R⁴)；Poincare 作用 |C_k|² 给
    E|C_k|⁴ ≤ (E|C_k|²)² + (4/η) sqrt(E|C_k|⁴ E||∇C_k||⁴),
故固定低 charges E|C_k|⁴=O(1)。Q4_a 的 gradient =P_T(e_a P_T y³)+3P_T[y² M_a y]（共轭方向按 bilinear convention）；由真实 6/8 阶场矩，E||∇Q4_a||²=O(R³)，Var Q4_a=O(R)。

## 2. Sharp shifting 边界 cubic 实际可控

B_{a,p}=∫ e_p y² b_a，b_a=(I−P_T)e_a y。B odd, E B=0。梯度两部分 (constants omitted here only in bound) 为高投影 e_p y b_a 及 e_a^* (I−P_T)(e_p y²) 的有效边界投影。第一项 E norm²≤E∫|y|²|b_a|²=O(R) 由真实第四矩；第二项只能落在外/内 high shift boundary 的 O(R²) 个 modes，每个相关 quadratic Fourier Z_k 非零 charge，E|Z_k|²≤O(R^-1) 由上节 BL。故 E||∇B||²=O(R)，actual Var B=O(R^-1)。这是 true Gibbs 的边界 composite 定价，不把 sharp cutoff 当 smooth 或空间局域。

## 3. Actual charge-resolved kinetic Ward

真实 high potential gradient G=Ky+r y+(u/6)P_T y³。对合法 scalar F，

    Cov(O_a,F)=E[〈M_a y,∇F〉] − r Cov(Z_a,F) − (u/6) Cov(Q4_a,F).

证明 Gibbs IBP: O_a=〈M_a y,G−ry−uP_T y³/6〉，div(M_a y)=tr M_a 常数在 covariance 中消去。Complex 扩展 bilinear，不改变实证明。

令 F=Z_-a，direct derivative term=2E||M_a y||²=2(EZ−E||b_a||²)。相互作用两 covariance 由 BL：
    |r Cov(Z_a,Z_-a)|=O(|r|/R)=O(1),
    |u Cov(Q4_a,Z_-a)|=O(u)=O(1).
因此对所有 fixed a，

    Cov(O_a,Z_-a)=2EZ+O(1).

对于 neutral a+p+q=0，third cum(O_a,C_p,C_q)=Cov(O_a,C_p C_q) (odd C mean0)。取 F=C_p C_q，direct derivative
    〈M_a y,∇C_p〉=3C_{a+p}−3B_{a,p}.
其与 C_q 的 expectation O(1)，交换 p,q 同。Var(Z_a)=O(R^-1), Var(Q4_a)=O(R), E|C_p C_q|²=O(1)，故

    cum(O_a,C_p,C_q)=O(1+|r|/sqrt(R)+u sqrt(R))=O(sqrt(R)).

若非 neutral charge，相应 cumulants by translation exact 0。此处无 spatial tightness 假设。

## 4. 推出真 extracted mean+gradient 的 leading low tensor

Agent 先前 exact response:
    ∂pq M_a=u Cov(O_a,Z_pq)−u²/18 cum(O_a,C_p,C_q),
    ∂pq N_a=−u/2[Cov(Q_p,Z_aq)+Cov(Q_q,Z_ap)] + u²/36[cum(Q_p,C_a,C_q)+cum(Q_q,C_a,C_p)],
Q_p=−O_p−K_p Z_p。把本文件 charge-resolved Ward 代入：Cov(Z,Z)=O(R^-1), cum(Z,C,C)=O(R^-1/2), K_p fixed。对每组 fixed neutral charges，

    ∂pq(M_a+N_a)=4u EZ+O(sqrt(R)).

由 agent exact radial weighted SD EZ=Σ_T1/K+O(1)，故 extracted response indeed corresponds local scalar quadratic gradient drift

    +2u (Σ_T1/K) P_low x² + O(sqrt(R)) in fixed-low second derivative.

是真相互作用 conditional Gibbs（bounded u）的非微扰结论，strengthens earlier constant m=0 proof。物理 critical rescaling 时 u_R∼R,r_R∼R²，上述 error terms可与 leading 同阶，且 residual high conditional Poisson χ_rem 与 fixed-h memory 仍需完整账本。因此不能从这里推出原真实临界族 Jp 主导。无新物理采样，Gate D 未通过。
