# R4/R5 非凸标定盒：ordinary response 非退化的实际低模充分条件
原 R3 强收缩给 ordinary 物理 gradient response SPD，独立共轭场 R4/R5 actual mass 参数 r<0（现有静态诊断 r4≈−.07839,r5≈−1.98159），在 X=0 的 uniform drift derivative −r>0 已排除同一全局收缩证明。不能继续盲做 R4/R5 weighted Bernstein 然后宣称全局 contraction。
本页针对真实有限维稳态 L=−A+T，以原实际物理势 U_H=X_f,U_r=−M_f 为 independent probes；假设已有真实 stationary response domain 和有限 A^-1 energies。不做新参数模拟、不从 A/B KL 比值定义 physical p。

真 stationary score (A+T)s_U=AU，故 s_U=U−(A+T)^−1 T U（均 center）。普通 response C_ij=<U_i,s_{U_j}>，真实 static covariance Σ_ij=<U_i,U_j>。令 Cauchy 的两个真实逆能量矩阵
  K_ij=<A^-1/2 U_i,A^-1/2 U_j>,
  R_ij=<A^-1/2 T U_i,A^-1/2 T U_j>.
其中 T=actual current advection，A=actual symmetric Dirichlet，不能以 OU reference 自动替代。因 B=A^-1/2 T A^-1/2 skew，(I+B)^−1 contraction（energy proof 或已证实际 resolvent），得任意重组 U_v=Σv_iU_i
  |vᵀ(C−Σ)v| ≤ sqrt((vᵀK v)(vᵀR v)).
亦有更粗 K≼Σ/λ（λ 真 Poincare gap，不能从 R3 外推给非凸 R4/R5）。若实际独立 thermal/magnetic 归一化后对所有 v
  sqrt((vᵀK v)(vᵀR v)) ≤ (1−ε) vᵀΣv，ε>0，
则 ordinary C_sym≽εΣ strictly positive，physical H denominator >0，普通场补偿 Schur>0。一个更易检查的充分条件 kappa*rho<1，其中 kappa=λ_max(Σ^-1/2 K Σ^-1/2)、rho=λ_max(Σ^-1/2 R Σ^-1/2)，叶阶等权简化仅在实际矩已付时使用。这个条件允许全场 irreversible entropy production 大，只要求 actual physical probe 方向的 inverse time/irreversible coupling 相容。它不是必需条件；失败不能宣称 physical response negative 或 phase transition。
在任意尺度的实际带符号 Poisson 试探 L ψ=O−μO+e，从真实 Dirichlet identity 可独立得
  |∂_η μO + μ(F_η·∇ψ)| ≤ ||F_η||₂ ||A^-1/2 e||₂ ≤ ||F_η||₂ ||e||₂ /sqrt λ。
这里第一式先用 solve Lδ=−e 的能量正性，逆 H^-1 error比全局 λ bound 更合适；必须对真实 stationary μ 付款。仅用旧 unordered finite-step snapshots 的 cross-root 拟合残差是开发诊断，不是该严格上界。
这为原固定驱动临界族的 independent mass/field response 提供可判的物理方向证书：先算 actual Σ,K,R 或真实 generator Poisson residual，再在同一 observable normalization 下估计 p_R 的独立 RG matching。此处没有真实 R4/R5 numbers，不宣称正定、offdiag p≠0、critical指数或 Gate D。
