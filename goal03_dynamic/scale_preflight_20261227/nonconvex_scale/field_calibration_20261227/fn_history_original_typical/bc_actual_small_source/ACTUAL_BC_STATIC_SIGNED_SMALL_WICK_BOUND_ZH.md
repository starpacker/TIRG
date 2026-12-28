# 原 M1 b,c 实际静态有号源的小型精确 Wick 证书
2026-12-28。用户目标原 h=.004 的 Jp 上界。本项严格付款 actual initial slope M_bc=½ F_bc'(0)，仅使用已有原 R3 steady density certificate。**不证明固定 h 全传播或 sign；不新增物理积分。** 
原 source archived commit ca938c0baba9064417839cfa5b2343be4fcce053: goal03_dynamic/hodge_force/check.py, density_history_filter/moments.py, density_prefix/tail.py, density_mark_center/mass_checked.json. 原参考 Gaussian with centered Fourier X (zero shift .824), q_i=K_i+2.974, S_i^γ=1/q_i; original true ||dρ/dγ−1||₂≤σ=.4251917227372341 inherited (mass_checked sigma2=.1807880010842570). This is same actual density and reference used by the checked original history filter; no Gaussian stationary replacement.

## 1. True stationary cancellation 
Use f_b=S_b−1/q_b,f_c=S_c−1/q_c (reference centers; true stationary E Lf=0 makes centering irrelevant for arrow). Set actual D_i=(L+q_i)X_i, A_i=Re(bar X_i D_i); original residual nonzero charge Wick polynomial coefficients from hodge_force: linear e1=2.974−1−(mean²+trace)/2; quadratic .01(K_p+K_q−K_i)−mean/2, cubic −1/6. Then Lf_i=−2q_i f_i+2A_i (Itô diffusion constant cancels reference q S).
Γ(f_b,f_c)=0, so E L(f_b f_c)=0:
 (q_b+q_c) E f_b f_c=E f_b A_c+E f_c A_b.
Therefore exact stationary M_bc equals mean of signed polynomial
 **Q=2(q_b f_b A_c−q_c f_c A_b)/(q_b+q_c)**.
This eliminates the large kinetic covariance, with no loss of sign by bounding the two pieces separately. The previous Cauchy bound derived by another agent from original certified fourth moments was |M_bc|≤.147948340338 (coarse).

## 2. Exact signed Wick price and true symmetry
Using exact rational coefficients and orthogonal complex Wick product (pair X_p X_-p cov1/q_p, multiplicity factorial), Q contains only 3854 distinct words. Gaussian mean EXACT0, ||Q||_{2,γ}≤.0015508885290327749162. Therefore true |M|≤σ||Q||₂≤.000659424965433. Independent agent implementation matched all ranks/exact mean, >225× tightening vs coarse bound. No large graph.
Further actual stationary uniqueness/cubic symmetry lets average Q over all 48 signed permutation rotations of original sphere. γ invariant too; E_actual Qavg=E_actual Q, and variance decreases. Exact 45141 words for average, γ mean0, ||Qavg||₂≤.0004604258670555603206, giving **|M_bc|≤.000195769267607**, |h F'(0)|≤.000001566154141.
Finally, add actual stationary controls Lψ_j, 13 fixed low-degree polynomials (orbit-averaged powers, zero-mode, two triads, pair powers, resonance). E_actual Lψ_j=0 exactly. Solve small covariance Gram numerically solely to propose coefficients, impose sum a_j Eγ Lψ_j=0 exactly rational, recompute full variance with Fractions. Exact selected variance≤1.562970224607261e−7, gives 
 **|M_bc|≤.000168097073937, |h F′(0)|≤.000001344776592.**
~880× tighter than old Hölder preflight. All computation small polynomial algebra (13 control tests only), no 7959-degree graph, density reintegration or new trajectories. Code actual_bc_combined_wick.py and selected_stationary_controls.py; JSON exact coefficient ledger and bound. Coefficients are certificate control variates, not physical tuning, no held-out data used.

## 3. Remaining real obstacle
Even this improved actual R3 interval includes zero and first-lag bound ~1.34e−6 is still hundreds of times larger than raw short-time curvature magnitude h²×.000223≈3.56e−9. It is a real finite-box upper on initial derivative, not full fixed h signed memory, not critical exponent. For R≥4, hidden triad (b+c) present and reference/density certificate changed; no transfer of R3 σ. The actual one-arm finite h parity transport bound preserves both pure zeros, and Mori memory exact formula isolates signed propagation. Need actual projected asymmetry/current scales and finite-gap signed fee; changing h or ignoring source terms would not solve original Gate D. 
