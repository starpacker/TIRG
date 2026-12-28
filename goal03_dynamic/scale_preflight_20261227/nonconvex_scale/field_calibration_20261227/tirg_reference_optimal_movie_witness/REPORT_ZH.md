# 原五帧 reference 最优 time-odd witness：精确噪声 Gram、gradient nuisance 与 KL 下界

目标固定原帧距 h=.004，使用完整五帧中每个 lag 的所有平移窗口（不是另加帧）。正质量 Gaussian OU passive reference，独立圆复 Gaussian detector，ν_b=.00043839161449976796、ν_c=.0002236587457687685。先前 exact JJ/Jλ/Jε coefficient 4-vector and Euclidean rank; here noise-aware optimal linear witness lower. No physical simulations.

## 1. Exact variance / covariance including overlapping frames

Let S_b(i),S_c(i)=measured power, indices0..4. Define O_{ij}=S_b(i)S_c(j)−S_c(i)S_b(j), W_k=average_{i=0..4−k} O_{i,i+k} (k=1..4). W_k pointwise odd under reversing entire original movie; stationarity E W_k=one pair lag response. 
At weak J=0 independent distinct OU modes, μ_a=1/q_a+ν_a, M_a(i,j)=E[S_a(i)S_a(j)]=μ_a²+|Cov(Y_a(i),Y_a(j))|². For i=j covariance μ_a; for distinct detector frames = e^{−q_a h |i−j|}/q_a. Exact
 E[O_{ij}O_{kl}]=M_b(i,k)M_c(j,l)+M_c(i,k)M_b(j,l)−M_b(i,l)M_c(j,k)−M_c(i,l)M_b(j,k).
Average all pair indices to get full 4×4 G (overlap exactly retained, no independent pair assumption). Rational exponent enclosures from audited low-triad kernel; exact leading principal minors >0.

## 2. Exact nuisance-projected information lower

Prior A,B,C coefficient vectors JJ,Jλ,Jε. With physical chart fixed arbitrary finite t,s, response J² V where V=A+tB+sC. For forward/reverse mix d, E dW=F, H=E d²≥F^T G^-1 F. Because I≥2H, continuity of covariance at zero and true weak coefficient yield liminf I/J⁴≥2 min_{t,s} V^T G_0^-1 V.
For nuisance columns N=(B) or (B,C), min is Schur complement. Exact interval scheme uses adj(G), M_{ij}=v_i^T adj(G) v_j for columns [N,A]; optimum =det M/[det M_N det G]. All rational interval arithmetic, positive denominators verified, lower rounded downward to 10^-25. This avoids unstable optimizations/near-zero subtraction. Source verify.py and LEDGER.json record all exact lower bounds.

| anchor | retained R | λ nuisance only: weak KL/J⁴ bound | λ+local cubic nuisance |
|---|---:|---:|---:|
| m=2.974 | 3 | >1.59095e−6 | no positive rank bound |
| m=2.974 | 4 | >1.82993e−6 | >1.92779e−11 |
| matched m=2.9078145815721927 | 3 | >1.60025e−6 | no positive rank bound |
| matched |4| >1.84048e−6 | >1.91963e−11 |

These are actual Gaussian-reference observed information lower coefficients after arbitrary fixed λ/local-cubic response compensation, not the complete KL (other witnesses may be stronger) and NOT original u1 active population KL. The two-gradient residual is very small even in ideal reference, so generic noisy moment sampling to resolve cancellation may be wasteful; the exact algebra is genuinely more informative than noisy finite pair estimates. The optimal linear combination is a diagnostic in reference only, not an actual selected new experimental witness or changed gate. Must pre-register any new physical test and obtain needed authorization.

Previously coarse Euclidean Gram trace bound was ~1.36e−8/3.46e−14; using actual correlated all-window Gram strengthens by two to three orders. No proof that relative p/J critical exponent is nonzero; finite-R weak positive reference floor is not a Gate D falsification for actual asymptotic flow. No new physical integration.
