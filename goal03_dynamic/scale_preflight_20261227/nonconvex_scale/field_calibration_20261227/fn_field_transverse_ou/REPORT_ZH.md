# 冻结 B/A transverse 五帧有界见证：Gaussian OU 有限 lag 精确参考反例与实际转移边界

范围：沿用父报告 ACTUAL_TRANSVERSE_CAMERA_SHORT_TIME_ZH.md 冻结的完整 5 帧 Fourier menu、gain、detector 独立噪声与工程时间。R5 mean-field matched m=2.9078145815721927、g=√(3/(2500×5)) 的数学 Gaussian 参考，不替换实际被动 Gibbs / 实际 active 模型，不修改相机/见证，不采新样本，不开启确认集。这里的 weakness 是原二次驱动幅度 ε（g 已包含实际工程量级）；线性响应不是 ε=1 finite drive。

## 1. Exact OU characteristic insertion formula

真实 Fourier 模式以 X_{−k}=conj X_k，Gaussian covariance Eν X_p X_q=1_{p+q=0}/a_p，a_p=K_p+m，K_p=9|p|²。某五帧 character 的 Z=Σ_{j,k}p_k(j)X_k(t_j)，p_{+k}=(γ_re−iγ_im)/(2S_k)，p_{−k}=conj p_k。V=Σ_{i,j,k}p_k(i)p_{−k}(j)e^{−a_k|t_i−t_j|}/a_k，独立 detector multiplier A=exp(−V/2−Σ_j γ_jᵀΓγ_j/2)。

定义 F_k(s)=Σ_{t_j≥s}p_k(j)e^{−a_k(t_j−s)}，C_p(s)=Σ_j p_{−p}(j)e^{−a_p|t_j−s|}/a_p。二次驱动 β_k=gΣ_{p+q=k}(K_p+K_q−K_k)X_p X_q/2。全部目标字符仅含原六个 ±camera modes；Gaussian Wick identity Eν[X_p X_q e^{iZ}]=(1_{p+q=0}/a_p−C_p C_q)e^{-V/2}，p+q=k≠0 eliminates the diagonal. 于是 Gaussian stationary weak derivative **including the perturbed stationary initial state** is

∂ε E e^{iZ_det}|0 = −ig A∫_{−∞}^{4h} Σ_{k,p+q=k} c(p,q)F_k(s)C_p(s)C_q(s)ds.

Uniform H counterfield acts only zero mode, invisible in this diagonal Gaussian insertion. Hidden mode terms vanish here by exact covariance selection, **not in interacting model**. s<0 integral is F_k(0)C_p(0)C_q(0)/(a_k+a_p+a_q), capturing stationary preparation rather than imposing even Gaussian initial law at t=0. Each internal interval splits C into past/future sums, integrating exp[(a_k±a_p±a_q)t] analytically by expm1/rate. Reversal compares original and reverse time-index γ, preserving complex signs. Frozen menu normalization/attenuation unchanged. Independent adaptive quadrature verifies each finite time integral at h=.004. Output uses binary numerical quadrature/exp, NOT formally directed interval; only reference diagnostic.

## 2. Negative: true temporal phase attenuation, already in reference

| endpoint | ∂εΔE at h=1e−7 / h | h=.0001 | h=.001 | h=.004 |
|---|---:|---:|---:|---:|
|B0|+.490494|+3.43295e−5|+1.48010e−5|+3.96778e−9|
|B1|+.526298|+2.88686e−5|+1.58997e−6|+2.18067e−12|
|B2|−.934573|−2.92479e−5|−2.06005e−8|−1.42985e−17|
|A0/A2|exact zero|exact zero|exact zero|exact zero|

The actual frozen ℓ in standardized coordinates is 4.31–4.72 (phase frequencies in physical coordinates differ); large cumulative phase between five dense frames rapidly damps the bounded witness even without interacting corrections. The static slopes align nominal old real-field signs, but the ordinary linear-in-h approximation overestimates h=.004 by factors ≥~5e5 on B0 and ≥1e9 on B1. No defensible transfer can rely on the static sign gap .002–.003. Frozen B0 is the least small **reference diagnostic**, not an outcome-selected new witness or new camera.

## 3. True weak response and residual identity

At even true passive μ, A_p=−L_p, passive P_t invariant/reversible. Let weak stationary density log derivative χ solve A_p χ=δ_μ β, and V_s=β−∇χ be μ-divergence free. Uniform field calibration is a gradient and hence does not contribute to V_s. In derivative of full forward-minus-reverse stationary movie, both stationary density variation and symmetric first-order generator perturbation cancel under reversal; integrating one skew insertion V_s·∇ in one of four gaps gives 2Σ_r∫〈U_r(s), V_s·∇W_r(s)〉_μ ds, for true left/right products with P_t. This formula avoids guessing the actual reverse density score. Equivalently V_s=δ_μ B_ref+Y−∇eχ, where A_p eχ=δ_μY and Y is the strict true-reference residual vector in prior Hodge proof. Even after new Y2 gauge, ||Y||_{L²(μ)}≤.1819134131 and ||Y−∇eχ||≤||Y||; to obtain a strict lower bound at original lag, signed projection of the actual movie current witness is indispensable.

Use Q_t=e^{tL_G} and R=L_p−L_G. Exact right anchored Duhamel is
P_t−Q_t=∫₀ᵗ P_{t−s}R Q_s ds,
P_t−Q_t−∫₀ᵗ Q_{t−s}R Q_s ds
=∫_{s,u≥0,s+u≤t} P_{t−s−u} R Q_u R Q_s ds.
In true stationary L²(μ) the outer P is contractive, avoiding powers of pure OU generator. For char q(x)=exp(iζ·x), Q_s q=A_s exp(i e^{-sΛ}ζ·x), RQ_s q=−i D·e^{-sΛ}ζ Q_s q, D=∇U−Λx. Q_u of a polynomial times char is exact Gaussian moment calculus, preserving exponential damping and polynomial degree (first insertion cubic; second insertion ≤6). This is a viable *operator identity*, not an actual quantitative fee: need Hodge current pairing of all four inserted intervals, true μ transfer of combined signed terms before norm, plus gradients of outer P residual. A stationary energy identity for e=P_t f−Q_t f gives
½d||e||²/dt+||∇e||²=〈e,RQ_t f〉_μ;
therefore gradients integrated in time can be controlled by ||RQ||, but ordinary triangle/Cauchy raises each source absolute fee, and has no small factor corresponding to the cancellation between ± temporal frequencies.

In particular, direct true-transfer CV=.6736309456 times L²ν centered reference integrand standard deviation cannot be assumed relative-small just because its signed mean is ~1e−9. Likewise outer actual current Hodge uncertainty does not inherit Gaussian total path attenuation; actual drift perturbations can carry hidden modes and change score. No actual numerical remainder <4e−9 derived. This specifically disproves using the static linear extrapolation or generic Taylor norm to certify the frozen gap; it is not a theorem that actual finite-gap coefficient is zero. Further source-only work would need signed low-mode conditional characteristic integrals with explicit relative (not absolute) attenuation control, or a separately authorized witness frozen for finite h. No alternate witness was chosen here.

Artifacts: gaussian_five_weak.py, GAUSSIAN_FIVE_WEAK.json; exact original transverse menu is a dependency, hash included. Gate D NOT PASS.
