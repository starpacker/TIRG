# 实际 b,c 功率路径的 hidden high-force filter：无奇异分母的 causal memory 价格

继承 tirg_neutral_power_innovation/REPORT_ZH.md。实际全场 forward 或 reverse stationary generator L（各自独立）；原两个 clean 连续 power process S_b,S_c 的 observed filtration，后续 noisy discrete power movie由它 readout。这里不拿 clamped high semigroup 代替 full Cartesian dynamics，不假设 observed power Markov。

设 F(X) 是真实 polynomial/合适域的 hidden high source，实际均值中心化。π_t F=E[F(X_t)|ℱ_t^S]，power drift full (B_i(X)=2D+∇S_i·b(X))，observed innovations W_i, diffusion 2√(D S_i). 对合法 Fy：filtering integration by parts / martingale innovation exact

    d(π_t F) = π_t(LF) dt + Σ_i G_i^F(t) dW_i(t),
    G_i^F = [Cov_t(F,B_i)+2D π_t(∇F·∇S_i)] / [2√(D S_i)].

Proof: πF−∫πLF is observed martingale (optional projection of full Ito), quadratic covariation with S-innovations determined using Ito product F S_i and conditional drift; correlation of noise Ξ_F,Ξ_S gives explicit 2D gradient term. Full displayed SDE uses the usual innovations martingale representation on the observed natural filtration. It holds on localized intervals where the Lamperti transform of positive powers (unit covariance) has law equivalent to its Brownian reference by Girsanov; localize inverse S, conditional moments and observed drift energy, extend only where square integrable and representation passes the limit. If an orthogonal observed martingale remainder persists, include it in dm and its quadratic variation as an extra nonnegative term in the energy price below; do not silently set it zero. If F depends solely on unobserved high Fourier modes orthogonal to b,c, ∇F·∇S_i=0 (not assume hidden dynamics independent).

Observation constants 2D and all functions measurable in S cancel in conditional covariance. Hence for this true hidden F

    G_i^F = (2√D)^−1 Cov_t(F, ∇S_i·b/√S_i).

No spurious inverse small power: norm of ∇S_i/√S_i is exactly √2. For actual forward/reverse, b differs and all conditional expectations use the corresponding actual path law; do not mix their filters.

## Fixed frame high source and memory

Any exact algebra high shift (L F=−ηF+R), η>0, yields genuine full-model causal solution

    m_t=π_tF=e^−ηt m_0
         +∫₀ᵗ e^−η(t−s) π_s R ds
         +∫₀ᵗ e^−η(t−s) G^F_s dW_s.

Here R is full physical residual, not replaced by passive OU. For T=4h or h fixed, Ito energy and Young:

    dE m²/dt ≤ −η E m² + η^-1 E(π_t R)² + EΣ_i |G_i^F|²,
    ∫₀ᵀ E m²dt ≤ η^-1 E m_0² + η^-2 ∫₀ᵀ E(π_t R)²dt
                             + η^-1 ∫₀ᵀ EΣ_i|G_i^F|²dt.

True history predictor difference m_t−E[F|S_t] conditional-centered and L² ≤||m_t||₂, so same bound as a sufficient ingredient in neutral power innovations memory cost. At fixed .004 high η~R² the initial static leakage quickly attenuates; **actual known conditional residual and gain** remain. Dynamic high source gain involves actual centered conditional covariance (so unsigned separate norms often overly expensive). Odd/even or field-source Ward may suppress signed combinations of gains; not true merely from stationary marginal moment or clamped reversible shell.

This formalizes how actual high propagation contributes to neutral b,c observed memory and provides a rigorous test target: pay conditional normalized drift covariances and genuine high source residual over full forward and reverse filter. It is not a claim that actual high source decays at η or that conditional gain equals its Gaussian comparator. All earlier real thin-shell conditional/adiabatic theorems remain separate. No new physical acquisitions/confirmation, Gate D not passed.
