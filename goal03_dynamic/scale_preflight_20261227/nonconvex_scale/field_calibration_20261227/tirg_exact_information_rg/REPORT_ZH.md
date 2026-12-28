# Exact thermodynamic-information RG：在真实非 Gaussian 电影 law 上的有号信息流恒等式

数学-only；原 fixed physical M1 movie forward/reverse actual density P±（可取全部保留 field 的有限个时间帧，或更多固定 discretization，带原 detector），不改变实验或用 Gaussian dynamics 替代真实 law。取任意严格正、time-reversal-invariant Gaussian **comparison reference** γ_C（协方差 C），w±=dP±/dγ_C，actual w± 可完全非 Gaussian。下面 Gaussian 只作 exact conditional subspace decomposition，因此没有从 Gaussian 假设实际动态或 RG universality。

## 1. Gaussian covariance splitting 实现严格 information coarse graining

选 covariance path C_H(t) increasing PSD，C_L(t)=C−C_H(t) positive（端点可 semidefinite by limit），与 time reversal commute。参考 split X=Z_L+Z_H independently γ_{C_L},γ_{C_H}，把真实概率 w±(X) 作为 tilt。观察 Z_L 的真实 forward/reverse likelihood relative γ_{C_L}:

    w±_t(z)=E_{γ_{C_H(t)}} w±(z+Z_H).

这不是实际 model 改参，而是 exact Gaussian conditional expectation of its likelihood；若 C_H 只作用 unseen eigenmodes/time directions，端点保留 observed linear coordinates，便是原观测的 marginalization。原 independent Gaussian detector 可作为额外 Gaussian component 加入 X 后 white/linear projection，选择 observed subspace to retain exactly。所有 reference transformations保留 reversal。Interior smoothing solves heat flow with Q(t)=dC_H/dt≥0:

    ∂_t w±_t=(1/2) Q:∇² w±_t.

Define m_t=(w+_t+w−_t)/2, d_t=(w+_t−w−_t)/(2m_t)，密度相对于 moving γ_L（即 actual mixture density γ_L m_t）。Exact extensive signed variable equation:

    ∂_t d_t=(1/2) Q:∇²d_t + (Q∇log m_t)·∇d_t.

No Gaussian fitting of d, no Markov approximation to physical low dynamics.

## 2. Exact monotone thermodynamic information flow and directional Fisher matrix

For any smooth convex Ψ (use regularization/data processing limits if necessary), let I_Ψ(t)=∫γ_{C_L(t)} m_t Ψ(d_t). Since ∂γ_L=−(1/2)Q:∇²γ_L, exact integration by parts cancels heat evolution of base/mass:

    dI_Ψ/dt = −(1/2) E_{γ_L m_t}[ Ψ″(d_t) (∇d_t)^T Q ∇d_t ].

For reversal KL I=D(P+||P−)=2E_m[d atanh d], Ψ=2d atanh d, Ψ″=4/(1−d²)². Therefore

    dI/dt = − Tr(Q 𝒢_t),
    𝒢_t = 2 E_{γ_L m_t}[ (∇d_t)(∇d_t)^T /(1−d_t²)² ]  PSD.

This is a true information RG identity on actual likelihood under covariance coarse graining: information loss equals a directional posterior Fisher matrix along removed covariance. It is not merely data processing bound and not a path-action Gaussian approximation. For rigor first use finite-dimensional, C_L,C_H strictly interior and truncated smooth positive w, bounded Ψ″; extend by monotone/entropy dissipation approximation where finite actual KL and derivatives justified. At singular endpoints use exact conditional expectation limit. Do not assert unproved finite entropy production if not in model domain.

Different actual camera masks A/B (same K shells, different charges) correspond to different retained subspaces. Their information difference can be expressed as difference of integrated directional losses along two matched covariance paths. Common observed pair marginal identity remains. Direction PSD guarantees each coarse graining loses info, not that one orientation must lose more; actual 𝒢_t comparison essential.

## 3. Weak even camera sources J² and Jp flow through same actual passive posterior, not different Gaussian proxies

At true passive parameter base w0 for common reference (w0 not Gaussian constant in general), even sector leading half-density antisym coefficients B_JJ,B_Jp from exact bilinear score theorem. Under any fixed Gaussian split the corresponding normalized observed source

    B_{i,t} = E_0[B_{i,0}(X) | Z_L] = heat_t(w0 B_{i,0})/heat_t(w0).

This is conditional expectation under actual nonGaussian passive law lifted to Gaussian decomposition. It solves same weighted heat-ratio equation with m_t^0=heat_t(w0), linear in source. Define N_i(t)=E_{γ_L m0_t} B_{i,t}². Exact

    N_i′(t) = −E_{γ_L m0_t}[ (∇B_{i,t})^T Q ∇B_{i,t} ] ≡ −𝒟_i(t).

Thus for both independently defined physical sources nonzero,

    d log(N_JJ/N_Jp)/dt = −𝒟_JJ/N_JJ + 𝒟_Jp/N_Jp.

This is a signed relative-scale criterion, not absolute total energy. Pure J² may be nonzero before camera projection; it is no stronger after physical scaling only if cumulative extra normalized directional loss offsets any different J/p critical power. In contrast, same Markov coarse-graining contraction alone gives no relative suppression. The user’s stronger gate therefore needs actual source-specific posterior gradient energy/dissipation (or a direct signed sufficient bound), not bare high gap, a single compensated static triad, or Gaussian eigenvalue.

## 4. What this does and does not solve

The identity supplies an exact thermodynamic-information renormalization flow and explicit remaining directional comparison for the full actual likelihood; previous true shellwise locality/area-current structure can constrain how source-specific posterior gradients enter removed directions. It does not evaluate 𝒢_t or 𝒟_JJ/𝒟_Jp on the true critical family, does not identify p_R dynamically, and does not turn positive-r Gaussian matched competitor into true critical result. Original fixed R3 IA<IB proof remains and Gate D stronger ratio/exponent unchanged. No new integrations or confirmation.
