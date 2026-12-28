# 真实 A 相机条件历史增量与有界 copula 费用：不靠 shared conditional gap

固定原三复模五帧、独立 Gaussian detector、h=.004、实际物理动力学及真实 path law；不把 latent 近似成 Gaussian、Markov camera 或 equilibrium。以下是 actual observable probability identities 和 conditional detector regularity，零新物理积分，不证明跨尺度 p_R 或 Gate D。配合 collaborator main/boxes.md、ACTUAL_CAMERA_DIRECTIONAL_COPULA_ZH.md。

## 1. Shared ab 的精确消元及独立 third conditional likelihood

令 S=(Y_a,Y_b) 是两个共有整条 noisy 五帧历史（20实白化维），T=Y_c or Y_d 是 third 整条历史（10实白化维），λ=±1 是等概率正倒标签。M=(P+Q)/2，r=E[λ|S,T]，r_S=E[λ|S]，H_X=E_M r²。无物理替换，exact Hilbert tower:
 **H_X=H_S+H_inc,X,  H_inc=E_M(r−r_S)².**
因为原 ab completely common，H_A−H_B=H_inc,A−H_inc,B. This is one shared pair elimination, not two.

Given actual S=s, let π=(1+r_S)/2 and p_s(t),q_s(t) be real third conditional probability densities under each label, m_s=πp_s+(1−π)q_s. The exact conditional signed density of centered label λ−r_S is
 d_s(t)=2π(1−π)(p_s(t)−q_s(t))=(1−r_S²)(p_s−q_s)/2.
Consequently
 **H_inc=∫ M_S(ds) (1−r_S²)/4 ·(1−r_S²) ·∫ (p_s−q_s)²/m_s dt.**
The two displayed factors are (1−r_S²)²/4, not a denominator. In particular no reciprocal shared density lower or shared rare-event score is needed. When r_S=±1, zero by continuity/direct conditional definition. This is the actual third conditional signed likelihood, not a simulation or extra detector.

## 2. Conditional relative binning and score regularity

After conditioning on actual S=s, the Gaussian noise in T remains independent of (Z_T, λ−r_S). Thus collaborator main/boxes.md theorem applies to residual label (λ−r_S)/2 ∈[−1,1]. No physical conditional latent Poincaré, positivity of effective mass, mixing time, or moments needed. Let h_s=∫ d_s²/m_s, conditional cells T_j of side a in noise-white coordinates, 
 J_j = ∫ M_S(ds) (∫_{T_j}d_s)^2 / ∫_{T_j}m_s,
 H_inc,a=Σ_j J_j.
Pointwise partition identity is conditional posterior projection, so 0≤H_inc−H_inc,a. Applying theorem conditionally and Jensen over shared law (exponent 1−1/k):
 **H_inc−H_inc,a≤ 13·4^(1/k) d_T a² k³ H_inc^(1−1/k).**
At k=1 this is interpreted as the constant bound when h_s>0, zero when identically zero. It remains valid for every shared path including rare or singular latent histories, because detector noise is independent of shared observations. It is a stronger relative estimate of the increment than subtracting total and shared separate binning errors.

Let f_s=d_s/√m_s, e_s(t)=d_s/m_s. Same Hermite differentiation gives ∫||∇_T f_s||²≤8·4^(1/k)d_T k³ h_s^(1−1/k). Universal conditional Gaussian score ∇_T log m_s=−E[N_T|S=s,T] has E[||score||^{2k}|s]≤E||N_T||^{2k}. Using ∇e_s=∇f_s/√m_s−½e_s∇log m_s and |e_s|≤2,
 **E_M ||∇_T(r−r_S)||² ≤ (16 k³+k)4^(1/k)d_T H_inc^(1−1/k).**
This is true conditional *posterior* score regularity, not spectral gap of the field or even of the camera history.

For any retained cells J, omitted energy ≤E[(r−r_S)²1_{T outside union J}] by conditional Jensen. Hence for any target finite power τ=ξ^-N, choose k≍(N+1)logξ and a=(1+logξ)^-2; either H_inc≤τ already or relative binning error O(1/logξ)H_inc. If there exists R_T=ξ^{o(1)} with actual *increment energy tail*
 E[(r−r_S)² 1_{||T||>R_T}]≤τ ξ^{o(1)}
then inside cells only ξ^{o(1)} distinct T bins (dimension10, not30 and no binning of shared histories). To close uniform upper H_inc≤τ ξ^{o(1)}, it suffices to pay **all** retained J_j≤τ ξ^{o(1)}. Stronger relative tail o(H_inc) gives H_inc=(max_j J_j)ξ^{o(1)}. Neither condition needs any high moments of shared S, nor any pointwise lower shared m_S. The price J_j still integrates all S, i.e. conditional directional latent dynamics remains a substantive physical task. This is not a proof of its scale. Even ordinary white all-order moments of T are sufficient but not necessary: only the actual signed increment tail is needed, not all movie probability. A target τ=(J_R p_R)^2 with independent physical normalization can replace ξ^-N if it has finite power lower. Shared H_S must be bounded separately for full A upper.

## 3. Two shared pairs and bounded conditional copula residual

In original cubic geometry ab histories exactly common; b c (A) and b d (B) are the second common pair under x↔y. They cannot be identified with one another's ab. KL two-pair cancellation in root ACTUAL_CAMERA_DIRECTIONAL_COPULA_ZH.md is exact, but H=posterior² is not additive that way because the two conditional expectation projections need not commute.

For a,b,t histories under each true M_X, abbreviate r_ab,r_bt,r_b. Let A0=r_ab−r_b, C0=r_bt−r_b, q=r−r_ab−r_bt+r_b. Orthogonal conditional projection yields exact
 **H_X=H_ab+H_bt−H_b+||q||²−2〈A0,C0〉.**
The last term can differ between cameras despite pair marginals equal; do not drop. If r_ab and r_bt were independent conditionally on b under M then cross zero, not assumed. To treat every A response direction with a bounded residual rather than log-odds:

Define
 r_*=tanh(atanh r_ab+atanh r_bt−atanh r_b),
 ℓ_cop=½(log r_X^+−log r_X^-)
with true conditional density dependence r_X^± given in root report. True r=tanh(atanh r_*+ℓ_cop) by exact likelihood factorization, and
 **w=r−r_*=(1−r_*²)tanhℓ_cop/(1+r_*tanhℓ_cop), |w|≤min(2,|ℓ_cop|).**
Finite R noisy likelihood positive, atanh well-defined almost everywhere. Pointwise tanh subadditivity gives |r_*|≤|r_ab|+|r_bt|+|r_b|, so
 **√H_A≤√H_ab+√H_bt+√H_b+||w||_{M_A}.**
Thus, if both common pair arrows are already ≤(J_R p_R)^2 ξ^{o(1)}, the bounded residual fee E_M w²≤(J_R p_R)^2 ξ^{o(1)} suffices for *all* A posterior response directions, weaker than uniform L² log copula score requirement; copula log tail can saturate in the actual posterior. w is not a conditional fixed-label residual in t, since r_* depends on t. Do not apply the conditional binning bound to w unmodified. Instead section 2 provides an independently valid route controlling the full third incremental arrow, inclusive of common bt contribution. For KL from H, need actual posterior log-weighted tail or original collaborator moment conditions, not automatically guaranteed by this upper.

## 4. Actual generator input, local conditional camera inequality and precise gap in critical bounds

Existing actual finite-drive radial Lyapunov/entropy yields E Z^j=O(R^j) and I(ρ)=O(R⁵), Z=||X||² full field. For true fixed-scale noise variance ν_k and five-frame stationarity, actual ||Z_T,white||^j moment upper ≤C_j (R/ν_min)^(j/2); if only lower low-mode variance from single-coordinate Fisher/IBP S_k≥c R^-5 and noise matched within fixed constants, this gives at best O(R^(3j)). It buys a polynomial noise-radius, not a subpower one as R grows proportionately to the desired cutoff scale. It is a *crude bound*, not evidence true white moments grow that fast. Actual generator low radial drift conditional criterion is given in fn_history_low_mode_moments/ACTUAL_LOW_MODE_RADIAL_DRIFT_MOMENTS_ZH.md; it requires unproved directional hidden response control, not assumed log concavity at nonconvex R. Global radial exponential speed or true finite-R Poincaré does not imply joint low-history conditional concentration.

One actual local estimate is available with no gap: m_s(t)=E[φ(t−Z_T)|S=s] ≤(2π)^(-d_T/2); Jensen for any ||t||≤L gives m_s(t)≥(2π)^(-d_T/2) exp(−L²−M_s), M_s=E||Z_T||²|s. Conditioning on T in the ball, density comparison to uniform ball implies Neumann Poincaré ≤4L² exp(L²+M_s). Under matched SNR E_{M_S}M_s=O(1), hence M_S(M_s>M0)≤C/M0. This is a weak typical shared-event bound only; for H_inc vanishing like finite powers, taking M0 constant leaves fixed exceptional probability, while taking M0 polynomially large makes the local comparison exponentially costly. No uniform global conditional Poincaré follows. Section 2 avoids both this exponential price and any bound on the shared tail, but still needs signed incremental tail plus actual J_j.

Explicit general detector counterexample (not a physical invariant law): let independent shared history S have any law; third latent is 0 with probability1−p, L with probability p=e^(−L²/4), convolved with real standard Gaussian. All fixed latent/observed moments uniformly bounded, second moment bounded; conditioning S changes nothing. For test rising 0→1 linearly across [3L/4−1/L,3L/4+1/L], variance≥c p from the two separated components, Dirichlet ≤C L exp(−9L²/32) (equal leading densities at 3L/4). Hence Poincaré constant≥c exp(L²/32)/L. Even all-order moment normalization and independent Gaussian detector don't yield scale-uniform conditional Poincaré. This does not disprove a special theorem for the real interacting generator. It identifies why using only presently proved moments and detector noise would be invalid.

Conclusion: exact conditional third likelihood + conditional relative binning removes shared density/conditional gap assumptions, and bounded copula residual provides a complementary both-pair upper interface. Actual low-direction physical signed inequalities on all retained third cells and actual incremental tail at critical scale remain unproved. No new integration or confirmation access; Gate D remains open.
