# 真 passive 低模 calibration gap：条件质量、边缘 Hessian 与 b,c 原帧距功率传播

实际有限 Fourier Galerkin quartic Gibbs 参考（λ/J gradient line, u>0），保持原 physical K=9|k|²、原 b,c camera。即使 bare r negative，真 passive 结论仍成立；不把被动边缘 stiffness/BL/传播等同 actual fixed nonzero drive。零新积分，不改确认。承接 ACTUAL_BC_COMPENSATED_KERNEL_HIGH_SCHUR_ADDENDUM_ZH.md。

## 1. Actual marginal Hessian and exact matrix calibration gap

Write μ∝exp(−U), U=½〈X,(K+r)X〉+(u/24)∫φ⁴−H X0, Z=||X||², r_eff=r+(u/2)E_μ Z (true passive expectation). Split X=(x_L,y_H) and Ueff(x)=−log∫ exp(−U(x,y))dy. Fixed finite R quartic confinement, differentiate actual conditional integral:
 ∇Ueff=E[∇_L U|L],
 **Hess Ueff=E[H_LL|L]−Cov(∇_L U|L).**
Here H actual quartic Hessian, K+r plus Q=(u/2)P φ² P positive semidefinite quartic block. If high K_H+r≥η_H I, true conditional BL gives
 Hess Ueff≽E[H_LL−H_LH H_HH^-1 H_HL|L]
 ≽ K_L+r I,
 because Q_LL−Q_LH(K_H+r+Q_HH)^-1 Q_HL≽0 by PSD block Schur. More precise lower keeps fraction of quartic:
 Hess Ueff≽K_L+r I+E[η_H/(η_H+||Q_HH||) Q_LL|L].
This follows Q_HH^{1/2}(K_H+r+Q_HH)^-1 Q_HH^{1/2} ≤ ||Q_HH||/(η_H+||Q_HH||) I and PSD Schur with pseudoinverse. Scalar average r_eff or covariance matching does not fix this nonlinear conditional factor. In critical nonconvex r may negative large; no uniform positive marginal Hessian from these lower bounds.

A stronger exact *averaged* relation: m=E X_L, Σ=Cov(X_L)>0, Fisher I_L=E[∇Ueff∇Ueff^T]=E Hess Ueff. Translation symmetry E φ² constant ⇒ E H_LL=K_L+r_eff I. True integration by parts E[∇Ueff(X_L−m)^T]=I. Thus exact actual matrix calibration gap
 **Δ_L=K_L+r_eff I−Σ^-1
 = E Cov(∇_L U|L)+E[(∇Ueff−Σ^-1(X_L−m))(same)^T] ≽0.**
This is not a Gaussian assumption: the comparison Gaussian has same actual covariance/mean. It separates high conditional force variance and true marginal non-Gaussian Fisher defect, both positive. In particular if independently matched actual covariance and r_eff make Δ small, true weighted hidden-force average is small. If zero mode retained, necessarily r_eff≥1/Var(X0)>0 for passive even when bare r<0. μX0 only affects comparison mean m, not this conditional covariance. ξ/L calibration generally fixes a ratio of low covariances, not every Δ entry (e.g. fixed b,c powers), not conditional Hessian or quartic variance; no pointwise stiffness/gap follows from averaged identity.

In original sharp interacting passive, conditional force variance is genuinely positive for a nonzero low mode when hidden uniform coordinate (if omitted) or high pair p,−p is available: cubic derivative includes a term proportional to low coordinate × hidden amplitude². Choose high cosine p with 2p not matching visible pair so no other same coefficient cancels. For low coordinate nonzero, hidden dependence is nonconstant polynomial and true conditional density full support ⇒ variance >0. This is finite-R strict Δ component, not uniform lower/critical exponent.

## 2. Joint b,c passive radial exact gap and even-power weighted condition

Use real cosine/sine q_i=(q_i1,q_i2), S_i=|X_i|²=(q_i1²+q_i2²)/2, i=b,c. b,c independent translation charges, hence joint low marginal radial in each pair (uniform independent phases conditional powers). Let λ_i(S_b,S_c)=∂_{S_i}Ueff=−∂_{S_i}log p(S_b,S_c) in radial Lebesgue density p, and C_i(L)=Tr Cov_H(∇_{q_i}U|L). Actual gradient ∇_{q_i}Ueff=λ_i q_i. Direct conditional Hess trace =2(K_i+r)+(u)E[Z|L] because f_cos²+f_sin²=2. Thus
 **∂_{S_i}(S_i λ_i)=K_i+r_eff+(u/2)(E[Z|L]−EZ)−C_i(L)/2.**
True trace Fisher identity and radial IBP E[S_i λ_i]=1 yield, with P_i=E S_i,
 **E[S_i(λ_i−1/P_i)²]+½ E C_i = δ_i:=K_i+r_eff−1/P_i≥0.**
Hence actual low marginal Fisher deviation to independent matched P_i Gaussian pair is exactly 2Σ E[S_i(λ_i−1/P_i)²]≤2Σ δ_i. Gaussian product LSI gives true marginal KL ≤P_max Σδ_i (conditional Gaussian comparison only). If pure physical calibration happens to make P_iδ_i small this gives total variation/relative Fisher control of actual bounded low tests. But no static mean/ratio guarantees δ_i small; even small Fisher doesn't guarantee all normalized unbounded moments or pointwise Hessian.

Even-power weighting is the important extra. Multiply radial trace identity by S_i^n and integrate by parts in S_i (other mode fixed):
 E[S_i^n(λ_i+S_i∂_i λ_i)] = E[S_i^{n+1} λ_i²]−n E[S_i^n λ_i],
 E[S_i^n λ_i]=n E[S_i^{n−1}], for n≥1.
For n=1 complete the square about 1/P_i:
 **W_i:=M2_i−2+P_iδ_i+(u/2)Cov(Z,S_i)
      =½ E[S_i C_i]+E[S_i²(λ_i−1/P_i)²]≥0,**
 M2_i=E S_i²/P_i². This is an independently testable exact physical even-power error budget, requires fourth moment and global/low thermal covariance in actual passive law, not just mean/ξ. Both true quantities can cancel in the scalar formula but their total necessarily nonnegative. No assumed moment sign. δ controls unweighted force variance; W_i controls precisely the power-weighted covariance and conditional radial stiffness variation. Static calibration as currently posed doesn't pay W_i.

## 3. Actual full passive finite-gap power propagation from W_i (not marginal Markov closure)

Let f_i=S_i/P_i−1, Π_L conditional on b,c actual real modes, Q_H=1−Π_L, A=−L0 actual reversible positive. Marginal conditional generator acting on low f has exact drift, not a dynamical closure:
 Π_L L0 f_i= 2/P_i−(2/P_i)S_i λ_i=−(2/P_i) f_i−(2/P_i)S_i(λ_i−1/P_i).
High residual Q_H L0 f_i=−A_HL f_i, where
 ||A_HL f_i||²=E[∇f_i^T Cov_H(∇_L U|L)∇f_i] ≤(2/P_i²)E[S_i C_i].
Low and high residual orthogonal. The exact W_i identity gives
 **||(L0+2/P_i)f_i||₂² ≤4W_i/P_i².**
This is an actual full field generator residual estimate, using only true stationary passive moments and quartic structure. No assumption camera projection Markov or global convexity.

True contraction P_h=e^{hL0}, Duhamel with scalar rate 2/P_i:
 P_h f_i−e^(−2h/P_i)f_i=∫₀ʰ e^(−2(h−t)/P_i) P_t[(L0+2/P_i)f_i]dt,
 hence **||P_h f_i−e^(−2h/P_i)f_i||₂≤√W_i(1−e^(−2h/P_i))**.
This is true passive finite-gap power relative propagation (h=.004 allowed), no time Taylor or field gap. If W_i small in independently desired normalization, provides a concrete price for even-power propagated functions in response kernel. If W_i unknown, no claim passive observed dynamics approximate OU. The exact low Schur hidden feedback can likewise be bounded by ||A_HL f_i||₂ times η_H^-1/2||F||₂ if high conditional block gap is used. Current physical parameter matching of scalar r_eff, ξ/L and μX0 does not certify W_i, nor current relative form of active physical response.

## 4. Limits and required further actual test

This is a nontrivial exact actual **passive** static calibration-to-propagation criterion. Minimal independently testable even-power quantity W_i plus physical P_i can control residual without needing pointwise conditional convexity. It does not require separate conditional Hessian observation per x, but its smallness is not implied by chosen scalar calibration. Full marginal gap or score kernel O_{h,V} residual also needs actual derivative/relative form, and physical pure-J static contamination cannot be assumed zero. At actual nonzero-drive line the Gibbs marginal derivative and BL force identity are not available; use true stationary current-conditioned Ward of prior reports, not transfer these passive estimates. No new physics, no fixed-drive Jp exponent/Gate D.
