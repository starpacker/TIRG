# B05: a direct true low-path KL tail route without detector whitening

Companion to Agent3's phase closure and full conditional-bridge Hodge bounds. The physical low path in this proof is only a mathematical integration variable: no extra observations, no replacement of the noisy movie, no additional physical simulations. Fixed original continuous active steady M1 arm, same A or B Fourier legs, five frames h=.004.

## Leg projection and exact causal drift

Write the full real state (Z,U), where Z consists of the selected original camera Fourier real coordinates *before detector whitening*, and U is the orthogonal rest. Let P_+ and P_- be the true stationary forward and reversed laws (both same stationary full rho). Physical noise in engineering Z coordinates is sqrt(2) identity. Denote forward full drift b and actual reverse drift b*=b-2v, v=b-grad log rho. On the same low path history z_[0,t], the two true causal conditional drifts are

beta_+(t,z)=E_+[b_L(Z_t,U_t)|Z_[0,t]=z],
beta_-(t,z)=E_-[b*_L(Z_t,U_t)|Z_[0,t]=z].

The conditional expectations use their respective actual physical law, not an assumed Markov model for Z. Both start with the same stationary low marginal. Projection of full diffusion martingales gives the low innovations of variance 2dt. The two low path measures are mutually absolutely continuous in every finite original box, via local full path Girsanov then projection; compare with Brownian low path starting from the same initial marginal. The positive terminal likelihoods on finite interval justify the following log likelihood martingale identity by localization. If an asserted energy below is infinite, its upper bound is interpreted as vacuous.

Let d_t=beta_+(t,Z)-beta_-(t,Z), evaluated at the *same true forward low history*, Q_low=(1/4)integral_0^T |d_t|²dt, T=4h=.016. Then low-path log RN derivative under its true forward law is

L_low=Q_low+M_low, M_low=(1/sqrt(2))integral d_t dot dI_t^+,
[M_low]=2 Q_low.

No factor from the detector normalization appears here.

## Exact rare weight transfer to the actual noisy movie

Given low path Z, generate Y from the original deterministic camera exposure times and independent original Gaussian detector. The same channel is applied to both orientation path laws. Thus original q(Y)/p(Y)=E_+[exp(-L_low)|Y]. Jensen gives L_Y=log(p/q) <= E_+[L_low|Y]. Let W=w(Y)², w=(p-q)/(p+q), H=E_p W. This is the actual original full movie posterior, not the low-path posterior. Put J_low=E_+[W Q_low] on the joint low path plus actual detector noise.

The log likelihood exponential martingale gives E_+ exp(lambda M_low-lambda² Q_low)<=1 for any lambda>0. Applying the entropy inequality to W/H (density <=1/H on the actual joint space) yields

E[W M_low] <= H log(1/H)/lambda + lambda J_low.

No predictability of W assumed, no replacing it by an unobserved mark. The original time-reversal identity I<=2H+E_p[W L_Y] therefore gives

I <= 2H+J_low+2 sqrt(H log(1/H) J_low).                  (1)

For H=0 the original p=q and I=0. For H=1 limiting interpretation; finite Gaussian detector has H<1. The lower 2H<=I is the standard original posterior identity. Consequently if H has an independent finite-power lower bound and the true unwhitened projected path cost obeys J_low<=H xi^{o(1)}, then I/H=xi^{o(1)}. The result is valid for arbitrary whitened detector gain, even if it grows as a small positive power. This is a separate sufficient criterion, not a claim that KL small implies the full projected path cost small.

The rare weight may be made causal only for pricing the positive energy: let U_t=E_+[W|Z_[0,t]] be the actual bounded low-filtration martingale (the original detector observations can be integrated, including future frames). Then

J_low=(1/4)integral_0^T E_+[U_t |d_t|²]dt, E U_t=H and 0<=U_t<=1.

This identity does not make the low histories part of the camera. It means a conditional gain/BMO estimate for actual low history can be paired with the **true original observed squared posterior mark**, without a spurious additional density ratio or whitening amplification.

## Actual M1 hidden residual ledger

Use Z field consisting of selected modes, U the complement, and let a_drive be the original fixed signed g_R (not orientation sign). The physical forward selected drift is

b_L(Z,U)=B_0(Z)+R_L(Z,U),
B_0=-(K_L+r_R)Z -(u_R/6)P_L Z³ + a_drive P_L |grad Z|²
      + the known external term (zero on the original path),
R_L=-(u_R/6)P_L(3 Z² U+3 Z U²+U³)
     +a_drive P_L(2 grad Z dot grad U+|grad U|²).

This is exactly the original sharp Fourier projector P_L restricted to the physical selected modes, not a new simulator or conditional Gibbs replacement. Write pi_+(t), pi_-(t) for the two actual hidden filters at the same low path. Then

d_t=(pi_+-pi_-)R_L + 2 pi_- v_L.                         (2)

All low-known terms B_0 cancel **exactly**, including the large diagonal linear terms and all known low-only conservative/active drift; no triangle estimate on those terms is necessary. Any additional genuinely low-history-known calibration term may also be inserted and subtracted identically from both filters. The remaining expression is a signed sum of actual hidden-filter mismatch and projected true stationary current, not either conditional moment alone. The same construction works with symmetric s_L=(b_L+b*_L)/2 as d=(pi_+-pi_-)s_L+pi_+ v_L+pi_- v_L.

For orientation mixture posterior r_t of the stronger *mathematical low history*, define C_t(F)=E[(sigma-r_t)F|Zpast], pi_t mixture hidden expectation. At |r_t|<1 the latter is equivalently

d_t=2 pi_t v_L + 2 [C_t(s_L)-r_t C_t(v_L)]/(1-r_t²).

This identity is useful for tracking cancellations but has a real low-history saturation denominator. Do not substitute original p_B or original detector orientation posterior for r_t. For B05, unlike a stopped necessary detection test, rare saturated histories must be accounted for. Estimate (1) only requires the whole original-mark-weighted sum (2), not a bound on all unweighted hidden histories.

## What is and is not paid

This provides a concrete geometry-independent path to B05 directly in unwhitened physical low variables. It can incorporate the other agent's actual sharp-shell mean/centered gain bounds, but these must cover the *difference between two real causal filters evaluated on the same low history* and the signed actual current term. The actual high-field cubic and high-pair components in (2) remain. Neither full EPR (which can scale with volume) nor a bound on a passive comparator establishes J_low. The exact selected-mode physical drift identity and weighted causal cost replace the previous whitening/phase-coupling difficulty with a true conditional filtering task. Agent3's Hodge/phase route may be sharper in directions where low-path entropy is much larger than original movie H; they are alternatives, not terms to be added. No Gate D pass.
