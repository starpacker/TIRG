# Localizing the actual reverse-score error and the conditional sign-history fee

Same original continuous stationary protocol and original 123 modes, no confirmation. New rigorous score-tail estimate and compact modeled-reverse construction; not a camera KL or scale certificate.

## 1. Actual score-tail energy identity

Use existing formal potential ρ* (need not normalize), G=∇logρ*, skew F=H+K+T3, exact residual B=G+δ_ρ*F+R0. Let s=∇logμ−G, u=log(μ/ρ*)=log r−P after choosing centered formal polynomial P under Gaussian γ. Exact weak stationary identity for any scalar test f is Eμ[(s±Fs−R0)·∇f]=0; sign of skew convention irrelevant below. Use f=ψ u for nonnegative cutoff ψ. The term s·F s vanishes pointwise, hence
    A² ≤ (Rt+Bt) A + Ct Rt
where A=||sqrt(ψ)s||₂, Rt=||sqrt(ψ)R0||₂, Bt=||u(|∇ψ|/sqrtψ)(1+||F||)||₂, Ct identical without F. Thus A ≤ [(Rt+Bt)+sqrt((Rt+Bt)²+4 Ct Rt)]/2. For ψ=min(1,((a−R)_+/w)²), a 1-Lipschitz radial or coordinate norm, |∇ψ|/sqrtψ≤2/w. This gives actual centered error e=s−R0/2 tail ≤ A+Rt/2 on a≥R+w. The score itself need not have an assumed L4 moment. Justification: use truncated scalar u, smooth bounded spatial cutoff and send limits; skew term still cancels when derivative parallel s, boundary terms integrable by s∈L² and polynomial/log-r moments priced below. The log-r negative part is harmless since r log²r bounded for r≤1. This is a genuine localized physical score control not merely clipping an auxiliary polynomial.

## 2. Exponentially tilted Wick tail price

γ original shifted Gaussian, μ density ratio r with Eγ r²≤1+.4251917227372341². Previous exact Gaussian chaos masses for P (degrees1–5), F (degrees1–3) and signed R0 (degrees0–7, rank6 replaced by complete signed contraction) reused. First crude tail via ordinary Hölder/hypercontractivity gives e-tail at s_rad≥5.5 ≤1.570e−4, 6.0 ≤3.607e−6, with s_rad²=X0²/40+||Xperp||².

Sharpen via e^(t a²) Gaussian tilt, where a radial or coordinate norm. New Gaussian standardized transform Y'=S ξ+m', covariance change Δ=S Sᵀ−I. For original rank d Wick coefficient tensor with squared Gaussian norm E_d=d!||T||², exact Wick generating function under affine change expands over r+2c+j=d; contraction bounds give
    ||tilted rank d||_p ≤ sqrt(E_d/d!) Σ [d!/(r! c! j! 2^c)] sqrt(r!) [(p−1)^.5||S||]^r ||Δ||_F^c ||m'||^j.
M(t) is explicit shifted diagonal Gaussian partition. Markov with tilt bounds Rtail ≤ Z^.25 [M(t)e^(−tR²)]^.25 ||R0||_(4,γ_t). Poly product P(1+F) similarly using L8 tilted norms. For log r term use r log²r≤16 r^(5/4) (r≥1), and ≤1 for r≤1. Hölder exponent 5/8 on r² gives bound 4 Z^(5/16) (1+||F||_(6,γ_t)) [M(t)e^(−tR²)]^(3/16) plus (1+||F||_(2,γ_t)) [M(t)e^(−tR²)]^.5. Same without F for Ct. All code uses rational outward root/exp bounds and chooses minimum only among valid t-grid tilts.

New strict e-tail estimates for original radial s_rad: a≥4.5: .002569, ≥5:1.623e−5, ≥5.5:6.121e−8, ≥6:1.874e−10. Separate zero/nonzero localization: |X0|≥9.5 gives5.812e−6; ||Xperp||≥5 gives1.515e−5. Much tighter than unweighted tail (5.5 cutoff ~2560x). Still too loose at more typical a≤4; do not claim global sign filtering improvement. Gaussian comparison potential and R0 mass premises are original certified ones; no uncontrolled score moment.

## 3. Globally smooth compact extension of modeled reverse

Choose smooth radial cutoff θ_R=1 for s_rad≤R and 0 for s_rad≥R+.5, retaining linear -QX outside. Model b_R=−QX+θ_R(b_*+QX), b_* original formal reverse approximation B−2U+2χ, χ=P2+S3+R0/2. This is globally Lipschitz for every finite R (the *reference* is changed, not physical Q). Its full error fee ≤T[||e||₂+.5|| (b_*+QX) 1_{s>R}||₂]^2. Bound correction L4 via D=B+QX Gaussian chaos transfer from preceding checkpoint plus 2U_L4+2χ_L4, then Markov and Cauchy. At R5.5 half-drift-tail ≤2.564e−7 and full fee ≤1.719045e−7 nat, compared with cap100 previous1.806005e−7. This is a modest actual rigorous model-error improvement and fully tail-priced globally Lipschitz reference, NOT resolution of camera KL. Need useful derivative/observable coupling constants; coarse uniform estimates inside broad compact ball still likely too large.

## 4. Exact sign-history orthogonality for future observed envelope

Consider true reversed equal sign mixture in centered coordinates. Let static sign posterior d(y)=E[σ|Y_t=y], history posterior hat d_t=E[σ|Y_[0,t]]. For any fixed state-vector error δσ=δ_e+σ δ_o, define δ_stat=δ_e+d δ_o. Tower implies
    E|E[δσ(Y_t)|history]|² = E|δ_stat(Y_t)|²
      + E[||δ_o(Y_t)||² Var(hat d_t|Y_t)].
No cross term. The posterior history conditioned on terminal field y is equivalent by literal stationary reversal to sign inference from the ORIGINAL forward diffusion started at y with prior sign posterior d(y). Its filter is the known finite-drive binary filter d d_s=(1−d_s²)G(Y_s)·dW/√2, so
    Var(hat d_t|Y_t=y) ≤ min(1−d(y)², (1/2) E_y ∫₀ᵗ ||G(Y_s)||² ds).
The second term averaged over actual endpoint field ≤ previous actual clock .024216085512361 at t=.016. This is an exact conditional variance factor, not just total sign overlap .065. It does not automatically control the error-weighted product (δ_o may concentrate); the new localized score tail allows explicit tail splitting, while a tighter STATE-DEPENDENT local clock and a bound on static projected score are still required. For modeled reverse marginal entropy also account for the MODEL's posterior difference; replacing it by true posterior without fee is not legitimate.

Next: derive sharper true-law weighted clock and posterior mismatch price or use a direct model conditional entropy projection exploiting stationarity. The original 0.1719 μnat error fee is still much larger than required scale precision; neither physical KL nor Gate D follows from this technical advance. No confirmation.
