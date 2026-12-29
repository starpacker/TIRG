# Actual same-film product H1 gain: conditional stopping-time Riccati/BMO route

Original M1 fixed physical drive, analytical full low-history filtering, original B film unchanged. Companion root tirg_actual_full_product_H1_gain/REPORT_ZH.md establishes H1 square-function bound for actual same-film Q_t=E[UW|full past], marks bounded, E|UW|≤pJ. No physical acquisitions.

Let f=h+F(X_L) (specific low-square/kinetic shift, or history-known drift gain where justified by an exact f; do not pretend arbitrary adaptive gain is gradient), Lf=−κ h+R'+low-known, κ constant ≥cR_scale². G_f=Covπ(f,b_L)+2π∇_L f=Covπ(h,b_L)+2∇_L F. Set V=Varπ f=Varπ h. KS with observed common diffusion gives dπ f=π Lf dt+G_f·dI/√2. Apply also to f², subtract d(π f)². Exact
 dV=[−2κV+2πΓ(f)+2Covπ(h,R')−½||G_f||²]dt+J·dI,
 J=(Covπ((f−πf)²,b_L)+2π∇_L[(f−πf)²])/√2.
In last state derivative hold π f fixed. Since ∇_L f=∇F known, π∇_L[(f−πf)²]=2∇F π(f−πf)=0. Thus J=Covπ((h−πh)²,b_L)/√2, actual third-centered innovation. All moments at fixed scale finite; localization followed by conditional expectation gives for any low-history stopping time τ≤0 (τ≥−T), with finite expected terms,
  ½ E_τ ∫_τ^0 e^(2κt)||G_f||²dt
   =e^(2κτ)Vτ−E_τ V0+2E_τ∫_τ^0 e^(2κt)[πΓ(f)+Covπ(h,R')]dt.
This is stronger than stationary expected Riccati because it controls conditional future bracket. Its damping cancellation is exact due e^(2κt) integrating factor.

## 1. A useful H1–BMO pairing, not a pathwise gain bound

For martingale M_t=∫_{−T}^t e^(κs)G_f(s)·dI_s, define BMO norm B²=ess sup over low-history τ of E_τ∫_τ^0 e^(2κs)||G_f||²ds. By continuous martingale Fefferman H1–BMO inequality, with N_t=∫G_Q·dI, 
 E∫ e^(κt)|G_f·G_Q|dt ≤ C B E(∫||G_Q||²dt)^1/2.
Indeed one may apply Fefferman to scalar bracket with sign-predictably transformed N, preserving its square function. Standard proof uses stopping times of N's bracket at dyadic levels and Cauchy–Schwarz; conditional future M bracket ≤B² controls each stopped segment, summing yields constant times E√[N]. Thus if B≤R_scale^{o(1)}, root H1 product bound immediately gives pJ R_scale^{o(1)} (for finite-power lower pJ), no need uniform pathwise sqrt bracket. On stopped good process same inequality applies and exceptional event fee must be paid separately.

Exact Riccati furnishes B²≤2 ess supτ{e^(2κτ)Vτ+2E_τ∫_τ^0 e^(2κt)[πΓ(f)+Covπ(h,R')]dt}. A positive part of covariance may be used as safe upper, but would discard physical sign. This is an actual stopping-time criterion, not an assertion of the BMO bound. It is weaker than pathwise gain bound, yet stronger than ordinary unconditional Riccati.

## 2. What radial good path pays, and what remains

True root radial maximal bound on fast interval P(sup Z/R_scale>50)≤poly(R_scale)e^-cR_scale³ implies a corresponding overwhelmingly likely low-history bound: K=sup Z *1_{sup Z>50R_scale}; E K exponentially small up to powers (integrate same tail with threshold x≥50, or radial moment of sup via stopped exponential). Conditional M_t=E[K|low past] nonnegative martingale; Doob P(sup M_t>1)≤E K. Before this exceptional low-history stop, πZ≤50R_scale+1, hence πΓ(f)≤C R_scale and its weighted integral O(R_scale^-1). Same argument K2=(sup Z)² 1_rare gives πZ²≤(50R_scale)²+1 on another superpoly-probability good low history. But this only yields V≤C R_scale². It cannot prove V≤R_scale^{o(1)} at stopping times. This is the precise endpoint debt; actual conditional high intensity fluctuations would be needed, not total high energy.

Moreover covariance integral E_τ∫ e^(2κt)Covπ(h,R') must have a uniform subpower upper (or canceled jointly with endpoint/terminal), not merely a small unconditional expectation. Prior exact low-square cancellation/adaptive scalar coercivity removes certain sources but not this signed conditional residual. Even assuming the conjectural stationary E Covπ(h,R')≤CR_scale, stationary expected gain bracket O(R_scale^-1) alone does not bound H1 pairing at pJ because large gain might correlate precisely with rare mark innovations. Markov's inequality for V only gives polynomial exceptional probability, not automatically negligible vs unknown pJ exponent. A true conditional path entropy/dissipation/variance certificate is missing; no artificial Gaussian conditional replacement.

For stopped proof one can stop additionally if V exceeds prescribed subpower threshold and if conditional signed future drift exceeds threshold; to use this need actual probability cost and bound on residual pairing, not supplied here. Root direct product return remains paid by radial envelope; bracket return specifically requires this directional conditional test. No gate pass.
