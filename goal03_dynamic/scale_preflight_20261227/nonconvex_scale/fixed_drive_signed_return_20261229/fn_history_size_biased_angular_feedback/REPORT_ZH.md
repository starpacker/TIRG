# 原 fixed-drive M1 两端 size-biased path：有号 angular message 与真实径向反馈协方差

承接 tirg_actual_power_ratio_mass_free/REPORT_ZH.md 和 actual hidden sum leg proof. Original true active stationary ρ, actual L, stationary adjoint L†, current T=v·∇ with L−L†=2T, D=1. W=S_b+S_c, R=S_b/W; R in [0,1]. h=.004 original fixed gap. No new physical trajectory, no detector redefinition, no Gaussian dynamics. Below first applies to latent raw centered power witness (centering constants cancel by stationarity). Independent detector noise implies its original noisy power antisym expectation agrees after subtracting noise means; size-biased interpretation itself is on latent W or separate extended noisy law, not a claim those biased laws coincide.

## 1. Two-endpoint exact size-biased actual path and signed message formula

Let F=Eρ[S_b(0)S_c(h)−S_c(0)S_b(h)] = Eρ[W0Wh(R0−Rh)], Z=〈W,P_h W〉>0. Define a_t=P_t† W and b_t=P_t W. The normalized positive biased path law dP^w=(W0Wh/Z)dP has cut-time marginal

 ρ_t^w = ρ a_t b_{h−t}/Z.

For forward time, Doob generator L_t^w=L+2Γ(log b_{h−t},·) at times before h; reverse playback at the same state/cut has L†+2Γ(log a_t,·). Proof: conditional on cut state, past and future independent under stationary Markov law, past expected W is P_t†W, future P_{h−t}W. Terminal Doob formula from generator product rule; biased initial law ρ W b_h/Z. Both time-oriented marginals agree at same *physical* cut; no claim forward/reverse conditional messages identical. Positive W away from zero, messages strictly positive for positive time by elliptic kernel. Endpoint singularities handled by localization.

Forward expectation relation F/Z=−∫_0^h E_{ρ_t^w}[LR+2Γ(log b_{h−t},R)]dt. Reverse analog F/Z=+∫ E_{ρ_t^w}[L†R+2Γ(log a_t,R)]dt. Average, since L−L†=2v·∇, obtains exact signed identity

 **F = ∫_0^h Eρ[−a_t b_{h−t} v·∇R + b_{h−t} Γ(a_t,R)−a_t Γ(b_{h−t},R)]dt.** (1)

Normalization Z and log-message denominators cancel. No division by conditional movie density. This precisely includes both actual radial endpoint weights; neither is discarded. If v=0 then a=b and the two message integrals cancel by t↔h−t, as they must. Let δ_t=a_t−b_t. Then message difference in integrated (1) is exactly

 ∫ Eρ[b_{h−t} Γ(δ_t,R)−δ_t Γ(b_{h−t},R)]dt,  (2)
 δ_t=−2∫_0^t P_{t-s}† T P_s W ds.

This isolates the true signed message discrepancy, not the sum of two large unsigned score derivatives. For unbounded W, true stationary quartic confinement pays fixed-R polynomial moments; gradients use localization and the weighted energy identities. R singular only at four-dimensional W=0, |∇R|²≤.5/W, actual smooth marginal and polynomial tails give local inverse moments p<2; all formulas can first be tested with regularized cutoffs and limits when indicated norms finite. No assertion inverse moment constants uniform.

## 2. Common radial physical mass removed also from angular-message explicit forcing

With E_i=x_i·∇_{x_i} on the two real quadrature pairs, define angular derivative

 A=W ∇R·∇=(1−R)E_b−R E_c, E=E_b+E_c.

Then AW=0, AR=2R(1−R), ER=0, [A,E]=0, and Γ(f,R)=Af/W. In the true physical full generator isolate common visible radial drift −(μ_c/2)E, where μ_c=2r+uΣ_H S_H is high thermal mass and common bare mass (rest of actual full drift all retained). This is possible by exact Fourier cross-term decomposition; no assertion rest independent of high field. μ_c depends only high coordinates or W, so Aμ_c=0, and

 **[A,−(μ_c/2)E]=0.**

This is stronger than LR direct mass cancellation: even the commutator forcing of reached angular prediction messages contains no explicit common radial mass. Full semigroup still propagates the actual radial mass and hidden coupling. For true forward message

 A b_t = ∫_0^t P_{t-s}[A,L] b_s ds,

since A W=0. Reverse same with L†, whose bare common radial drift has opposite sign (also commutes) but true reverse score derivative remains in other terms. At a common elapsed time,

 ∂_t (Aδ_t)=L† Aδ_t+[A,L†]δ_t−2T A b_t−2[A,T]b_t.

All explicit common radial drift contributions to these commutators vanish if Aμ_c=0; the actual evolution operators no such cancellation assumed. In particular low feedback from b+c normal form and other charge couplings remains. This is exact on W>0; for global weak Duhamel use cutoff at W=0, infinity and control commutator terms in limit (or retain local identity if source norms not yet certified). The cutoff introduces additional terms, not silently discarded. No theorem of uniform angular relaxation or replacement by radial OU.

Using (1)–(2), define actual directional pricing with Aδ,Ab and current. Whenever these true moments finite,

 |F| ≤ ∫_0^h [||a_t b_{h−t}/√W||₂ ||√W T R||₂
   +||b_{h−t}/√W||₂ ||A δ_t/√W||₂
   +||δ_t/√W||₂ ||A b_{h−t}/√W||₂]dt. (3)

Here ||√W T R||₂≤(1/√2)||v_{bc}||₂ since Γ(R,R)=2R(1−R)/W. This is a sufficient absolute price, not replacing actual signed (1). Hölder bounds ||δ/√W||₂ by ||δ||_{2q}(E W^{-q/(q−1)})^{(q−1)/(2q)} for q>2. Same for other weighted arms. Fixed-R inverse moments exist; critical whitened inverse moments and actual reached *relative* source products not established. Common mass removed from explicit message forcing, so remaining scale debt is nonradial coupling/current and radial weighting, not separately huge bare kinetic mass.

## 3. Exact true radial feedback = conditional mass covariance + regression derivative

Even if all messages happened to be radial, (1) would not necessarily vanish. For arbitrary smooth radial proxy M_t(W) to a_t b_{h−t}, current solenoidality under actual ρ gives

 −E[M_t(W) T R]=E[R M'_t(W) T W].

Furthermore E[TW|W]=0 (integration against primitive of any smooth compact function of W, extend by integrability; actual stationary current divergence free). Thus

 **F = ∫ E[−(a_t b_{h−t}−M_t(W)) T R
 + M'_t(W) Covρ(R,TW|W)
 + (b_{h−t} Aδ_t−δ_t A b_{h−t})/W]dt.** (4)

This isolates precisely the real stationary radial feedback term even after signed message cancellation. If choose M_t(W)=E[a_t b_{h−t}|W], smoothness/weak derivative and integrability necessary; any predetermined smooth proxy avoids this assumption and residual explicitly remains.

To identify covariance physically, the true projected current in coordinates (W,R) obeys divergence-free continuity at stationary law. Let p(w,r) be joint density (not necessarily Markov dynamics). From stationary L marginals and Γ(W,R)=0,

 J_W=p E[LW|W,R]−∂_w(2w p)=p E[TW|W,R],
 J_R=p E[LR|W,R]−∂_r(2r(1−r)p/w)=p E[TR|W,R].

Derivation: symmetric generator L_s=ρ^-1 div(ρ∇), conditional on (W,R) its drift equals p^-1 divergence of projected diffusion tensor, by integration by parts against compact test of (W,R); actual T gives residual. This does not require process (W,R) itself Markov. With LW=−μ_c W+Bsum (Bsum=B_b+B_c actual previous report), integrate R times J_W over r∈[0,1]. Use zero marginal radial current ∫ J_W dr=0, and m_R(w)=E[R|W=w]. Exact, in weak sense then pointwise where smooth:

 **Covρ(R,TW|W=w) = −w Covρ(R,μ_c|W=w) + Covρ(R,Bsum|W=w) −2w m'_R(w).** (5)

Bare r cancels even this covariance. Visible mass contribution common high V does NOT cancel if high thermal mass depends on angular ratio conditional on W. If μ_c solely a function of W, first term zero, but Bsum covariance and stationary angular regression slope remain. Thus equation (5) directly identifies needed actual thermal conditional angular covariance, with no false assumption that orthogonal radial-angular diffusion implies independent messages. For hidden sum leg Bsum has 468g Re(X_{b+c} bar X_b bar X_c), difference leg 36g counterpart; normal form U_{b+c} decomposition from fn_history_hidden_sum_signed_return applies, yet conditional regression with R remains.

To price (4) sharply on critical family one could use independently physical p_R,J_R bounds on these specific signed covariance and actual angular difference message terms, not global mass/field norms. Existing true full radial moments do not determine conditional regression m'_R or its covariance with high thermal mass; even in an exactly smooth common radial coefficient, nonradial force Bsum and low feedback still matter. For full five-frame marked K_t there are additional likelihood multipliers and conditional posterior score covariance; this two-endpoint size-biased formula is not a claim of full movie independence or Jp exponent. Original detector and acceptance unchanged; no new sampling, Gate D not passed.
