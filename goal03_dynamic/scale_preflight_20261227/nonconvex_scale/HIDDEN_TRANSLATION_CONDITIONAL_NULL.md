# Exact hidden-path translation nulls for the original weak camera response

Same original physical stationary continuous model, h_external=0. Both frozen cameras observe nonzero Fourier modes and independent detector noise, thus changing only the representation of the unobserved uniform Fourier coordinate does not alter **any** physical movie probability or KL. This is not the separate critical-field proposal, nor a change of mass or source.

## 1. Hidden constant gauge for weak coefficients

Write X=Y+g c e0, c any deterministic real number. Because b=Π|∇_space X|² is independent of uniform mode, the exact shifted physical drift is
    B_c(Y,g)=B0(Y)+g[b(Y)+c DB0(Y)e0]−g² c² Y/2−g³ c³ e0/6.
B0=−(I+K)Y−ΠY³/6 in original units. At passive g=0, unchanged μ. Put B00=e0·B0; DB0 e0=∇B00. Stationary first log-density coefficient shifts exactly to h_c=h+c B00; a_c=b_c−∇h_c=a. Second log-density coefficient is ell_c=ell+c ∂0 h+c²∂0 B00/2+constant. Order-g² drift is conservative, gradient of f2=−c²||Y||²/4. Since ∂0 B00=−1−||Y||²/2, the dynamical second potential is tilde ell_c=ell_c−f2=ell+c ∂0 h+constant. Its Poisson source is a·∇h_c. This follows either from the exact shifted invariant law or L∂0h=∂0Lh−(DB0 e0)·∇h=a·DB0 e0. Thus the earlier large static coefficient can be removed without changing any observational physics; the solenoidal first field is invariant.

Under actual passive stationary path, D and E as in WEAK_SCORE_MARTINGALE.md. D_c=D exactly, because the integral of the extra gradient c∇B00 cancels its two endpoints. Define
    B_T=B00(X0)+B00(XT)−∫ LB00(X_t)dt.
Then E_c=E+c B_T. The order-g² drift is a gradient; its Stratonovich action cancels against the f2 part of ell_c. The signed response changes precisely by c times the scalar
    Z=∂0 h(X0)−∂0 h(XT)+D B_T/2.
So E[Z|C0]=0, not merely E Z=0. The leading camera coefficient is invariant. This is a nontrivial exact control potentially reducing latent variance.

## 2. Direct integration-by-parts null: no approximation fee for the control

The following stronger identity makes the method useful even before exact h and ell are available. Let e0 be hidden uniform direction, f(t) a deterministic smooth scalar, and shift the entire stationary passive path by Y_t=X_t−δ f(t)e0. Its initial density derivative is f(0)B00 and its drift tangent b_f=f DB0 e0−f' e0. Against the passive path measure the tangent likelihood is
    U_f = f(0)B00(X0)+(1/√2)∫ b_f·dW.
For every sufficiently smooth polynomial-growth path functional F, let ∂_f F be the directional derivative under X_t→X_t+δ f(t)e0. The noisy movie is literally unchanged by this translation. Differentiate E_(shifted law)[F(Y+δ f e0) φ(C(Y))]=E[F(X)φ(C(X))] at δ=0 to obtain

    E[∂_f F + F U_f | C0] = 0.

This is integration by parts under the actual passive stationary path, not Gaussian OU. Localization and polynomial moment bounds justify the first derivative. The additive-noise initial Gibbs score and drift tangent are explicit; no active stationary score is involved. Using Ito dB00=LB00 dt+√2 DB0 e0·dW and integration by parts in time gives
    U_f = 1/2[f(0) B00(X0)+f(T) B00(XT)−∫ f LB00 dt−∫ f' dX0_uniform].
The last integral is also deterministic integration by parts if f is C². Here LB00=−N X0_uniform + B0·DB0 e0. Thus controls can be evaluated with time quadrature and endpoints; no high-dimensional anticipative divergence or detector-noise inverse. For f symmetric in time U_f is time-even.

In particular choose **any frozen polynomial hbar**, not exact h, and
    Dbar=hbar(X0)−hbar(XT)+∫ b∘dX.
Because the original b ignores uniform coordinate,
    ∂_f Dbar=f(0)∂0 hbar(X0)−f(T)∂0 hbar(XT)+∫ f' b_0 dt.
For f=1, Zbar equals the constant-gauge null with h,D replaced by hbar,Dbar, and is still an **exact** conditional null of the continuum passive law; there is no penalty for inaccurate trial h in this null itself. The separate residual error in approximating true S must still be paid. For any fixed coefficients θ_j and f_j, subtract/add ∑ θ_j Z_j to Sbar before bounding conditional coefficient. Fit coefficients on independent training paths, freeze for validation; no camera target information is needed to fit variance-minimizing nulls. Finite numerical step requires convergence/error pricing, not exact cancellation automatically.

More generally a deterministic hidden vector direction e not observed by a camera yields the same Girsanov identity with e·B0, DB0 e and derivative of b in the Stratonovich action. The uniform direction is particularly cheap because Db[e0]=0. Time symmetry can be used to ensure controls remain time-odd and avoid spending variance on trivially orthogonal terms.

## 3. Static Galerkin feasibility, same held data

Frozen v2 hbar trial, three c choices (0, old finite-coordinate shift .824/.02=41.2, trained hbar L² minimizer). Optimizing c is purely mathematical coordinate choice, not tuning physical external source or acceptance. Actual original passive Gibbs rejection, disjoint 1024 train/1024 held. Diagnostic hbar and candidate second score re-fitted under each shift. Numerical results in centered_weak_score_gauge.json. Since Lhbar changes by c LB00 and d changes by the same term, first residual is exactly gauge-invariant. For transformed, not re-fitted, second polynomial potential ellbar+c∂0hbar, residual obeys
    r2_c = r2 + c ∂0 r1
where r1=d−Lhbar. This confirms why carrying over approximate ell polynomial without checking residual can be dangerous. On 64 independent fields the identity replays with absolute error ≤2.91e−10 (8-point stencil exactly differentiates the degree≤7 polynomials, up to floating error). Source/gradient evaluation explicitly uses physical full finite Fourier drift. No stationary camera KL or finite-g conclusion.

Held h RMS 72.4192→9.12024 (c=41.2) or 9.14293 (trained c=42.8711); h-gradient RMS 121.315→60.4951; trial second current RMS 3704.35→467.883 (about 7.92× gain). First residual RMS unchanged 10.7267; second trial residual 365.74→302.956. These are point diagnostics, not confidence or outward bounds, and absolute residual budgets are still far too large.

## 4. Variance-optimal nonlinear conditional nulls without hidden score fitting

From section 2, for fixed multiplier P(X) and F=P Dbar,
    Z_(P,f)=P Z_(1,f)+Dbar ∂_f P.
This remains exactly conditionally mean zero. For constant f and symmetric uniform endpoint average z=(X0_uniform+XT_uniform)/2, ∂_f z=1, while endpoint difference and all nonzero-mode amplitudes are unaffected. Hence P=z²,z⁴,z²×nonzero-shell energy, or nonzero-mode invariant polynomials give inexpensive nonlinear controls. Time-dependent symmetric f_j similarly generate additional independent nulls. All weights may be fitted to minimize the second moment of approximate Sbar using a separate passive training sample. The tested camera witness remains completely untouched in fitting. Unlike replacing actual physical score by an arbitrary trial Itô integral, this correction requires no model error for the continuum null itself. Only Sbar approximation and numerical path quadrature remain to be priced.

For a direction that is observed, the same proof works by adjusting detector noise: shift the passive state path by −δ f(t)e and shift η by +δ Σ^(-1/2) O(f(t_j)e) at each frozen frame, keeping the observed movie exactly invariant. Its Gaussian score adds the inner product with that deterministic detector shift; derivative of target F includes the opposite noise direction. This gives a systematic way to span more of the conditional-null space. To avoid detector inverse amplification, use directions in the exact camera kernel or bridge directions f vanishing at all observed frames first. No completeness or numerical rate for the infinite-dimensional null basis is claimed here.

## 5. Actual original passive movie numerical pilot

Seed 202612270612, 1536 independent Gibbs starts, fixed 512 train/1024 held; identical physical .004 frame interval, .016 duration; paired passive numerical trapezoid steps .001/.0005 with coupled Gaussian OU increments and same detector draw. All actions use explicit symmetric quadrature; no active path. hbar/ellbar remain earlier polynomial trials. Constant null coefficient fitted using score variance only, frozen before held. Coarse held score RMS 620.085→84.146 (54.3× squared moment improvement), fine 646.451→86.604 (55.7×); coefficients 41.565/41.441. Frozen actual-noise camera witness score-product SE improves .003376→.000400 at fine level, but estimated signal −.000253 is **unresolved**; coarse-to-fine paired score/witness change 3.49e−5 ±7.84e−5 nominal SE, not numerical enclosure. Null-witness covariance fine 1.30e−5 ±8.31e−5 empirical SE. Common-c paired residual RMS 15.51 still sizable. The centered trial ell fitted separately is slightly worse than direct exact-null adjustment; no need to recalculate ell for constant control.

Independent seed 202612270613, 768 starts (256 train/512 held), single .001 numerical step, same T/camera. Held score RMS 615.884 raw, 83.398 one constant, 86.160 four time-shaped nulls (worse), 61.697 12 nulls including polynomial multipliers (approx. 99.65× squared moment improvement). Frozen witness remains unresolved and no physical coefficient inferred. More time-shaped terms alone do not necessarily generalize. The full-path RMS remains many orders above the estimated camera coefficient; this is conditional-null variance mechanism evidence, not success of the scale gate. Raw rows and independent statistic replay included. No assumption about sampling error bars or finite drive/scale was relaxed.
