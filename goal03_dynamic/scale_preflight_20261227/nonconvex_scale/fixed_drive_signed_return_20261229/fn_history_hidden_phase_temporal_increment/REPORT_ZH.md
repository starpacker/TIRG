# Exact actual detector temporal increment bound for central sign/direction marked hidden phase
Original fixed-drive physical stationary diffusion, original B five frames at h=.004. This is a math-only bound using the true actual path law and unchanged Gaussian camera. M below is central latent mark, not a conditional product of two independently averaged marks.

## 1. Binary reversed latent movie: exact weighted temporal norm
Write U=(X_{-2h},...,X_{2h}) on a physical-forward stationary path with random physical drive s, Y=C U^ε+N, independent uniform playback ε=±1, Gaussian N. C includes only original B readouts. Undo detector covariance by an invertible whitening at each frame; then x=Γ^{-1/2}CU, θx=reversed movie. Set D=x−θx, a=(x+θx)/2, M=s Im[X_{k,0} overline(X_{b,0}X_{c,0})], k=b+c. M is central and does not depend on playback. Reveal (s,U) hypothetically only for an analytic upper bound, NOT to detector. The exact conditional posterior under that larger sigma field is
    w_U(Y)=E[ε|Y,s,U]=tanh(D·(Y−a)/2).
Indeed the two normal densities have log ratio D·(Y−a). With their equal mixture m_U, KL between the two densities equals ||D||²/2 and equals E_m Ψ(w), where Ψ(w)=w log((1+w)/(1−w)); the equality uses reflection around a (otherwise it is half-Jeffreys). Ψ≥2w², therefore E[w_U²|U,s]≤min(1,||D||²/4).
Tower and conditional Jensen give the rigorous actual original detector inequality
    ||E[ε M|Y]||²_{L²(m)} ≤ E[M² min(1,||D||²/4)].
For any bounded extra observed test F, |E[ε M F(Y)]| ≤ ||F||₂ sqrt(the same RHS). Valid for distribution of U arbitrary, in particular actual nonlinear stationary physical law, not a Gaussian latent approximation. M-dependent real/imaginary component can be handled individually. D²=2 Σ_{j=1,2}||Γ^{-1/2}C(X_{jh}−X_{-jh})||². No derivatives of hidden conditional Taylor coefficients and no inverse amplitude. The price is the *true mark-weighted* increment energy, not product of its separate means.

Independent physical labels and central mark are essential. For extra path-dependent marks, if invariant under playback the same argument applies; for playback-odd factor the label may cancel, so one cannot extend blindly. Centered covariance Cov(M,ε|Y) is not the raw marked projection: subtract E[M|Y]E[ε|Y]. Its explicit second term is payable using observed arrow and conditional moments if independently known; weighted bound above alone is not a p_B J_B result.

## 2. Exact signed central-diagonal Taylor with fixed real time
For an arbitrary real bounded detector test F(Y), ||F||∞≤1, let f(v)=E_N F(v+N) in noise-whitened movie coordinates. Normal Gaussian directional differentiation gives ||∇f||≤sqrt(2/pi), ||D²f||op≤sqrt(2), and higher fixed directional bounds by Hermite moments; no dimension factor. Put z=diag(x_0), d=x−z, θd=θx−z. Exact signed identity
    E[ε M F(Y)] = (1/2) E[M(f(x)−f(θx))]
    = (1/2) E[M ∇f(z)·D] + E_rem,
    |E_rem| ≤ (sqrt(2)/2) E[|M| ||d|| ||D||].
For the remainder integrate ∇f along θx+tD, subtract ∇f(z), use ||θx+tD−z||≤||d|| (reversal orthogonal), then multiply by D; sharper if desired use actual signed Hessian rather than absolute fee. This holds at h=.004 as exact inequality, not an h→0 extrapolation.

Let A_j(X_0)=(∇_{+j}f−∇_{−j}f)(diag C_w X_0), j=1,2, C_w=Γ_frame^-1/2 C_frame. A_j is a bounded actual visible function (norm≤2sqrt(2/pi)). Given full central X and physical drive s, Markov pre/post conditional means are P_{jh,s} C_w X and P†_{jh,s} C_w X, respectively. Therefore leading term equals
   (1/2) Σ_{j=1,2} E_{s,X}[M A_j(X)·(P_{jh,s}−P†_{jh,s})C_w X]
   = Σ_j ∫_0^{jh} E_{s}[M A_j · P†_{jh−t,s} T_s P_{t,s} C_w X]dt,
   T_s=v_s·∇.
This is a **signed actual low-coordinate current reachability** at h and 2h, with τ-dependent true propagators; source MA_j is central only. Can move P† to act on MA_j in actual stationary inner product. The k-mark hides in that reached test; no local amplitude quotient assumed. Products and unbounded coordinate domain justified by finite-R stationary polynomial moments/localization. The formula uses actual physical current and real time rather than conditional derivative around zero visible amplitude. In weak derivative at h=0 the coefficient is Σ_j j E[M A_j · C_w v_s]; this is an exact fixed-R coefficient only; bounded Hess fee is typically O(h) for diffusive increments and hence not necessarily smaller than the coefficient. Do not replace the finite-time integral by this derivative at frozen gap.

## 3. Remaining scale and relation to static alignment
Static s-marked imaginary triangle first allowed degree8 and central sε mark silent on movie diagonal by exact reversal. This report provides a nonlocal diagonal difference payment, at the full original five frames, without smoothness assumptions on latent conditional density. It is not a Taylor order improvement in ξ, since normalized noise-whitened increments need not be small. A sufficient relative condition for raw central signed mark of interest is
    E[M² min(1,||D||²/4)] ≤ ξ^{o(1)} p_B² J_B²
in the physical mark normalization; or use the signed integral and the remainder with the actual reached phase-area test. Neither follows from known global radial moment or high-shell gap, since D contains directly measured low b,c,e and M contains k=b+c which is itself a fixed low charge retained starting R4. In the true stationary reversible reference, the signed integral vanishes, though the positive weighted norm bound can be large, illustrating why this estimate alone is not useful for critical signed suppression. Joint nonlinear marks/history products remain a distinct debt, as in prior C_o+D_o covariance decomposition. No actual physical samples, protocol alterations or gate change.
