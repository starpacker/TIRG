# Actual M1 growing-tail: combined conditional force variance/current transport and charged thermal Ward

Original fixed-drive continuous stationary M1, same original hard Fourier cutoff, nonzero fixed detector charge k, true actual stationary current v=b−∇logρ. No new physical data. Retain earlier j=0 mass-free virial and the exact nonsingular square in fn_tail_actual_growing_moment. This derives a new weighted signed target that does not require whole current L². It does not establish the normalized detector tail.

## 1. Exact conditional force response: the restoring variance and current must be kept together

Use T=|X_k|=t>0, S=t², x=S/P, m_j=E x^j, r_j=m_{j+1}/m_j, m₁=ES/P. Fix the phase by translation to X_k=t real; write φ=2tc+y, c=cos(k·r), y excludes ±k, B=c²−1/2, Θ=yc+tB and G=||Θ||². Define the actual conditional radial force

  F_y=(u/6) Re(y³)_k−σg Re(|∇y|²)_k,
  A(t,y)=u G+F_y/t−4σgK_k Re y_{2k}.

The exact real radial drift before conditional expectation is

  b_k^r=−t[K_k+r+(3u/8)t²+A(t,y)].

The actual density score s=b−v satisfies, on phase-fixed x=t, ∂t logρ=2 Re s_k (engineering complex normalization). For any smooth integrable H(t,y), conditional differentiation therefore gives

  ∂t E[H|t]=E[∂tH|t]+2 Cov(H,b_k^r|t)−2 Cov(H,v_k^r|t).

This is a true active conditional derivative, not a stationary Gibbs identity. In particular,

  ∂t E[G|t]=t/4+(1/2)E Re y_{3k}|t
       −2u t Var(G|t)−2 Cov(G,F_y|t)
       +8σgK_k t Cov(G,Re y_{2k}|t)−2 Cov(G,v_k^r|t).

The negative u t Var(G) is the actual thermal readjustment contribution, not a nonnegative stiffness. More importantly, the three force covariance classes can be combined **before taking any norm** into the single exact equation

  **∂t E[A|t]=u t/4+(u/2)E Re y_{3k}|t−E F_y|t/t²
                   −2t Var(A|t)−2 Cov(A,v_k^r|t).**

Indeed ∂t G=2〈Θ,B〉=t/4+(1/2)Re y_{3k}, F_y and y2k independent of t at fixed y, and Cov(A,b_k^r) = −t Var(A). Thus all covariance cross terms among cubic force, thermal square, and ordinary active force are included in Var(A), not guessed independent. The current term may cancel part of this variance; bounding it in absolute value loses that possibility.

## 2. True growing tilt transport: an exact weighted signed susceptibility criterion

Let P_j be the true measure tilted by x^j/m_j, and define the monotone likelihood tilt transport kernel on normalized power

  W_j(x)=Pr_j(X>x)−Pr(X>x)≥0,   ∫ W_j dx=r_j−m₁.

Positivity follows because x^j is increasing. For conditional scalar a(x)=E[A|t=sqrt(Px)], total expectation under this tilt gives Δ_j a = ∫ W_j a'(x)dx. This holds by ordinary integration by parts first on compact positive intervals, with endpoint terms retained. For the combined response below take the improper signed limit; alternatively require absolute integrability termwise as part of a proposed one-sided criterion. No assumption of a uniform density lower bound used. Endpoint moments of A are finite at fixed R (near t=0 the inverse t is integrable in two real coordinates, as in the earlier report), so choose cutoff endpoints as follows: at infinity W_j≤Pr_j(X>x), and a nonvanishing |a|W_j along all large x would force ∫|a|p_j≥c∫p_j/Pr_j(X>x)=∞. Near zero W_j≤Pr(X≤x), whose logarithmic derivative gives the same contradiction to baseline integrability. Thus sequences of endpoints with vanishing boundary products exist. Actual conditional score differentiability is the same finite-box local/distributional derivative used in fn_history_low_mode_moments.

With T_rem(x)=P E[A|t], exact derivative and transport give

  E_j T_rem−E T_rem = (uP²/8)(r_j−m₁)−P² ℐ_j,
  **ℐ_j = ∫ W_j(x) [ Var(A|t)+Cov(A,v_k^r|t)/t
                     + E(F_y|t)/(2t³)−u E(Re y_{3k}|t)/(4t) ] dx.**

Combining with the earlier j=0 centered virial yields

  **(uP²/2)(r_j−m₁)−P² ℐ_j = j/r_{j−1}−p(0).**

This recovers the full original self quartic slope uP²/2: the first square retained 3uP²/8 and its direct t derivative contributes uP²/8 under transport. The true remaining normalized tail debt is one **signed** integral, not a pointwise log-concavity hypothesis or a full current norm. If separate pieces are singular, define ℐ_j by this exact combined transport limit rather than subtracting infinities.

For example sufficient actual bound at j=ceil(log R)−1 is

  ℐ_j ≤ δ(u/2)(r_j−m₁)+(u/2)b_R+γ_R/(P² r_{j−1}),    δ<1,

where b_R≥0, γ_R≥0. Then

  (1−δ)(uP²/2)(m_{j+1}−m₁m_j)
      ≤(uP²/2)b_R m_j+(j+γ_R)m_{j−1},

and for y=||x||_{j+1},

  (1−δ)(uP²/2)y²
      ≤[(1−δ)(uP²/2)m₁+(uP²/2)b_R] y+j+γ_R.

Thus m₁+b_R+sqrt((j+γ_R)/(uP²))=o(log R) is sufficient; no m₂, 2j moment, bare mass, or total current L² required. The transport kernel W_j is not the original μ probability weight: W_j/w may be large where the marginal density is small. A conditional slope bound or direct signed transport estimate is needed, not conversion of an unconditional Fisher norm.

For G alone, integrating its derivative above makes the actual variance cost explicit. Since the corresponding t-coordinate survival difference W^t_j(t)=W_j(t²/P) satisfies ∫ W^t_j(t) t dt=P(r_j−m₁)/2, if the W_j-weighted mean of u Var(G|t) in this t dt weight were <3/8 with suitable margin, that portion would consume only a fraction of the earlier retained self quartic. Actual F_y, phase harmonic and current pairings still must be included. Even a conjectured high-pair Var~O(R^-1) needs the correct constant and the low/intermediate contribution; not enough by order alone.

## 3. Exact high-square decomposition: fixed-charge interface and charged thermal Ward

Take a deterministic analytic high split H at radius a in a fixed length-Θ(R) safe band, y=H+L' with L' excluding ±k. For R large H excludes ±k and ±3k. In original phase θ=arg(X_k), c=cos(k·r+θ), write

  G = ||Hc||²+2〈Hc,L'c+tB〉+||L'c+tB||²,
  ||Hc||² = (1/2)Z_H+(1/2)Re(e^{−2iθ} h_{2k,H}),  h_{q,H}=(H²)_q.

The tB high cross vanishes identically because cB=(cos3(k·r+θ)+cos(k·r+θ))/4. Also ∫H L'=0; only 2k shift remains in 2∫H L' c². Thus G_interface=∫H L' cos(2k·r+2θ) obeys pointwise

  |G_interface(a)| ≤ C Σ_{||p|−a|≤2|k|}|X_p|².

Average analytic radius over the fixed safe band: average interface ≤C Z/R. Actual quartic volume-tail result under j-growing tilt proves E_jZ=O(R), same baseline. Summing the two costs and choosing a deterministic analytical split (or averaging them) yields

  **|Δ_j G_interface| ≤ C.**

No original cutoff or physical observations changed. This is a genuine payment of the inner analytic fixed-shift boundary at coarse physical scale; if P logR→∞ it is o(P logR), otherwise not. The physical outer-edge and residual low/intermediate part ||L'c+tB||² remain.

### True high charge Ward, not only diagonal mass

For q=0 or q=2k define high-only Fourier quadratic

  A_q=Σ_{p+p'=q, p,p'∈H} X_p X_{p'}/(K_p+K_{p'}),   h_q=Σ X_pX_{p'}.

Let N=−u P_R φ³/6+σgβ. The exact actual polynomial generator gives

  LA_q=C_q−T_q,
  T_q=h_q+B_q,
  B_q=2r A_q−2Σ_{p+p'=q} X_p N_{p'}/(K_p+K_{p'}),
  C_0=Σ_{p∈H}1/K_p, C_{2k}=0.

The diffusion trace drops for nonzero q, since Γ(X_p,X_p')=δ_{p,−p'}. This reduces to the already-proved diagonal high thermal Ward when q=0 (A_0 is its inverse-kinetic observable divided by 2). For any low-coordinate test F, Γ(A_q,F)=0 and exact stationarity gives

  E[F T_q]=C_q E F+E[A_q v·∇F].

Now use F_j=x^j/m_j for q=0 and F_j=(x^j/m_j)e^{-2iθ} for q=2k. For j≥1 the charged weight is the polynomial S^{j−1} conj(X_k)²/(P^j m_j); no hidden angular singularity. Since v_S=2Re(conj X_k v_k) and v_θ=Im(conj X_k v_k)/S,

  C_{j,0}=(j/P)E_j[A_0 v_S/x],
  **C_{j,2k}=E_j[e^{−2iθ}A_{2k}(j v_S/(P x)−2i v_θ)].**

Translation and inversion invariance of actual fixed-sign drift and stationary law imply E[v_k|X_k]=0: radial component by exact stationary zero flux, angular component by reflection at phase-fixed t. Therefore A_q can be replaced by A_q−E[A_q|X_k] in those actual pairings. For charged j=0 use smooth radial cutoff e^{-2iθ}χ(S/δ), then define C_{0,2k}=lim_{δ→0} E[A_{2k}v·∇F_{0,δ}] by the exact Ward and dominated convergence of E[F_{0,δ}T_{2k}]. No angular cutoff derivative discarded or unproved absolute integrability claimed. C_{0,0}=0.

Combining true charged and diagonal mass terms,

  **Δ_j G = (1/2)(C_{j,0}−Δ_j B_0)
       +(1/2)Re[C_{j,2k}−C_{0,2k}−Δ_j(e^{−2iθ}B_{2k})]
       +Δ_j ||L'c+tB||² + O(1).**

The paired current cost is focused on the true detector k row, not global EPR:

  |C_{j,2k}|≤ 2(j+1)/sqrt(P)
      E_j[|A_{2k}−E[A_{2k}|X_k]| |v_k| /sqrt(x)].

Likewise diagonal with j alone. The actual high A_q has |A_q|≤C R^-2 Z_H by physical kinetic denominator, so the physical tilt energy controls its ordinary size O(R^-1); but the joint current expectation above and B_q correcting terms are not determined. Reflection does not kill angular current: Im(e^-2iθ A_2k) and v_θ are both odd, their product may be nonzero. Hence scalar thermal Ward alone cannot give the Θ² centered bound. This yields an exact growing-tilt charged extension and inner-interface payment, without invoking moment 2j or full current L².

## 4. Why the quartic-action tail and tilt entropy cannot yet pay the missing centered response

The actual density tilt f_j=x^j/m_j satisfies H(P_j|P_0)=jE_j log x−log m_j=O((logR)²) at finite-power original normalization, by the true energy envelope. Its exact relative Dirichlet/Fisher price under stationary symmetric part is

  E_j||∇ log f_j||² = (2j²/P) m_{j−1}/m_j.

Actual Markov evolution dissipates this entropy, with stationary current dropping from entropy derivative. But because f_j depends only on the true low amplitude, the hidden conditional law given X_k is exactly the same under both P_j and P_0. The shift of G means is therefore exclusively a between-low-amplitude conditional mean shift, not bounded by high conditional equilibration or an initial hidden conditional entropy. The path force-action bound prices a global positive integral and supplies no centered negative deviation of G.

A valid one-sided entropy sufficient condition would be a true centered law for G:

  E_jG−EG ≥ −[H(P_j|P_0)+log E exp(−a(G−EG))]/a.

For example an actual sub-Gaussian lower-tail proxy s_R=o(P), valid up to a≈log R/s_R, would give o(P logR) via H=O(log²R), consistent with tail target. Alternatively one a≫logR/P with centered log mgf=o(aP logR) suffices. No such centered bound follows from Q4/R² upper volume exponential concentration; it is an independent actual physical response requirement.

As an algebraic obstruction to that inference (not actual stationary M1), use legal high Fourier p,q with p+q=2k, p,q independent and both ≈.6R, y has these conjugate mode pairs with amplitudes ±sqrt(R/4). Changing relative pair sign keeps Z_y=R and Q4_y identical (zero-charge contractions only), while Re(y²)_2k changes by R and G by order R. Choose two low powers x=1/2,3/2 and correlate the sign so higher x has smaller G. The two configurations have all global quartic envelope orders; the x^j tilt as j→∞ selects the lower G, giving Δ_j G=−Θ(R) with tilt entropy ≤log2. Not a physical invariant-law example; it shows exactly why volume upper tail plus entropy alone cannot pay the signed centered square.

**Status:** actual combined radial variance/current transport identity, exact charged high kinetic Ward, O(1) movable inner-boundary growing-tilt cost, and entropy criterion are proved. Remaining physical debt is the genuine charge-matched weighted current and high/low force corrections, or the full signed ℐ_j transport. No actual normalized detector tail, Gate D, new simulation or acquisition.
