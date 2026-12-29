# Resummed actual conditional high variance: a signed outer-surface component without Gaussian Wick or exact rotational isotropy

Original passive Gibbs at physical size R, u_R=R/3, K_x=9|x|², possibly negative r_R. Use actual low/high conditional split H of safe high modes as a mathematical projection, not a change to sharp physical outer cutoff. Q strictly low-measurable here. This is a distinct conditional-variance contribution in the high mixed Hodge ledger, not the total source; condition r_R≥−R² and prior radial-tail envelope are kept explicit, not asserted for an unverified critical trajectory.

## 1. Exact conditional Helffer–Sjöstrand identity resums higher moments

Given low X_L, μ_H true interacting conditional Gibbs with Hess_H≥cR²>0. A1,H=−L_H+Hess_H U. Use complex real-unitary Fourier differential convention dX_p, ar X_p=X_-p. Actual Hodge covariance identity (use Hermitian pairing, conjugate first operand):
    Cov_H(X_x,F)=〈d bar X_x, A1,H^-1 d_H F〉_H
for high x, F=(φ²)_{q−x}, q fixed retained low. The complex linear basis vectors have norm1. Product differentiation gives d_H F=2 Σ_{p∈H} X_{q−x−p} dX_p. The p=−x term is exactly the constant low factor 2 X_q d bar X_x. Consequently for ANY low-measurable Q,
    E[X_x(φ²)_{q−x}Q]
      = E_L Q [ m_x E_H F
           + 2 X_q v_x(L)
           + 2 Σ_{p∈H,p≠−x}〈d bar X_x, A1,H^-1(X_{q−x−p} dX_p)〉_H ],
where m_x=E_H X_x, v_x(L)=E_H |X_x−m_x|². All sextic/tadpole interactions are resummed in actual conditional susceptibility; neither Gaussian covariance nor independent modes assumed. Correct signs/charges: derivative of φ² at p gives q−x−p, diagonal p=−x giving q. No differentiation of Q because it is strictly low. For Q=s_J P_C with high dependence, extra conditional derivatives/covariances must be retained; do not apply this reduction unchanged.

Conditional variance satisfies exact pointwise bounds
    1/(K_x+r_R+(u_R/2)E_H Z) ≤ v_x(L) ≤ 1/(K_x+r_R),
using actual variance=〈e,A1,H^-1e〉, Rayleigh Cauchy lower and A1,H≥diag(K+r_R) inverse upper. Z=Σ|X_k|² full field. This diagonal is genuinely positive and v_{−x}(L)=v_x(L) exactly (complex conjugates) irrespective of realized low field or rotational invariance.

For the off-diagonal term with G_x=Σ_{p≠−x}X_{q−x−p}dX_p, define ā_x=K_x+r_R+(u_R/2)E_H Z and R_x=A1,H dbar X_x−ā_x dbar X_x. Then the diagonal coordinate pairing with G_x is zero, and exact offdiagonal source is
    〈dbar X_x,A1,H^-1 G_x〉 = −ā_x^-1〈R_x,A1,H^-1 G_x〉.
R_x contains actual nonzero-charge Hess columns plus centered Z on a single row. The scalar fluctuation cannot directly enter G_x without inverse mixed feedback. A global inverse gap yields only a coarse absolute bound; its directional signed pairing is still unpaid.

## 2. Quantitative weighted conditional diagonal at the sharp outer surface

Take one fixed low q and Q=p X_-q with real p≥0 (separate sign p for other rows). Set P_q=E S_q, S_q=|X_q|², and w_x=E[S_q v_x(L)]/P_q. Thus w_x is deterministic positive and even under x→−x; conditional variance of complex conjugate equal pointwise. Weighted Jensen and tower give
    (K_x+r_R+(u_R/2) E[S_q Z]/P_q)^-1 ≤ w_x ≤ (K_x+r_R)^-1.
Actual prior radial Lyapunov envelope under original r_R≥−R² (includes passive g=0) gives P(Z/R≥z)≤65 exp[−.01 R³(z−40)] for z≥40. Actual weighted Fisher global bound P_q≥c R^-2 under bounded scaled r_R and E Z=O(R); it follows from coordinate score IBP (ordinary low variance need not be convex). Split at Z=41R, S_q≤Z. Exponentially small remaining weighted tail divided by P_q is o(R), so E[S_q Z]/P_q≤(41+o(1))R. On fixed-width outer strip |x|=R+O(1), assuming scaled r_R bounded, this implies
    R² w_x ∈ [ 1/(9+r_R/R²+41/6+o(1)), 1/(9+r_R/R²+o(1)) ].
No isotropy of w_x used; only its evenness and true weighted bounds.

To isolate outer cutoff analytically, split the reference high primitive with a smooth radial taper χ(i/R), zero below a safe annulus (within actual conditional H support) and identically 1 near outer radius. Actual physical cutoff 1_{i∈B_R} unchanged. This avoids a spurious inner hard boundary in the split. Smooth taper is a mathematical partition of unity only; its complementary low/intermediate piece must be retained. For high mixed primitive m_j=m_{x−j,j}, leading common m0(x) is even and negative near outer. In complete symmetric shell, first-order difference m_jχ(x−j)−m_kχ(x−k) is odd in x; weighted by even w_x cancels exactly. Second derivative uniform bounds and w_x=O(R^-2) give O(R^-1) bulk. Both shifts in the fixed-width outer loss layer see taper=1.

Let α_x=|m0(x)| w_x and mabs_R=18/(18+3m_R/R²) (bounded positive for analytic reference m_R/R² bounded). Work in x variable, so every w_x is physical/retained: write L_j={x∈B_R: x−j∉B_R}, the inside missing strip. Its geometric loss #L_j=πR²|j|+O_j(R) by the same lattice translation proof in tirg_actual_sharp_uv_nonlocal_surface. The complete sum now runs over symmetric retained B_R with smooth taper χ((x−j)/R); no fictitious variance outside the cutoff. Taper χ and all its shifts are zero away from the safe region, and equal 1 on L_j/L_k. The first-order bulk term is odd and cancels against w_x even; subtracting the missing negative m0 terms gives a POSITIVE contribution from the α difference below. Without assuming isotropic α, elementary positive bound
    Σ_{L_j} α_x−Σ_{L_k} α_x ≥ (min α over strips) #L_j − (max α over strips) #L_k
gives
    liminf [Σ_{L_j}α−Σ_{L_k}α]/mabs_R
      ≥ π liminf ( |j|/(9+r_R/R²+41/6) − |k|/(9+r_R/R²) ).
This is positive whenever the expression is uniformly positive. Under r_R/R²≥−1 bounded above, a simple sufficient strict geometric ratio is |j|/|k|>1+41/48≈1.854167. Thus e.g. sqrt5/1 and sqrt8/sqrt2 satisfy, while sqrt5/sqrt2 or sqrt8/sqrt5 not decided by this coarse bound. For the j−k mask difference it certifies a strictly positive outer contribution of the **resummed positive conditional diagonal** for such pairs, order P_q times mabs_R in the original weighted sum, before physical u_R. It does not assume exact angular invariance of high variance or rely on bare SD coefficient. The diagonal already contains all conditional tadpole and connected corrections to that single variance.

## 3. Scope and remaining true cancellation

This is only the low Q=p X_-q, true high conditional diagonal term of a mixed primitive ledger. Conditional mean m_x E_H F and all off-diagonal A1,H^-1 responses can have competing signs. Low–high Schur reaction, actual high score-dependent Q terms, and complementary source partitions are still present. Hence no assertion that the full nonlocal |k| operator survives, nor that it cancels. The quantitative positivity is conditional on the existing actual radial envelope and high safe split; neither new field calibration nor R-uniform physical critical path is inferred. This gives a concrete next question: do conditional mean and offdiag weighted trace exactly cancel a strictly signed resummed diagonal surface, rather than treating all connected six-point terms as negligible? No data or confirmation opened. Gate D remains open.
