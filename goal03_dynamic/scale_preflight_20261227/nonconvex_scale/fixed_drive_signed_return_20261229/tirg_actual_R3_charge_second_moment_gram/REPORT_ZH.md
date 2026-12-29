# Actual passive charge-quadratic Ritz: exact signed second generator Gram from static four-point moments

Original true passive finite-dimensional M1 at R3,r=u=1, A=−L0 selfadjoint, no Gaussian replacement or new physical integration. Fixed charge q=2b with actual basis F_{p,k}=X_p X_k, p+k=q, unordered retained pairs (23 for original R3). This provides a smaller static-data route to the signed Ritz residual matrix (raw degree8 polynomial can be reduced to true degree4 moments), and preserves actual Fourier metric.

Let G_{ij}=Eμ[F_i overline{F_j}], D_{ij}=〈∇F_i,∇F_j〉, M_{ij}=〈A F_i,A F_j〉. Distinct unordered pairs of same nonzero total charge cannot share one mode without being identical, so **D diagonal exactly** in complex unitary Fourier coordinates, including repeated pair factor2. Actual Bochner identity:
  **M_ij=E[Hess F_i : overline{Hess F_j}]
        +E[∇F_i·(K+r) overline{∇F_j}]
        +(u/2) E∫φ² δF_i/δφ(r) · overline{δF_j/δφ(r)}dr.**
Here δF/δφ is the actual field functional gradient in the retained space; complex gradient products use the original real Fourier metric. Quartic Hess U=(u/2)P_H Mφ² P_H on full physical space, so no hidden statistical replacement. First two terms known from low-order moments and diagonal for distinct pairs. Last is only static quartic correlations, not degree8 despite A F quartic.

For original A closure f=X_a X_c, g=X_b² with a+c=2b, e=b−a=c−b, the first two terms vanish exactly and δf/δφ=X_c e^{-ia·r}+X_a e^{-ic·r}, δbar g/δφ=2bar X_b e^{ib·r}. Thus
  **M_fg=u E[bar X_b X_c (φ²)_{−e}+bar X_b X_a (φ²)_e].**
Expand the two Fourier squares over exact original cutoff. Leading terms 2u(E S_b S_c+E S_b S_a) are nonnegative. Remaining are *offdiagonal true charge ±e quadratic Gram* entries (including pairs with p,−q as actual complex conjugates). This is exact, no assertion these remainders are negative or small. It points to a finite actual static Gram ledger for the signed residual, rather than computing raw degree8 absolute norms of each A F. The strict negative G_fg at q=2b obtained by actual fourth IBP can be paired with this M_fg certificate once those other charges are controlled.

## Exact block residual relation and semigroup role

Take orthogonal projection Π onto the original charge-quadratic span with true L²(μ) metric G (not Gaussian Gram). With column basis map F, A_P=G^-1 D, residual columns R=(I−Π)AF. Then
  **〈R_i,R_j〉 = M_ij−(D G^-1 D)_ij,**
a positive-semidefinite actual matrix though each offdiag can sign either way. This makes an interval on true M and G directly useful for two-sided Ritz Duhamel: original restricted semigroup raw pair error has leading h²/2 times this signed residual, and full kernel contains true Q propagation between leakage arms. The previously proved actual charge gap38 and raw absolute Ritz bound remain available; negative G_fg alone does not assign residual or time-arrow sign.

For an optional moment-only enclosure, for any vector z of coefficients, let m=z*Dz/(z*Gz) be actual mean spectral rate and λ0 the true sector floor. Scalar spectral Jensen and Taylor (f''(λ)=t²e^-tλ≤t²e^-tλ0) give
  z*G_t z≥(z*Gz)e^-t m,
  z*G_t z≤(z*Gz)e^-tm + (t²/2)e^-tλ0 [z*Mz−(z*Dz)²/(z*Gz)],
where G_t=〈F_i,e^-tA F_j〉. This is exact actual signed-pair computable via polarization with true G,D,M intervals, although may be much weaker than a full Ritz projected semigroup. Need actual offdiag signs/moments and weak mixed source T1,T2,D1 ledger; neither is supplied just by the new Bochner relation.

No claim weak J² sign at .004 or uniform critical scaling; no new physical integration, confirmation, Phase04. Gate D remains open.
