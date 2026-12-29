# Actual conditional-centered high quadratic filter: affine force cancels, but low gain and conditional-mean fees remain

Original actual M1, fixed sign, full continuous low-history same-sign filter π; no added detector observations. Y real high coordinate vector, y corresponding field. b_H,b_L actual drift, independent engineering diffusion √2 in each real coordinate. Innovation I=(dX_L−π b_L dt)/√2. Fixed symmetric Fourier multiplication M=P_H M_e P_H, ordinary pair h=Yᵀ M Y. All conditional tests use actual filter, not a clamped Gibbs law.

## 1. Exact stochastic centering

Let m=πY, δ=Y−m, G_j=Covπ(Y,b_Lj) (columns of G). Then
 dm=π b_H dt+(1/√2)Σ G_j dI_j.
Define R=δᵀMδ, v=πR, w=Varπ R, a_R=Covπ(R,b_L). Exact conditional decomposition
 h−πh=(R−v)+2mᵀMδ.
In particular Varπ h≤2w+8mᵀM C_Y M m, C_Y=πδδᵀ. This quadratic mean term is not zero even though πδ=0. The known actual bound E trace(C_Y)=O(R_scale) and E||m||²≤O(R_scale) do not imply weighted m-direction variance O(R_scale^-1); conditional covariance op≤C R_scale^-2 would suffice but is unproved. (Use R_scale for cutoff, R for centered observable.)

Random-test Kushner–Stratonovich identity for polynomial F(Y,m):
 dπF = [π L_H F+π ∂_m F·π b_H+(1/4)π Hess_m F:GGᵀ
         +(1/2)Σ Covπ(∂_m F,b_Lj)·G_j]dt
        +(1/√2)Σ [Covπ(F,b_Lj)+π∂_m F·G_j]dI_j.
This is Itô product formula first for tensor polynomials, then linear combination; cross-variation of conditional moments and m mandated. At fixed R_scale all stationary polynomial moments finite; conditional Jensen and Cauchy give finite expected terms, localize martingales before stationary expectation; require stationary full-past filter (or integrate finite-time with endpoint terms). G genuine innovation gain, not state covariance transport surrogate.

Apply to F=R, noting ∂_m R=−2Mδ, Hess=2M and πδ=0:
 dv=[2π δᵀM(b_H−π b_H)+2Tr M−(1/2)Tr MGGᵀ]dt+(1/√2) a_R·dI.
Nonzero real Fourier charge has Tr M=0. For F=R², ∂_m R²=−4R Mδ, Hess=8(Mδ)(Mδ)ᵀ+4RM. Subtract d(v²), including quadratic variation (1/2)||a_R||². Exact stationary centered variance balance is
  0 = 4 E Covπ(R,δᵀM(b_H−π b_H))
      +2 Eπ Γ_H(R)−(1/2) E||a_R||²
      +2 Eπ ||Gᵀ Mδ||²
      −2 EΣ_j Covπ((R−v) δᵀM G_j,b_Lj).
Γ_H(R)=4||Mδ||², expectation O(R_scale). In cancellation of Hess terms the cross term from R² splits R=(R−v)+v; −2v Σ Covπ(δᵀM G_j,b_Lj)=−2v Tr(MGGᵀ) cancels both v trace terms. The additional first positive adaptation variance and final mixed third-centered covariance are indispensable; no sign follows from −||a_R||² alone. If C_Y op≤CR_scale^-2 and actual trace gain E||G||F²≤CR_scale³, then Eπ||GᵀMδ||²≤CR_scale, but such op bound and last mixed fee remain unproved.

Any affine forcing a(X_L) in actual b_H cancels exactly in b_H−πb_H, including pure-low quartic −(u/6) P_H L³ and active pure-low gradient source P_Hβ_LL. Linear conditional drift −A(X_L)Y becomes −Aδ, but fixed charge anti-commutator covariance still may be positive. Recent shell trace contraction gives no weighted means or adaptation price.

## 2. Why this does not remove all affine terms in the previous augmented low-power gain

Let T=L+m_field, d=δ_field, so φ=T+d. T is known given low history, πd=0 (m_field high support). Exact centered cubic field
 J=φ³−πφ³=3T²d+3T(d²−π d²)+(d³−π d³).
Pure affine high force cancels from high drift, high quartic term in centered variance is governed by −(u/3)〈e d,P_H J〉.

Previous uncentered bulk cancellation subtracted low power gain α·b_L to remove L²H². Centered analogue choose known α'=2P_L(eT), no assumption T low supported (m is high), legitimate gain contraction. Since δ is centered, subtracting α'·b_L for variance purposes equivalent to subtracting α'·(b_L−π b_L), giving quartic difference
  −(u/3)[〈e d,P_H J〉−〈e T,P_L J〉]
  =−(u/3)∫e(d−T)J+exact projection boundary.
For second term projector mismatch includes e*T high support now; cannot simply claim prior fixed-shift boundary only when T includes m_high (P_L e m contribution may be boundary, but full (I−P_L)e m is bulk). Explicit expansion of local part:
  (d−T)J=d⁴+2T d³−3T³ d
              −[3T πd²+πd³](d−T).
The T²d² term cancels exactly. However the linear −3T³ d is now from low-gain subtraction, despite high actual affine force canceling. The final conditional mean polynomials also produce affine terms in d. Pure T³ term in original high drift canceled; this new linear is distinct. A claim of both full low-square cancellation and full affine cancellation without residual pricing is false. If instead compare with α=2P_L(eL), bulk mismatch m terms remain. Choosing α'=0 avoids all artificial linear terms but loses low-square cancellation. Gain cost E||α'||²≤C(E||L||²+E||m||²)=O(R_scale), while conditional m coupling and projector bulk still unpaid. In centered variance balance gain-square adaptation can be completed on a_R, at cost ||α'||², but stochastic centering terms above are not automatically included in this square.

## 3. Concrete next needed prices

To recover desired h variance from centered R need both E w=O(R_scale^-1) and E mᵀM C_Y M m=O(R_scale^-1), or a signed joint cancellation exploiting cross term; separate trace information does not suffice. In R balance need true signed covariance of remaining physical projected nonlinear/linear source with R and additional adaptation combination ≤O(R_scale) or absorbable positive damping (κ∼R_scale²). Centered high affine forcing is gone exactly, but low gradient gain may recreate a linear test, and original full conditional mean is genuinely stochastic. No true active conditional Gaussian assumption or new acquisition/confirmation. Gate D unchanged.
