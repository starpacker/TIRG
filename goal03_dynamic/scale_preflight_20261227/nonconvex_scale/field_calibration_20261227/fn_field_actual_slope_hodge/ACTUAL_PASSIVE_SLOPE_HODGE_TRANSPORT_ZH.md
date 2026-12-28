# True finite-u pure J² slope：闭 2-form 的 conditional lift、低热输运与实际 marginal curl

Original actual passive quartic Gibbs μ, engineering D=1 (general D factors can be restored consistently), no Gaussian substitution. Actual weak pure J current j=VJ−∇sJ, divμ j=0, physical first score sJ. Actual b,c power slope a1 as in tirg_weak_movie_time_order. This is true passive stationary weak coefficient, not full fixed-drive u=1 movie or critical Gate D. No integrations.

## 1. Weighted Hodge and explicit low physical curl

Set f,g measured b,c powers (centered/normalized if desired), W=f∇g−g∇f. True slope a1=〈sJ j,Π_sol^μ W〉. Weighted exterior d and adjoint δμ, A_k=dδ+δd nonnegative on k-forms, define on closed form domain. For B=A2^-1 dW homogeneous inverse (or finite-R inverse when available), δμ B=Π_sol W and
 ||A2^-1/2 dW||≤||W||.
This uses standard closed differential complex / partial isometry, no uniform low scalar gap. On contractible finite-dimensional domain with true positive smooth confining density, harmonic vector issue excluded by weighted exactness/cutoff; otherwise interpret inverse on closure relevant range (gradient/solenoidal subspaces defined via form closure). All identities first smooth bounded core, extend when displayed form products integrable.
Then
 **a1=〈d(sJ j),B〉, d(sJ j)=dsJ∧VJ+sJ dVJ.**
dW=2 df∧dg, finite radial measured index planes. Actual pure J VJ=−2P(φ Kφ), dVJ_{ij}=2(K_i−K_j)∫φ e_i e_j (orientation chosen consistently). Thus measured b,c block of dVJ contains exactly hidden Fourier charges b±c, regardless u1 interaction. For radial powers, contraction with df_b∧dg_c proportional (K_b−K_c)∫φ e_{∇f_b} e_{∇g_c}, explicit two neutral low triads.
But B=A2^-1dW full actual Witten transport (A2=−L I+Hess U B+B Hess U), quartic Hess couples index planes and field coefficients; ds∧V also contains genuine high physical source. Bare curl finite low support does NOT mean full slope depends only finite low modes.

Useful Gaussian algebra trial (not Gaussian law assumption): B0=dW/[2(q_b+q_c)] at Gaussian rate q, since dW degree2 low indices and OU+curvature gives that eigenvalue. Actual A2 B0=dW+R (true drift/Hess residual). Then a1=〈d(sj),B0〉−〈d(sj),A2^-1 R〉 when defined. δμ(df∧dg)=−(Lf)dg+(Lg)df for disjoint power gradients cross Hess zero. Thus leading B0 pairing equals actual two-power force/current term including ds wedge, not simply static triad; R not automatically high centered.

Naive high 2form index gap requires K_H+r_R safe for HH, but H/L index curvature sum needs stronger K_H+2r_R positive if low mass nonconvex. Even there quartic off-block Hess scale R² not small, and low form norm may depend low gap. Below avoids this unnecessary index-block assumption.

## 2. Exact closed low 2form lift (no high tensor gap)

Split retained L,H, P conditional high expectation given L (actual passive all-rest, no slow assumption), μ_L true low marginal. W initially low-only vector (camera test). Let Z=A2_eff^-1 d_L W in actual marginal homogeneous form, where A2_eff is weighted low Hodge Laplacian of μ_L. Z is closed: d_L Z=0 because exact-source inverse commutes d, d²W=0. Then δ_L Z=W_L^s=Π_sol^{μ_L} W (actual arbitrary low support).

Lift Z to full 2form (only L indices, coefficients low). Let s_cond=∇_L log ρ(H|L) (not static physical score), centered conditionally. With standard contraction ι_s Z index i=Σ_j s_j Z_{ji},
 dZ=0, δμ Z=δ_L Z−ι_{s_cond}Z.
Important exact codifferential transport: for arbitrary full form Y, conditional expectation of LOW-index components of δμ Y equals δ_L of conditional low-index form expectation. High divergence integrates0 under true conditional ν, and low conditional score cancels derivative-of-mean. Hence for compatible Y,
 〈dW−A2μ Z,Y〉=〈W,δμY〉−〈δ_L Z−ι_s Z,δμY〉
 =〈ι_s Z,δμY〉,
because W−δ_L Z is low marginal gradient, orthogonal to δ_L of all low forms. Thus
 **R_Z=dW−A2μ Z=d Vcorr (weak), Vcorr=ι_{s_cond} Z**, 
 **B=Z+A2μ^-1 d Vcorr**,  ||A2μ^-1/2 R_Z||≤||Vcorr||.
Consequently exact
 **Π_sol^μ W = lift W_L^s−Π_grad^μ Vcorr.**
This avoids high tensor coercivity completely, but requires actual conditional score contraction norm/weak pairing:
 ||Vcorr||²=E Σ_i Z_{·i}^T Covν(s_cond) Z_{·i}.
For general low Z, energy identity of lift also
 〈Z,A2μ Z〉=〈Z,A2_eff Z〉+||Vcorr||²
because d low and conditional score mean0. Extra conditional positive metric, not merely marginal Hodge. Closed residual above is sharper than generic Schur estimate. If Vcorr not separately L², interpret weak form under justified compatible pairings; finite-R polynomial confining tests with derivatives must pay domain, no uniform inverse asserted.

## 3. Slope exact scalar conditional correction, avoids Z norm

Actual second log-density score w solves Lw=j·∇sJ (constant irrelevant), so A w=δμ(sJ j), Π_grad(sJ j)=∇w, homogeneous bound ||∇w||≤||sJ j||. Then
 a1=〈Eν[sJ j_L],W_L^s〉−〈∇w,Vcorr〉.
As Vcorr low conditional centered, pairing involves covariance of low gradient of w with s_cond. Conditional derivative
 ∂_j P∂_i w=P∂_{ji}w+Covν(∂_i w,s_cond,j).
Antisym Z kills Hess w, low IBP yields
 〈∇w,ι_s Z〉=〈δ_LZ,P∇_Lw〉=−〈W_L^s,Covν(w,s_cond)〉
using P∇_L w=∇_L Pw−Cov(w,s_cond), marginal W_s solenoidal. Thus
 **a1=〈Eν[sJ j_L]+Covν(w,s_cond), W_L^s〉.**
This is exact true marginal second-order current, not new approximation. In passive conditional s_cond=−∇_L U+Eν∇_L U (engineering), true conditional Stein transfer gives
 Covν(w,s_cond·W_L^s)=−Eν W_{W_L^s}·∇_H w,
W physical conditional Poisson gradient, unchanged by common X/ψ coordinate scaling. Hence actual high correction exactly scalar high gradient of true second score paired low transport. No need arbitrary high tensor inverse, no low Hessian derivative of reached q introduced. A direct derivation uses marginal solenoidal lift and scalar Poisson; consistent with closed-form identity. Remaining signed price in actual sJ,j,w still may be polynomial large; ∥∇w∥ alone global not Jp.

## 4. Audit effective Hessian transport metric and 2form extension

tirg_effective_hessian_transport_metric/REPORT_ZH.md exact: in physical normalized ψ, V=R³, Hess quartic block B PSD. Conditional W_v solves D1 W=B_HL v, energy E W B_HL v. Block PSD on(v,−W) gives E v B_LL v−E W B_HL v ≥E[V^-1||∇W||²+W a_H W]≥c E||W||². Thus Hess Ueff−a_L rigorously pays conditional high W transport even arbitrary low gradient. Engineering marginal Bochner correct factor R²; fixed measured marginal score Fisher E(∂Ueff,eng)²=E Hess(ii)≤R² E U_ii, using covariance negative. Bounded finite-camera test W projection q solves L_eff q=div W, ∇q norm≤||W||, L_eff q≤C R, hence actual W_{W_L^s} norm O1 without support assumption. This price applies to bounded smooth detector tests; raw powers require their actual moment norms. Actual passive only.

Extend to low antisym Z columns v_i=Z_{·i}. Marginal Witten A2 curvature on antisym 2form with norm half-Frobenius is Tr(Z^T Hess_eff Z), i.e. exactly sum of column metrics. Thus
 **Σ_i E||W_{Zcol_i}||²≤C[R^-2〈Z,A2_eff Z〉+||Z||₂²]**
using a_L bounded negative floor physical. For closed exact Z, energy≤||W||², but ||Z|| may still need actual low spectral bound. Conditional score contraction weakly
 〈Vcorr,Y〉=−Σ_i E W_{Zcol_i}·∇_H Y_i,
where v_i low-dependent allowed at fixed x. Thus correction can also be priced by tensor transport × mixed Hess w; scalar identity §3 usually better (no ||Z||). Score covariance itself is V Var F=E W B_HL, not the positive effective Hess remainder which pays W; cannot infer ||Vcorr|| uniform solely from this metric.

Concrete finite-R exterior gap without scalar low gap: Hess Ueff,eng≥K_L+r_R I. Antisym 2form curvature eigenvalue floor sum of two distinct lowest coordinates, at least 9+2r_R (only one zero mode). Hence A2_eff≥9+2r_R when positive, giving ||Z||²≤||W||²/(9+2r_R). This can apply original R3 positive mass or independently specified finite R centers where r_R>−4.5; do not assume uniform critical r_R~−cR². Even if tensor W shape paid, still actual source amplitude needed.

## 5. What remains physical

Exact slope low source includes measured hidden triad dVJ but conditional current E[sJ j_L] may depend on other low variables and all-high propagation. Closed lift isolates true high correction as conditional W transport with ∇_H w; low score projection odd hidden modes (including zero) not safe high, as previous pair symmetry. Uniform O1 transported test shape is helpful, but to compare pure J² vs independent physical Jp need relative signed overlap of actual low score/current and actual high second-score gradient, not global EPR or simply dVJ support. This is actual finite-u weak slope, not proof finite h or uniform Taylor order, critical scaling, or Gate D.
No physical integrations.
