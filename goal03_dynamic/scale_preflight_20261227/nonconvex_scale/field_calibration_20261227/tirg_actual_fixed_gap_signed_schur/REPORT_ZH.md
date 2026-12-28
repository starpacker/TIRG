# 原 M1 真非高斯弱响应：固定帧距有号两功率传播的 current–odd resolvent 分离

Original actual passive Gibbs μ, finite Galerkin u>0, engineering D=1 (D displayed for algebra). A=−L≥0 reversible, P_t=e^{-tA}. Pure-J physical first solenoidal current j=V_J−D∇s_J, div_μ j=0. Scalar physical score e may be s_J (pure JJ), s_p (independently normalized odd potential gradient probe), or e=s_J−αs_p (actual calibrated residual; α fixed independently, not by arrow). Assume parity involution ℛ under which j(ℛX)=−ℛ j(X), and e odd. f,g actual parity-even low-camera power or bounded smooth detector tests. No fixed-drive uniform Taylor assumption; all coefficients at actual interacting passive base.

## 1. Exact physical signed-resolvent coefficient including stationary endpoints

Let w_e solve L w_e=j·∇e. For true linear native drift perturbation the actual first log-score is s, second log-score coefficient w (mixed Jp is w_e=∂p s_J). Stationary density ρ and ground-state similarity U f=(ρ/μ)^{1/2} f give the generator with fixed μ inner product:
 −U L_{active}U⁻¹ = A + [½L ℓ + D/4 |∇ℓ|²] − v·∇ − ½ div_μ v,
 ℓ=log(ρ/μ), v actual solenoidal current under ρ.
The bracket is multiplication selfadjoint, final terms skew. At first score e, define M_e=½L e (multiplication), B=−j·∇ (skew). The second mixed skew operator B_{2,e}=D∇w_e·∇+½ Lw_e. All change-of-density endpoint factors are e^{ℓ/2}. For even f,g at real z>0 set u=(z+A)⁻¹ f, v_z=(z+A)⁻¹ g; odd resolvent R_o(z) is (z+A)⁻¹ restricted to scalar odd sector. The signed correlator Laplace coefficient is the coefficient of J² for e=s_J or Jp for e=s_p in ∫₀∞ e^{-zt}(〈f,P_t^active g〉_ρ−〈g,P_t^active f〉_ρ)dt. Formal derivatives justified on finite-R smooth localized form core and by actual score/semigroup differentiability; for unbounded f,g require the known moment regularity. Expand resolvent and endpoints. Pure symmetric and two-skew/two-symmetric terms cancel in the signed difference. The surviving coefficient is
 C_e(z)=−2〈u,B_{2,e}v_z〉
    +2[〈M_e u−e f/2,R_o B v_z〉−〈B u,R_o(M_e v_z−e g/2)〉].
For the cross Jp term the independently gradient p changes the symmetric operator and endpoint, but not the first solenoidal j. Exact product rule
 R_o(M_e u−e f/2)=−e u/2−D R_o(∇e·∇u).
Using B*=−B, the direct multiplication terms are −〈u,(e B+B e)v_z〉. Since Lw_e=j·∇e, the scalar terms in −2B_{2,e}−(e B+B e) cancel, leaving the true density-weighted second current k_e=e j−D∇w_e, div_μ k_e=0. Thus
 **C_e(z)=2〈u,k_e·∇v_z〉
 +2D[〈∇e·∇u,R_o(z)(j·∇v_z)〉−〈j·∇u,R_o(z)(∇e·∇v_z)〉].**
No independent stationary boundary omission, no Gaussian substitution, no omission of odd propagation. At large z, z² C_e(z)→2〈f,k_e·∇g〉, the actual slope from marginal Hodge. The second term is dynamic odd-sector memory. Its existence explains why bounding instantaneous slope or matching static mass/field alone cannot settle original h=.004.

## 2. Exact original finite-time inverse Laplace

Let u_a=P_a f, v_c=P_c g, P_b^o odd passive semigroup. For real time h>0, Laplace convolution identity (smooth bounded domain; use standard truncation for polynomial power observables)
 Δ_e(h)=2∫₀ʰ〈u_a,k_e·∇v_{h−a}〉 da
  +2D∫_{a,b,c≥0; a+b+c=h}
   [〈∇e·∇u_a,P_b^o(j·∇v_c)〉−〈j·∇u_a,P_b^o(∇e·∇v_c)〉] da db.
This is the signed two-time observable in actual interacting passive weak expansion for exactly the original h=.004 (and four original movie lags). It includes the true stationary density terms; no small-h expansion or replacing h by RG time. First term involves reached even Hodge fields (not necessarily finite low support). Second term is exact odd mixing through all hidden odd states, not simply a high-only memory.

## 3. Actual odd Schur split and a genuine finite-gap high-memory gain

Take actual parity-compatible conditional P=Eν[·|L], Q=1−P, safe high H passive conditional Hessian gap γ=cR² (D=1). Compress A to odd sector; A_QQ≥γ even if low odd near critical. Let C=QAP, K_z=(A_QQ+z)⁻¹, S_z=A_LL+z−C* K_z C. Actual arbitrary reached P tests have the previous inverse-curvature metric S_z≥z+A_G and S_z≥S_0+z, without a low gap. For odd F,G (actual ∇e∇u, j∇v):
 **〈F,R_o(z)G〉=〈QF,K_z QG〉+〈PF−C*K_z QF,S_z⁻¹(PG−C*K_z QG)〉.**
The first piece is true isolated centered high propagation with no low feedback. The second contains *all* high→low and low→high recirculation and can be signed. Real z>0 for Hermitian formula; analytic resolvent identity extends z with Re z>0 using bilinear (no conjugation) continuation. K_z kernel e^{-b A_QQ}, gap γ. For the direct first piece in the exact time-simplex integrand, write F_a=∇e·∇P_a f, J_c=j·∇P_c g. Then
 |∫_{a+b+c=h}〈QF_a,e^{-b A_QQ}QJ_c〉 da db|
 ≤ γ⁻¹ ||QF||_{L²(0,h;L²μ)} ||QJ||_{L²(0,h;L²μ)}.
Proof fixed b Cauchy in a, then integrate exp(−γ b). Same for swapped term. This gives genuine R⁻² direct odd high propagation price without any time derivative or assumption of constant source. Actual reached source norms are still weighted gradients, NOT automatically O(1); this is not a relative bound to Jp. The second Schur term is the genuine unresolved low odd channel; e.g. P(j·∇v)=div_{μ_L} Eν[j_L v]. The effective low source has additional signed conditional transport flux −C* K_z Q, not negligible by high gap alone. Stationary k_e term also needs actual reached test Hodge bound (earlier root metric handled bounded fixed-camera gradients only). No finite-h inference from scalar slope.

## 4. Scope

Physical linear response, exact actual u>0 and actual Fourier cutoff; no new integrations, no hidden confirmation. The identity is for signed two-time power correlators, including the actual b,c pair and original five-frame lag menu; it is not full-movie KL upper or probability comparison. It supports separate accounting of true irreversible weighted current, odd direct high retardation, and odd low return. To complete Gate D at fixed nonzero drive/critical family need bound these signed residuals relative to independent physical Jp, plus full observable/finite-drive control. No Gate D reassignment.

## 5. Independent audit and exact low source split without ∇e

Independent derivation using direct orientation score tilt and Duhamel produces same sign and factors (A_e=D∇e·∇, T=j·∇). In Laplace:
 C_e(z)=2〈u,k_e∇v〉+2[〈A_e u,R_o T v〉−〈T u,R_o A_e v〉].
For either reached u or v, exact true μ divergence and conditional projection:
 P(Tv)=div_{μ_L} Eν[j_L v],
 P(A_e u)=D div_{μ_L} Eν[e∇_L u]−Eν[e L u],  L u=z u−f.
Thus the odd low source is signed flux plus scalar reaction, with no derivative of physical residual e. In S_z negative norm the divergence is priced by G (D factors from Dirichlet); scalar reaction by z^{-1/2}, not actual low gap. Dynamic correction C* r=−D div_{μ_L} m_r, m_{r,i}=Eν[W_i·∇H r] adds actual signed low flux. High centered source form costs:
 ||(A_QQ+z)^−1/2 Q A_e u|| ≤ √D||e∇u|| + ||e Lu||/√(z+γ),
 ||(A_QQ+z)^−1/2 Q Tv|| ≤ D^{-1/2}||v j||.
Derived by testing conditional-centered r and integrating by parts, no ∇e. At real z the direct high term can combine such a form norm on one arm with (z+γ)^−1/2 L² norm of the other, or use §3 if both actual L² norms available. This is sharper than insisting on uniform high derivative of e. Need actual scaled source products, signed effective low flux, and physical independent p normalization. Does not close critical-family suppression.

## 6. Exact high instantaneous anticommutator transfer (actual source Le known)

Since 2A_e u=−(A+z)(e u)+e f−(L e)u, we can transfer a derivative off score e in the direct high loop:
 Q A_e u=−½(A_QQ+z)Q(eu)−½ C P(eu)+½ Q(e f−(Le)u).
Let K_z as above. Substitution into twice the antisymmetric direct-high bracket in §5 gives three pieces:
 −[〈Q(eu),QTv〉−〈QTu,Q(ev)〉]
 −[〈C P(eu),K_z QTv〉−〈QTu,K_z C P(ev)〉]
 +[〈Q(e f−(Le)u),K_z QTv〉−〈QTu,K_z Q(e g−(Le)v)〉].
The first piece, added to true current 2〈u,k_e∇v〉, cancels the bare full e j current exactly except for low projection products:
 **D〈v∇u−u∇v,∇w_e〉 +〈P(eu),PTv〉−〈PTu,P(ev)〉.**
Proof skew T gives −〈e u,Tv〉+〈Tu,e v〉=−2〈e u,Tv〉−〈uv,Te〉; Te=Lw_e; passive IBP for Lw_e cancels symmetric gradients. This is signed high instantaneous transfer rather than a claim of small high overlap. Remaining terms involve actual conditional coupling C, residual stationary forcing Le (known from the physical score equation div_μ V_e), and the full odd Schur term, plus true second-score gradient. It is exact for finite z>0 and inherits time convolution representation. If not splitting high/low, the equivalent full identity is
 C_e(z)=D〈v∇u−u∇v,∇w_e〉
       +〈e f−(Le)u,R_o Tv〉−〈Tu,R_o(e g−(Le)v)〉.
This directly exposes independently identified physical forcing Le and removes all explicit ∇e. It does not eliminate low hidden odd propagation; source products involving Le still need actual conditional weights. No zeroing of any term.

Equivalently define H_e(u)=e f−(Le)u, and effective tilde source \tilde F=PF−C* K_z QF. Direct block elimination gives \tilde{A_eu}=−½ S_z P(eu)+½\tilde H_e; the C* Q(eu) terms cancel. Thus the low instantaneous product cancels the complementary low bare-current term exactly, confirming the full identity above. If Le=div_μ V_e with actual residual drift V_e, then
 P H_e=Eν[e f+V_e·∇u]−div_{μ_L} Eν[u V_{e,L}].
This is effective physical low reaction plus signed flux (and actual high transport tilt). The dual metric prices divergence and z prices reaction; neither can be set to zero by scalar static calibration. Independent agent derived both fixed-gap identity and these Schur algebra signs.

The full transferred identity has an explicit original-time convolution without ∇e:
 Δ_e(h)=D∫_{a+c=h} 〈v_c∇u_a−u_a∇v_c,∇w_e〉 da
   +∫_{b+c=h}〈e f,P_b^o T v_c〉 db −∫_{a+b=h}〈T u_a,P_b^o(e g)〉 da
   −∫_{a+b+c=h}[〈(Le)u_a,P_b^o T v_c〉−〈T u_a,P_b^o(Le)v_c〉] da db.
Direct high contributions to the two endpoint convolutions are bounded by (2γ)^−1/2 ||Q(e f)||₂ ||Q T v||_{L²_t L²μ} (and swapped), hence R^-1; the forcing triple-convolution direct high part is bounded by γ^-1 ||Q((Le)u)||_{L²_t L²μ} ||Q T v||_{L²_t L²μ} (and swapped), hence R^-2. These are genuine original-time estimates at h=.004 using actual score value/known forcing rather than ∇e, although norms may grow physically and low return is not bounded by these factors. The first term still requires exact second score transport. All estimates hold without shifting the evaluation frame or calibrating with arrow data.

Finally stationary transferred term is exactly an endpoint, not an unpriced reached tensor. For real z>0,
 D〈v∇u−u∇v,∇w_e〉=〈w_e,fv−gu〉,
 since v Lu−u Lv=−(fv−gu). Its inverse Laplace is
 **D∫_{a+c=h}〈v_c∇u_a−u_a∇v_c,∇w_e〉da = 〈w_e,f P_h g−g P_h f〉.**
Proof d/da(u_a v_{h−a})=D div_μ(v_{h−a}∇u_a−u_a∇v_{h−a}); integrate by parts then a. For bounded f,g, this endpoint source U_h=f P_hg−g P_hf has exact dual norm bound ||A^{-1/2}U_h||≤√(2h)||Z||₂, where Z=½[f(X0)g(Xh)−g(X0)f(Xh)] is the endpoint test: E[Z|X0]−E[Z|Xh]=U_h by reversibility. Here A is the nonnegative generator, not the movie test. By exact stationary source equation and earlier Schur metric, this is priced by actual weighted marginal flux and conditional-centered production, not an uncontrolled gradient of reached f/g. For full bounded time-odd movie test the same endpoint proof applies with total frame interval. This is a direct actual fixed-time closure of the endpoint geometry, but remains a source amplitude bound, not relative Jp.
