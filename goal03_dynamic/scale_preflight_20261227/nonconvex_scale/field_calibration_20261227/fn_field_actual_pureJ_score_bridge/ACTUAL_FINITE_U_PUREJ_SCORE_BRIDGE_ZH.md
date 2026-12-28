# 真 finite-u pure J score：物理质量方向、missing noise 与 projector 边界的可证联系

Original actual finite Galerkin passive Gibbs μ∝exp(−U/D), U=½ X KX+r X²/2+u∫φ⁴/24−H X0, D=1 in engineering coordinates unless shown. True interacting u>0, K=9|k|², original cutoffs. Weak independent physical source B=V_J=−2P(φ Kφ), true stationary score s_J and j=B−D∇s, divμ j=0. No Gaussian substitution in this report. Fixed h=.004 reachable even movie kernel only where legitimate. No new physical integrations, no gate changes.

Audit root tirg_pureJ_bilinear_compensation/REPORT_ZH.md: mobility tangent Qmob mean zero, s_J=2r s_C+(u/3)s_Q−2Dn s_H+s_noise+s_proj correct under score convention (n full real retained dimensions). Uniform field translation Ward removes local cubic observable response along physical field at λ=J; at passive mixed J derivative ∂_a of bare reversible response zero. Does not identify quintic/projector/noise as same physical p. Existing static field/mass compensation only controls specified scalar susceptibilities.

## 1. Actual finite-u physical parameter transport of weak active score

For any true independent passive potential parameter γ (r,u,H, local mass/field modulation, or path thereof), keep physical B fixed. L=DΔ−∇U·∇, s solves Ls=divμ B=div B−D^-1 B·∇U. Differentiate using true finite-R response domain:
 L ∂γ s −∇(∂γ U)·∇s=−D^-1 B·∇(∂γ U).
Thus exact
 **L ∂γ s = −D^-1 j·∇(∂γ U)=−D^-1 divμ((∂γ U) j).**
Centering derivative contributes only constant. Along physical calibration path dot U, same linear identity; if B itself changes, add score for ∂γ B separately. For u: source −(6D)^-1 j·Pφ³; for r: −D^-1 j·X; for uniform H: +D^-1 j0. This is exact actual finite-u extension of earlier Gaussian weak-gu current source identity; no u expansion or critical interchange asserted.
For meanzero compatible physical test ℛ, A=−L, weak η=A^-1ℛ,
 **〈∂γ s,ℛ〉=−D^-1 E (∂γ U) j·∇η.**
No derivative j or quintic gradient norm. If ℛ=Q_H ℛ high-centered under actual safe passive conditional, previous full negative norm gives ||∇η||≤C||ℛ||/R_scale (D factors retained). Thus true missing price is signed product of independent physical potential direction and actual current on actual resolvent, not general score reconstruction. Absolute ||(∂γ U)j||₂ may be polynomial large; no subpower relative Jp follows. In critical physical path r/u/H varying, must include each true coefficient and independently determined calibration, not tune by arrow.

## 2. Coordinate Ward readout is a true independent physical local mass score

Let C=Pφ²/2, M=DC=P(φ·). For nonzero camera Fourier coordinate i (real cosine/sine):
 C_i=(1/2)∫ e_i φ² is the actual physical local mass operator. Independent spatial mass modulation parameter r_i adds potential r_i C_i, so passive stationary score s_{r_i}=−(C_i−μ C_i)/D. Translation μ C_i=0 for i≠0. Therefore
 **D_C f=C·∇f=−D Σ_i s_{r_i} ∂_i f**
for f depending on nonzero measured coordinates (power/other camera readout). In particular f_i=|X_i|² gives true spin×mass-score neutral composite (consistent real/complex normalization), not a readout-only invented p. This identifies coordinate Ward's readout term with physical mass perturbation at score level.
But differentiating actual mass-modulated movie includes derivative of P_t and current as well as static density; a scalar mass-to-spin Schur susceptibility does not control all composites conditional on actual reached history. Earlier coordinate/mobility Ward has extra commutators and missing correlated noise/projector residual; cannot drop them to equate pure J² with Jp.

## 3. Missing noise score exact dynamic mass-operator row price

Source B_noise f=−2D M:∇² f, its stationary score solves 〈s_noise,Lφ〉=−〈B_noise φ〉. For meanzero ℛ=Aη:
 〈s_noise,ℛ〉=−2D E Σ_{ij} M_ij ∂_{ij}η.
Each row M_ij=∂_j C_i. Integration by parts (true μ):
 **row_i=−2D〈∇C_i,∇∂_iη〉=2〈L C_i,∂_iη〉=−2D〈L s_{r_i},∂_iη〉.**
Thus missing correlated noise can be treated as dynamic physical mass-score derivative, not arbitrary quintic variance. For fixed finite row subset I of nonzero camera coordinates, E||∇C_i||²=E||P(e_i φ)||²≤C E||X||²=O(R_scale), true full normalized field moment. If ℛ high-centered, actual passive full Bochner bound E||Hess_Xη||²≤C||ℛ||² (r_R bounded O(R²), high negative norm), then
 |Σ_{i∈I} row_i|≤C_I √R_scale ||ℛ|| (D explicit).
Physical coefficient g_R=O(R^-1/2) cancels this explicit R^1/2; **fixed row price O(||ℛ||)** with no extra UV mode count/quintic moment. Valid full resolved η includes low feedback; row subset is not all reached score components. For arbitrary all rows M Frobenius grows with retained count, no uniform counterpart proved; independent physical p/J relative suppression not established. Actual active μ_s Bochner has extra Hess G not transferred.

Combine noise score with quintic/projector in same exact η pairing:
 −2D E M:Hessη +(u/3)E P[φ Pφ³]·∇η
 = E[2D n e0−2 M KX−2r Pφ²]·∇η,
via true weighted IBP, div M=n e0. This explicitly cancels entire quartic multiplication MG between missing noise and potential/projector, avoiding separate local L6/L10 moment needs but returning true kinetic source + local field/cubic. After exact field translation, no smallness of kinetic source follows. Direction-sensitive signed high conditional force/low odd score remains.

## 4. True passive projector defect fixed low boundary fluctuation

Normalize ψ=X/√R_scale, V=R³, ũ=u_R/R, safe high boundary near outer |k|=R (physical K'+r̃≥c). For fixed low e_i, normalized defect δ_i=〈e_i,P[ψ(I−P)ψ³]〉=∫ ψ³ Y_i, Y_i=(I−P)(e_i ψ). Only retained source modes |k|≥R−|i| can enter Y_i, rank O_i(R²); real symmetric boundary union if needed. Condition on all rest x, choose H boundary source modes, true passive high conditional strongly convex Hess≥cV. Then centered Ỹ_i=Y_i−EνY_i pointwise subGaussian sd≤C_i√(rank/V)=O(R^-1/2). Thus all fixed t moments of Ỹ_i in ν×space ≤C_t R^-1/2. Actual global normalized Q4 all fixed moments (true passive under bounded physical margins) imply
 **||∫ψ³ Ỹ_i||_{L^p(μ)}≤C_p R^-1/2**
for fixed p by spatial Hölder (ψ³ L4/3, Ỹ L4) and probability Hölder. This pays centered high boundary projector component even arbitrary actual retained low background. No local L6 or sharp projection Lp uniform used.
But conditional mean ̄Y_i=(I−P)e_i m_H, m_H=Eν ψ_H not necessarily small; true high mean equation
 A_H m_H=−(ũ/6)P_H Eν ψ³,
A_H=K'+r̃. Mean portion conditioned x is exactly
 **Eν ∫ψ³ ̄Y_i=−(ũ/6)〈(I−P)e_i A_H^-1 P_H Eν ψ³, Eν ψ³〉**.
This is signed adjacent inside/outside nonlinear force overlap, not a positive square or mode-count suppression. Arbitrary retained x³ can excite H, unlike previous bounded slow background. No proof of small conditional mean. Engineering projector scaling u_R R² and physical g_R must also be retained; normalized positive power is not a Jp rate. Actual active ρ_s weak conditional gap cannot adopt passive centered subGaussian bound without transfer.

## 5. Projected quintic gradient and exact curl remainder

Define A5=P[φ Pφ³], B5=P[φ² Pφ²], δ1=P[φ(I−P)φ³], δ2=P[φ²(I−P)φ²]. Actual scalar Q5_proj=〈Pφ²,Pφ³〉, ∇Q5_proj=2A5+3B5 ⇒
 A5=(1/5)∇Q5_proj+(3/5)(δ2−δ1).
Thus quintic+projector physical source has exact conservative projected quintic plus non-gradient cutoff difference. For any fixed low real v,w, define curl δ1(v,w)=〈w,Dδ1[v]〉−〈v,Dδ1[w]〉. Direct derivative:
 **curl δ1(v,w)=3[〈(I−P)(φ w),(I−P)(φ² v)〉−〈(I−P)(φ v),(I−P)(φ² w)〉]**
and curl δ2=−(2/3) curl δ1. Multiplication first derivative terms symmetric cancel. For normalized ψ fixed low v,w, exterior composite factors L²≤C||ψ||4²; boundary linear factors centered conditional as §4. Thus centered curl fluctuation price O(R^-1/2) in fixed Lp. Mean cross-boundary force remains. A local quintic gradient potential is degree5 and not exact uniform-translation redundant as local cubic in original quartic U; independent full-state scores of quartic/cubic/quintic/field cannot be identified by equality of functions in actual positive density. Their observable projections could still cancel, needs actual signed dynamic kernel.

## 6. Remaining actual condition

The exact actual score transport, mass-score readout and finite-row/centered-boundary prices give concrete lower-dimensional targets. They do not eliminate pure J² on true hidden low odd directions (zero and finite b±c), which already survive Gaussian formal weak finite-h and small positive u counterexample. To extend to critical actual model, need independently physical potential-path derivative and signed current overlap on actual reachable resolvent/test, including conditional boundary mean and all-low noise rows, not merely global EPR or separate score norm. Fixed drive rectangle nonlinear remainder also unpaid. No new physical integrations, Gate D NOT PASS.

## 7. Direct independent physical mass–spin calibration functional

For local physical mass modulation η_i with potential C_i, fixed active B, spin X_{−i} (charge convention conjugate), true weak activity response derivative at passive:
 p_phys,i = ∂_{η_i}∂_g Eρ X_{−i}|0
 = E[X_{−i} ∂_{η_i}s_J] + Cov(X_{−i}s_J,−C_i/D).
Nonzero charge translation means C_i and X_{−i}s_J individually centered; real/complex paired directions interpreted consistently. Apply §1 with ℛ=X_{−i}:
 **p_phys,i=−D^-1 [ E C_i j·∇A^-1 X_{−i} + E X_{−i} C_i s_J ]**.
If independent uniform/charged field compensation also varies, add its true physical score derivative separately. This is exact finite-u actual passive tangent, not arbitrary readout p. First term =∫₀∞ E C_i j·∇P_t X_{−i} dt (finite-R passive resolvent), second static mass-spin composite. This independently calibrated response contains both signed current and static odd density parts, but not the same fixed-h b,c movie kernel. A small/zero physical Schur coefficient could result from cancellation between these two terms; no bound on either individually. The current term is zero-frequency signed transfer, while original h=.004 movie uses other time weights; without actual directional spectral measure control, low-frequency calibration does not force finite gap cancellation. Thus needed physical bridge is approximation/orthogonality of the actual reached bilinear residual relative to this paired physical functional (or genuine independent bounds on its other directions), not simply renaming score s_J or using a scalar susceptibility as norm. No Gate D claim.
