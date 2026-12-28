# 真 fixed-drive low/high signed transfer 的 parity 消项

承接 fn_field_uv_response_ward/ACTUAL_UV_WARD_PHYSICAL_RESPONSE_ZH.md。相同 actual 3D calibrated family，不新采样、不运行物理积分、不改相机或 gate。以下是 nonperturbative exact parity identity，不以 g 小量截断。

## 1. Exact cancellation of static and transport linear piece

Partner sign laws ρ± under inversion R X=−X, ρ_s=(ρ++ρ−)/2, d=(ρ+−ρ−)/(2ρ_s), h_s=log(ρ_s/μ_passive). Write b±=b0±b1, L0=Δ+b0∇, B=b1∇. The offset calibrated conjugate field ±H is included in b1; no constant term contributes to x below. Define true currents by ρ_s V_s=(ρ+v++ρ−v−)/2, ρ_s V_a=(ρ+v+−ρ−v−)/2; both ρ_s-solenoidal, V_s odd vector, V_a even vector. Exact V_a=b1−∇d−d∇h_s; reversible mixture L_s=L0+∇h_s∇.

Let x be original fixed real nonzero camera Fourier linear coordinate, a be previous high charged quadratic corrector, inversion-even with ∇x·∇a=0 pointwise (require low k outside high cut). A_+=−ρ+^-1 div(ρ+∇); u=A_+^-1 x chosen centered in ρ+ (finite-R actual Poincaré/domain as previously established, no uniform gap). Write u_e=(u+u∘R)/2, u_o=(u−u∘R)/2. Original desired numerator
 N=〈A_+^-1/2 x,A_+^-1/2 L_+ a〉_{ρ+}
  =−〈d x,a〉_s+〈u_e,V_s·∇a〉_s+〈u_o,V_a·∇a〉_s.
Parity removes all purely even terms, but leaves this potentially cancelling expression. For arbitrary real c, u_o=c x+ε_o. Actual solenoidality and IBP give
 〈c x,V_a·∇a〉_s=−c〈a,V_a·∇x〉_s
 =−c〈a Bx〉_s+c〈a∇d·∇x〉_s+c〈da ∇h_s·∇x〉_s
 =−c〈a Bx〉_s−c〈d a L0x〉_s
where ∇a·∇x=0 removes the gradient product. Consequently **exact**
 N=−c〈a Bx〉_s−〈d a(x+cL0x)〉_s+〈ε_o,V_a·∇a〉_s+〈u_e,V_s·∇a〉_s.       (1)
All equalities use true ρ_s or ρ+, no comparator. The constant gauge of u_e drops out by V_s-solenoidality. For finite R, u∈H¹ρ+ by positive gap; terms splitting into parity pairs in L¹ρ_s follow from true partner symmetry and original pairing; alternatively establish by compact cutoffs and retain any unpriced norm as +∞. The raw product formula below uses polynomial tests only.

Set m_eff=r+(u_phy/2) E_s Z, Z=||X||². If Kk+m_eff>0, choose physical linear trial c=1/(Kk+m_eff) (not from fitting sign). For x real nonzero Fourier coordinate, Bx=g U_k, L0x=−(Kk+r)x−u_phy C_k/6, U_k=(P|∇φ|²)_k, C_k=(Pφ³)_k in same real convention. Thus (1) gives
 **N=−cg〈a U_k〉_s + (c u_phy/6)〈d a [C_k−3 E_s Z x]〉_s + R_o+R_e.**       (2)
The common linear static thermal-spin term and parity gradient transport exactly cancel. The first term is the actual even stationary covariance of high thermal corrector with physically specified low active quadratic forcing, not an assumed Wilson p. The next is a true odd centered quartic insertion, not the mean quartic Ward correction. R_o=〈ε_o,V_a∇a〉, R_e=〈u_e,V_s∇a〉. If m_eff makes the denominator zero/nonpositive still use (1), no assertion about c sign.

An independent opposite-direction identity is useful for checks: actual odd stationarity 〈d,L0(ax)〉_s=−〈B(ax)〉_s and Γ(x,a)=0 imply the explicit two polynomial terms in (1) equal
 **c〈x Ba〉_s +〈d x(c L0a−a)〉_s.**      (3)
This is an exact check of all signs and removes the low C_k insertion in favor of a high kinetic/other Ward insertion; no additional independent equality forcing a sign. Equations (2),(3) can be compared on the same frozen physical source without outcome selection.

## 2. What is required to make this signed, not just positive Gram

For the same a, write U_k=U_HH+U_rest, all real cosine or sine. For pair p+q=k with both p,q high, quadratic active coefficient is (Kp+Kq−Kk)/2>0 for fixed low k, thermal inverse coefficient proportional to 1/(Kp+Kq)>0. But coefficients have different weights; actual stationary quadratic variables are neither independent nor Gaussian. A sufficient true signed lower on P=〈a U_k〉_s is obtained by choosing λ>0 independent of sign (e.g. midpoint of U_HH/a coefficient ratios):
 P≥λ E_s a²−||a||₂( ||U_HH−λ a||₂+||U_rest||₂ ).
This fee includes both competing high frequency cross covariance and other pair components, with no cancellation assumed. A stronger signed direct covariance calculation may be easier. If P≥P_L>0, c,g>0, a strict sufficient condition for N<0 is
 (u_phy/6)|〈d a (C_k−3EZ x)〉_s| + |R_o+R_e|/c < gP_L.
Actual finite-R inverse error may be priced jointly, e.g. by true L² scalar norm of projected currents, but separate component norms or even stationary moment bounds alone do not establish this strict margin. Conversely weighted counterterms can be signed and must not be discarded on grounds of vanishing charge mean.

Concrete static sign obstruction (not a stationary solution counterexample): R=5, k=(1,0,0), η=.5; choose pairs p1=(0,3,0),q1=(1,−3,0), p2=(0,0,4),q2=(1,0,−4), and their conjugates. Ksum 171,297; Kk=9. Take the products for pair1 and pair2 equal in magnitude, opposite sign. There are no other occupied pair sums k. Then the inverse-weighted thermal charge amplitude is proportional to 1/171−1/297>0, while active high quadratic charge is proportional to (171−9)−(297−9)=−126<0. Averaging this field under translations and inversion makes a stationary-*symmetry* ensemble with negative real covariance; choosing both same sign gives positive covariance with identical individual Fourier powers. Adding arbitrarily small invariant Gaussian noise smooths it without changing signs. These are NOT invariant distributions of the true physical generator; merely demonstrate why positive pair weights and diagonal power cannot replace a signed stationary source proof. True ρ_s must impose further constraints on phase covariance. Does not contradict any actual finite-R proper response, or prove actual cancellation.

## 3. Minimal active physical scale condition

Compared with preceding Ward report, original numerator is now reduced to (i) even actual quadratic covariance P, (ii) centered odd quartic insertion, (iii) joint inverse residual (R_o+R_e). The exact parity common linear term is removed, independent from an assumed weak drive. A uniform or subpower lower of |N| in physical normalization requires a signed lower of a primitive like gP and relative bound of the combined actual quartic/inverse remainder (or direct signed combination). Even the sign of P cannot be inferred from prior diagonal high-shell Ward and static sign-average alone. Previous old unordered roots may at most diagnose these moments, not certify their true population value; no new acquisition was made.

No claim that N≠0 alone establishes physical p_R or K_*²/(1+B_*)=ξ^{o(1)}: full physical inverse susceptibility residual, partner d′ contribution, reachable actual finite-gap camera alignment and denominator/time matching remain separate. This is an exact physical transfer reduction, not a new generic Gram bound or a change of protocol; Gate D still not passed.

### Finite-R parity splitting domain detail

The previously established true stationary score/logtail gives ∇logρ+=−∇U4+O_R(||X||²), U4 homogeneous quartic with U4≥c_R||X||⁴. For a(x)=√(1+||X||²), A_+ a=−Δa−∇logρ+·∇a≥c'_R ||X||³ outside a fixed compact. Since |x|≤||X|| and u solves A_+u=x, comparison of ±u with C(a+1) by the exterior weak positive-part test, vanishing on compact after adjusting C, gives |u|≤C_R(1+||X||). This uses u∈H¹ρ+, smooth interior regularity, true quartic tails and cutoff boundary term (weighted H¹ and polynomial barrier) rather than comparison between ρ+ and ρ−. Thus reflected u and u_e/o are at most linear pointwise, and their scalar current pairings in (1)–(3) are integrable in true ρ_s given the already established polynomial current/logscore bounds. No uniform R constant is asserted. The IBP in derivation contains ∇x and ∇a only; no uncontrolled ∇u under partner density is needed.

### Thin-shell actual variance lower and absolute-fee preflight

For previous high corrector a even and centered, E_s a²=E_+a², D_a=E_+||∇a||². True stationary Dirichlet identity gives
 D_a=−E_+ a L_+a ≤√(E_s a²) ||L_+a||_{2,+}.
Thus a sufficient strict positivity of P=E_s a U_k using section 2 is
 **λ D_a > ||L_+a||_{2,+} (||Δ||_{2,s}+||U_rest||_{2,s})**, Δ=U_HH−λa.
This does not assume a Gaussian or Wick covariance.

Write L_H=18η²R², U_H=18R², q=K_k<L_H. In actual real Fourier convention, active quadratic matrix coefficient is (Kp+Kq−K_k) M_pq/2, whereas a has coefficient M_pq/[2(Kp+Kq)]. Their ratio is s(s−K_k). Choose λ midpoint of λ_-=L_H(L_H−K_k) and λ_+=U_H(U_H−K_k). Matrix row sum |M|≤√2 (two shifts); Δ=½ X^T E X has ||E||≤√2 (λ_+−λ_-)/(2L_H). Hence
 ||Δ||₂ ≤ [√2 (λ_+−λ_-)/(4L_H)] ||Z||₂.
Also ||B||≤√2/L_H. With N number of retained real Fourier coordinates, Kmax=9R², true deterministic Fourier/Bernstein inequalities ||Pφ³||≤N Z^{3/2} and ||P|∇φ|²||≤√N Kmax Z imply
 ||L_+ a||₂ ≤ (1/√2+|r|√2/L_H)||Z||₂
     +(u_phy/6)(√2/L_H) N||Z²||₂
     +|g|(√2/L_H)√N Kmax||Z^{3/2}||₂.
All radial norms here use actual ρ+, equivalent to ρ_s on even Z; diffusion trace and uniform H vanish. A cheap absolute U_rest bound via full-minus-high operator is 2√2 Kmax||Z||₂. It is not a directional covariance estimate.

With fixed fraction η, actual available radial moment control ||Z^m||₂=O(R^m), r=O(R²), u_phy=R/3, g=Θ(R^-1/2), N=O(R³), and nondegenerate high bracket imply λ D_a=Θ(R) but the chosen absolute upper for ||Δ||₂ costs order (1−η)R³. Even keeping only the kinetic part of the above ||La|| upper (~R) would require 1−η ≪ R^-3 to make the product subleading; using whole crude radial upper O(R⁴) requires ≪R^-6. These are orders of THIS chosen sufficient bound, not of the actual error. Such a shrinking shell no longer inherits the previously proved nondegenerate diagonal power for fixed fractional shell; moreover U_rest remains unpriced. Consequently this actual variance lower plus absolute thin-band mismatch bound does not prove the sign. A signed covariance cancellation theorem for true quadratic phases (or a far sharper actual time-corrector directional norm) is required. This explicitly quantifies the obstruction rather than declaring the true physical covariance negative.
