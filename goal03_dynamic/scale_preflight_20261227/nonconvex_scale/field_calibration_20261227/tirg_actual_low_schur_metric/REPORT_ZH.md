# 真被动全系统 Schur 补：边缘输运的逆曲率度量

原 M1 全保留模态真实相互作用 Gibbs μ（仅弱响应展开的被动基点），safe high H 的物理 Hessian a_H≥c>0，engineering X=√R ψ，故条件高谱隙 ≥cR²。既不假设低临界 gap，也不把 u=0 Wick 图当成 u=1。此前 conditional physical Stein vector W_v 满足 Eν |W_v|² ≤ c⁻¹ vᵀ(Hess_x Ueff−a_L)v；W 对 v 线性，engineering 两端缩放相同。

## 1. Actual conditional transport matrix gives Schur form lower bound

令 P f=Eν f=p(x), W_i 为上述 conditional transport matrix 的列。由真实 conditional Stein:
 ∇_L p = Eν[∇_L f−Wᵀ∇_H f].
For every deterministic low v at fixed x, conditional vector Cauchy:
 (v·∇p)² ≤ (|v|²+Eν|W_v|²) Eν[|∇_L f|²+|∇_H f|²].
Define G(x)=I+Eν WᵀW, and M(x)=I+c⁻¹(Hess_x Ueff−a_L), SPD; I≤G≤M. Taking v=G⁻¹∇p:
 **(∇p)ᵀ M⁻¹∇p ≤ (∇p)ᵀ G⁻¹∇p ≤ Eν|∇f|².**
No number-of-modes factor, no pointwise bound of W, no scalar marginal gap. True full scalar Dirichlet form a(f,f)=E|∇f|² on engineering coordinates. Its Schur form S on conditional means p is inf_{r:Pr=0} a(p+r,p+r). Thus
 **⟨p,S p⟩≥E_{μ_L}∇p·G⁻¹∇p≥E_{μ_L}∇p·M⁻¹∇p.**
Note this is full Schur geometry, not the reversible marginal generator A_LL itself; inequality direction accounts for high relaxation. Mean-zero homogeneous variational domain suffices; finite R confining.

For any actual low divergence source F_L=div_{μ_L} b, weighted CS gives exact negative-norm upper:
 **||S⁻¹/² F_L||² ≤ E b·G b ≤ E b·M b.**
Divergence is engineering; M involves physical Hessian, or R⁻² engineering Hessian. Can keep the directional transport cost E|W_b|², avoiding operator-norm estimates. This is a potential route for actual projected current feedback; it is not a direct proof that b is small.

## 2. Actual second-log-score residual: conditional zero-mean high forcing plus low signed flux

Let j_J actual solenoidal pure-J passive weak current, s_J actual weak log-density score. For independently normalized physical potential direction U_p, let s_p=−U_p/D. Exact physical parameter score derivative L ∂p s_J=j_J·∇s_p. Write e=s_J−αs_p, where α must be fixed independently of camera arrow. Define w_e by L w_e=j_J·∇ e=:F, with A=−L. Then w_JJ=α∂p s_J+w_e modulo constants. This does not assert e small.

Actual low part **P F=div_{μ_L} b, b=Eν[e j_{J,L}]** follows from full div_μ j_J=0 by testing arbitrary low scalar. High QF is conditional centered. For each full test f, conditional gap yields ||Q f||≤(R√c)⁻¹||∇_H f||. Hence
 |〈F,f〉| ≤ [ (E b·G b)^½ + (R√c)⁻¹||QF||₂ ] ||∇f||₂.
By homogeneous energy duality:
 **||∇w_e|| ≤ (E b·G b)^½ +(R√c)⁻¹||Q(j_J·∇e)||₂.**
Compare prior global bound ||∇w_e||≤||e j_J||. This isolates a specifically signed marginal flux (conditional cancellation inside b) and high conditional-centered production with real R⁻¹ price. It does NOT give a relative power unless QF and b controlled in actual scale family. No new physical data used.

More precisely decompose w_e=q+r, q=P w_e, Pr=0. On conditional-zero-mean tests the cross Dirichlet form a(q,r)=E W_{∇q}·∇_H r exactly. Testing Lw_e=F with r:
 ||∇r||²=−〈QF,r〉−E W_{∇q}·∇_H r.
Therefore **||∇_H w_e||≤(R√c)⁻¹||QF||+||W_{∇q}||**; retains sign if use equality. For coupled low tests, a(q+r,p)=−〈PF,p〉; eliminating r gives exact S q=−PF+C* A_QQ⁻¹ QF, C q represented by W_{∇q} pairing high gradients. This is not a small-coupling approximation. The full high gradient still depends on q's actual directional metric.

Using earlier actual slope identity, residual is
 Δ a₁=〈b, W_L^s〉−E W_{W_L^s}·∇_H w_e.
Thus new bounds price high conditional-centered production and low flux separately; ∥W_{W_L^s}∥=O(1) for bounded fixed-camera test. Need actual signed b and high QF relative to calibrated Jp. Physical parity does not force b to vanish: for an odd physical score direction s_p, e is odd under the parity involution ℛ and j(ℛX)=−ℛj(X), so b(ℛx)=ℛ b(x) is vector ℛ-even, and F=j·∇e is scalar ℛ-even. In the transferred test F_test=j·∇η with η ℛ-even, F_test is scalar ℛ-odd; its projection onto the camera is zero, but unseen low odd coordinates remain. Weak instantaneous slope differs from fixed h=.004 signed propagation; Gate D and theta>0 remain unproved. No new integration.

## 3. Weighted conditional covariance gains a genuine high gap, mean remains

Split b=\bar e\bar j_L+Covν(e,j_L). At fixed low x, G deterministic, and true high conditional Poincaré gives
 E_L|Covν(e,j_L)|_G² ≤ (cR²)⁻¹ E_L[(Eν|∇_H e|²)(Eν|j_L−\bar j_L|_G²)].
This is a real R⁻² prefactor, but the product of conditional energies must be controlled jointly; replacing it with a product of global means is not valid. For the transported test η=A⁻¹δ_H W_{W_L^s}, exactly the same inequality with e replaced by η controls the covariance in P(j·∇η)=div_{μ_L} Eν[j_L η]. The low conditional mean term is \bar j_L·∇Pη, since div_{μ_L}\bar j_L=0. Its const shift is harmless, but no uniform scalar low gap. In fact E∇η·∇p_L=0, implying ∇Pη=−Πgrad,L Eν[Wᵀ∇_Hη] exactly; this is the induced low memory, not zero.

The true marginal first current has low curl
 d\bar j_{ij}=Eν(dj_{ij})−Eν[W_i·∇_H j_j−W_j·∇_H j_i],
where dj=dV is actual known physical curl. Marginal 1-form Bochner plus Hessian metric yields E \bar j·G\bar j ≤ C[R⁻²||d\bar j||²+||\bar j||²]. The weighted product with ∇Pη or \bar e remains distinct from this one-vector estimate. This specifies the two quantities the physical independent p normalization must control. Neither a globally cheap marginal current nor an independently matched static moment suffices to pay them.
