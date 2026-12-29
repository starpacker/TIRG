# Actual hidden b+c low-leg normal form and marked detector source subtraction

Same original fixed-drive M1, same B five frames, no extra acquisition. Companion to REPORT_ZH.md and collaborator recovery_archives/collab_signed/TIRG_Phase03_signed/curl/movie.md. Here s=±1 drive sign, ε=±1 time label, g>0 magnitude. Each formula uses actual physical-time stationary arm first; playback reversal simply selects the corresponding physical exposure.

## 1. Exact nonlinear low-loop normal form, with feedback retained

Let k=b+c, b·c=3, a_p=K_p+r. For R≥4 both b,c,k retained. Define R_k by excluding only the (b,c),(c,b) ordered active vertex from full nonlinear drift and retaining all other active, quartic and field forces. Then

 L_s X_k=−a_k X_k−54 s g X_b X_c+R_k.
 L_s(X_b X_c)=−(a_b+a_c)X_b X_c+R_bc,

where R_bc=X_c R_b^all+X_b R_c^all, and Γ(X_b,X_c)=0 since b≠±c. This is the true nonlinear generator, not closure. If 54−r≠0, choose exact deterministic η=54/(a_k−a_b−a_c)=54/(54−r), independent of arrow and no fit. Define U_k=X_k+η s g X_b X_c. Then

 **(L_s+a_k) U_k=R_k+η s g R_bc.**

This removes the explicit low visible quadratic forcing into hidden k, at every field configuration, without approximating the stationary law. It is algebra only (not adding an instrument, not changing dynamics). At resonance r=54 this particular normal form division invalid; use uneliminated two-component Duhamel instead. r can be negative; do not assume a_k>0 or stability from this scalar formal rewriting.

Importantly, the actual k→b,c feedback is present:
 R_bc contains 18 s g (8 S_c+5 S_b) X_k.
Thus in the corrected hidden equation,
 R_k+η s g R_bc = R_k+η s g R_bc^rest+18η g² (8 S_c+5 S_b)U_k−18η² s g³(8S_c+5S_b)X_b X_c.

The actual normalized scalar coefficient a_k−18ηg²(8S_c+5S_b) appears after moving this piece to left. Its sign is not uniformly positive, and quartic/other active channels remain; this is precisely low feedback missing if one treats X_k as an independent fast OU hidden mode. Exact causal Duhamel on finite physical subinterval [t−v,t]:

 U_k(t)=e^{−a_k v}U_k(t−v)+∫_0^v e^{−a_k u}(R_k+η s g R_bc)(t−u)du+martingale convolution,

where noise of U_k is dN_k+η s g [X_b dN_c+X_c dN_b] (Itô, cross Γ=0). No difference of Brownian integrals assumed zero after conditioning on future frames/labels. The martingale is true forward arm, not a reverse filtering claim. Even if |η| decays for a particular r_R, this alone does not control other residuals or conditional martingale.

## 2. Exact actual marked detector subtraction at any original exposure

For a fixed physical exposure (mapped to playback), common noisy movie Y is whitened; latent real vector components x_i have detector form y_i=x_i/σ_i+N_i after known gain convention, N independent standard Gaussian. For any mark ℓ independent of detector given full path (e.g. ℓ=1 or ε), let P_ℓ(y)=m(y) E[ℓ|Y=y]. State normal form gives exactly

 E[ℓ s X_k|Y]=E[ℓ s U_k|Y]−ηg E[ℓ X_b X_c|Y].

Each real component of X_bX_c is a fixed linear combination of products x_i x_j of observed distinct real coordinates. Gaussian differentiation gives in distributions, and ordinarily by dominated Gaussian integration for finite-R polynomial moments,

 **m E[ℓ x_i x_j|Y]=σ_iσ_j (y_i+∂_i)(y_j+∂_j) P_ℓ(y).**

Proof (y_i+∂_i)φ(y−x/σ)=(x_i/σ_i)φ; apply twice with same mark. No additive covariance approximation; original detector noise independent, even for labels and hidden path. Product uses same-frame exposures, whose normalized dimensions already belong to B/common movie. For ℓ=ε, this writes the *explicit removed forcing's* marked posterior entirely in terms of true common observed signed density P_ε, not unobserved drive posterior. For ℓ=1 it is ordinary density P_1=m.

The collaborator's local curl score identity for hidden k uses W^+_{jk}=s A^+(X_τ) I_i with linear X_k coefficient; its noise-derivative rule still holds in unnoised hidden coefficient form, exactly as visible case before replacement (D_i X_k=0). Substituting U_k−η s g X_bX_c performs the above observable subtraction at the **posterior signed-density** level after the IBP. Do not replace U_k with a noisy B measurement (not observed), or pull conditional factors out of that expectation. Additional derivative of P_ℓ acts on the product via the detector operator, not an independent noise estimate. The hidden curl score's derivative adds one more observed derivative; extension below for any fixed finite order.

## 3. Detector derivatives for explicit removed source use the existing log mechanism

Under collaborator curl/movie.md assumptions let d=||E[ℓ|Y]||₂, |ℓ|≤1. Hilbert analytic shift F(t)=P_ℓ(·+t e)/√m for any unit e. Their bound real interval r≈(2+2 log(1/d))^-1/2 has norm O(d) for Taylor truncation of degree n=O(1+log(1/d)); complex disk radius2 controls tail O(d). Same trigonometric polynomial/Cauchy proof for derivative order j fixed gives ||F^(j)(0)||≤C_j d n^j/r^j≤C_j d [1+log(1/d)]^(3j/2). Chain conversion from T(r sinθ) recursively uses lower derivatives (r≤1), all constants depend on j only. Mixed partials by polarization of homogeneous derivative form. So any fixed-order derivative of signed density P_ε divided by m has L²(m) bound d times polylog, d=||E[ε|Y]||₂ (d=0 identically implies all zero). Independently each derivative ratio has uniform fixed Lp bound from conditional Hermite formula E[ℓ He_j(N)|Y], because |ℓ|≤1 and detector Gaussian. Multiplication by fixed low-degree y polynomial can therefore be priced via Hölder/interpolation at arbitrary fixed p and actual standardized camera moment bounds. If all such fixed order moments and reciprocal SNR factors are subpower, and d has finite-power lower, diagonalizing fixed p→∞ yields d ξ^{o(1)} bounds (or only given arbitrarily small fixed loss without that diagonal selection). This is a conditional **observable correction only**. In particular ℓ=ε explicit −ηg X_bX_c part in sX_k posterior and its curl derivative is proportional to the already shared observed arrow norm d up to known coefficients and these moment assumptions. It is not a new independent J² source. For ℓ=1 the correction can be O(ηg) and no p_R factor is proved.

## 4. Remaining feedback and scope

The actual marked residual E[ℓ s U_k|Y] still needs control, with U_k driven by R_k+ηsg R_bc, explicit positive/negative feedback above, true induced noise, endpoint/higher forcing, actual forward and reversed observation weighting. No actual conditional gap allows removal of U_k. Once products of two local conditional curl scores are formed, the mixed terms and conditional covariance of the underlying tests are still required by collaborator kernel; the explicit visible correction proportional to shared direction can perhaps be absorbed if the combined coefficient is small independently, but no such absorption is assumed (especially r≈54 or small denominator/large scales). At arbitrary noise-revelation t (rather than original full detector), same Tweedie relation applies to that actual independent Gaussian revelation with its own variance; uniform integration near zero revelation needs separate estimates.

This exact physical normal form, joint low feedback and detector subtraction narrow the actual hidden sum-leg debt. They do not prove bounded K_t signed propagation on full B, or full common power suppression, or Jp dominance. No physical simulation, no changed h, no Gate D.
