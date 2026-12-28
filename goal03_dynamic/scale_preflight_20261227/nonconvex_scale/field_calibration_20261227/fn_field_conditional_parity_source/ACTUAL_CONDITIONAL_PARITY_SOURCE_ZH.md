# 真实 A 第三模 conditional increment 的 parity 物理源：shared drift 消项与 branch 费用

承接 fn_field_conditional_camera/ACTUAL_CONDITIONAL_CAMERA_INCREMENT_ZH.md 和 fn_history_rg_block/ACTUAL_PARITY_AVERAGED_RAW_TELESCOPE_ZH.md。原 actual 3D fixed drive、A detector、五帧 h=.004 不变；仅数学，未调用新物理积分/确认，不认定全尺度上界。S=(a,b) shared noisy history，T=third c history；另一 shared pair b,c 与 b,d 的比较按 root copula 报告另付。

## 1. 原 conditional numerator 由 raw actual parity telescope 精确生成

固定 shared value s 和 third cell j。令 K_S 为五帧 shared Gaussian likelihood product，K_T 为 third box likelihood probability product (各因子在 [0,1])，A 的真实 parity transform R 对所有 detector multipliers 恒等。P,Q 是原 +drive 正/倒 path law，Δ(K)=E_P K−E_Q K，M=(P+Q)/2, m_S(s)=E_M K_S, m_{S,j}=E_M K_S K_T，c(s)=m_{S,j}/m_S∈[0,1]。
第三条件 residual label λ−r_S 的 conditional signed cell mass 是
 **d_s(j)=[Δ(K_S K_T)−c(s)Δ(K_S)]/(2m_S(s)).**
令 Δ_cent=Δ_full−c Δ_shared。其 exact increment box fee
 **J_j=¼∫ |Δ_cent(s,j)|²/m_{S,j}(s) ds.**
c 仅依赖 fixed observed s,j，故不受 state/time 微分；无 pointwise lower shared density assumption，但仍需支付上述正确 weighted source norm。

真实 sign generators Lσ=L0+σB, B=b1·∇，ρ_s=(ρ++ρ−)/2, d=(ρ+−ρ−)/(2ρ_s). At one cut of root raw parity telescope, each left/right chain propagated using actual sign σ has shared-only likelihood h_{σ,L/R}>0 and full likelihood f_{σ,L/R}. Set r_{σ,L/R}=f/h. Since third factors 0≤M_T≤1, every sign semigroup positive, **0≤r≤1**; at a frame r_new=M_T r_old exactly (shared M_S cancels), at free propagation ∂r=(Lσ+2∇log h·∇)r because ∂f=Lσ f, ∂h=Lσ h. Thus the pure source Lσ h, including common a,b drift and detector multipliers, cancels from the normalized third propensity. For any actual-drift perturbation δb (where differentiated mathematical solutions are legitimate), the corresponding tangent satisfies
 (∂−Lσ−2∇log h·∇) δr=(δb+2∇δlog h)·∇r;
no independent δb·∇h term survives. No claim that the remaining shared bridge-score gradient is small.

Root raw variables p=(f++f−)/2,q=(f+−f−)/2 and bilinear W=p_L∇p_R−p_R∇p_L−q_L∇q_R+q_R∇q_L, Ψ=p_Lq_R−q_Lp_R. Exact root formula
 Δ_cent=〈d, q_F^cent−q_R^cent〉−Σ_edges∫[〈d b1,P_grad W_cent〉+〈d,L0 Ψ_cent〉]dτ,
where each superscript cent is full−c shared. This follows by linear subtraction of two true raw parity formulas; no normalization of unphysical branch weights as true shared probability.

## 2. Exact source decomposition: pure shared flow canceled, actual parity defect retained

For each σ=± in a cut, abbreviate h_L=h_{σ,L}, h_R=h_{−σ,R}, r_L=r_{σ,L},r_R=r_{−σ,R}, z=r_Lr_R−c, h=h_L h_R. Direct expansion yields
 W_cent=(1/2)Σσ [ z(h_L∇h_R−h_R∇h_L)+h(r_L∇r_R−r_R∇r_L) ],
 Ψ_cent=−(1/2)Σσ σ z h.
This is exact mixed-sign decomposition. Every pure shared physical derivative is multiplied by the centered conditional third product z. It is not asserted zero: z retains the true interaction of shared direction with third conditional dependence.

Stronger first-derivative formula keeps explicit parity defects rather than pricing bare B. Let h_s^log=log(ρ_s/μ_passive) and
 G=P_grad^(ρ_s)(d b1)=∇h_s^log,
 H=∇d+dG=b1−V_a.
Then L0=L_s−G·∇ (L_s true reversible mixture generator), hence by actual integration by parts −〈d,L0 Ψ〉=〈H,∇Ψ〉. The entire edge integrand of Δ_cent (including its minus sign) is therefore
 **−½Σσ E_{ρ_s} h { z D_σ + r_L (G+σH)·∇r_R + r_R (−G+σH)·∇r_L }**, 
 D_σ=(G+σH)·∇log h_R+(−G+σH)·∇log h_L.          (1)
This removes second derivative L0 on a centered shared likelihood. G and H are true parity defect fields (G explicitly d b1; H explicitly ∇d+dG), not bare active forcing norm treated as p. The identity −〈d,L0 Ψ〉=〈BΨ〉 from actual odd stationary equation provides independent sign/algebra check, but replacing it by a bare B norm loses p information. Formulas are exact finite-R on smooth positive Gaussian detector potentials, with cutoff/true stationary polynomial tail domain; unpriced weighted norms remain potentially infinite. Endpoints have true odd sign-source q^cent, and raw chain q difference arises from physical B via actual p,q equations. This is still d×B mechanism, not claim Jp scaling.

## 3. Concrete price and the cross-sign mismatch that cannot be dropped

For fixed σ,cut,s,j, define Z_σ=E_{ρ_s}h>0 and normalized branch law ν_σ(dx)=ρ_s(dx)h(x)/Z_σ. This is the actual two-arm semigroup likelihood starting from common root distribution ρ_s, with opposite physical sign on the two arms. It is a legitimate mathematical branch ensemble, NOT original orientation movie conditioned on shared s. Let γ_σ=E_ν r_Lr_R; z=(r_Lr_R−γ_σ)+(γ_σ−c). The strict price of the first term in (1) is
 |E_{ρ_s} h z D_σ|≤Z_σ [√(γ_σ(1−γ_σ)) ||D_σ−E_ν D_σ||_{2,ν}+|γ_σ−c| |E_ν D_σ|].
First term follows Var(r_Lr_R)≤γ(1−γ), second is actual branch-to-movie conditional mismatch. The latter is not zero by normalization of h, and cannot be suppressed just because a,b is common to both cameras.

Gradient terms in (1) price as Z_σ [||G+σH||_{2,ν} ||r_L∇r_R||_{2,ν}+||−G+σH||_{2,ν} ||r_R∇r_L||_{2,ν}] (or more directional signed pairing). With finite-R true data, define weighted source norm ||A||_j=(∫ |A(s)|²/m_{S,j}(s) ds)^1/2. Minkowski gives
 √J_j≤1/2 [||endpoint_cent||_j+Σ_edges∫ ||actual parity edge_cent||_j dτ].
This explicitly identifies a payable directional source condition for all conditional boxes; no separate shared lower bound is necessary if this norm is priced directly. But Z_σ/m_{S,j} is not assumed bounded. A cross-sign product is not the actual shared likelihood, and a true same-sign conditional path energy cannot be applied to that product without transfer proof.

At endpoints, for each orientation o, let hσ^o,fσ^o the full-prefix shared and full likelihoods and rσ=fσ/hσ. R symmetry gives h_-^o=h_+^o∘R, r_-^o=r_+^o∘R, d∘R=−d, so
 〈d,q_o^cent〉= E_{ρ_s} d h_+^o (r_+^o−c)
 = Z_o [Cov_{ν_o}(d,r_+^o)+(E_{ν_o}r_+^o−c) E_{ν_o}d],
 ν_o∝ρ_s h_+^o. This removes pure shared orientation score sensitivity, with actual branch endpoint mismatch kept. Do not claim ρ_s h_+^o normalization equals original stationary ρ+ orientation likelihood.

## 4. Where actual conditioned Dirichlet energy can legitimately be used

Under one fixed same-sign conditioned path (or one fixed genuine same-stationary forward/reverse hybrid schedule), the future third propensity r_t(X_t), multiplied by product of already-seen third likelihood factors, is a bounded conditional martingale M_t∈[0,1]. At third frame, multiplication of past factor exactly cancels removal of current factor from future r, so martingale continuous as latent diffusion. Its quadratic variation is 2 ∫ (past third product)²||∇r_t||² dt. Thus conditioned energy
 2 E_cond∫ (past third product)²||∇r_t||² dt≤ c_path(1−c_path).
Conditioning on cut state, Jensen replaces past product square by its conditional mean square r_L², giving actual energy bound for that same fixed path schedule. Reverse analog for future-product-weighted past propensity. It does NOT hold on the moving-switch diagonal of hybrid schedules or the raw opposite-sign branch ensemble merely by reusing symbol r.

A separate optional mathematical interpolation that avoids moving-switch diagonal: L_θ=Δ+∇logρ+·∇+θ v_+·∇, θ∈[−1,1], all preserve exact same actual stationary ρ+; at θ=±1 the true forward/adjoint generators. Intermediate θ only mathematical, not a changed physical protocol, no simulation. Fix θ and whole shared Gaussian observation s, c_θ=conditional third probability. Duhamel derivative of normalized conditional law with respect to θ gives exact symmetrized source
 c'_θ=½∫ E_{cut,θ,S} [ (r_Lr_R−c_θ) v·(∇log h_R−∇log h_L)
                    + v·(r_L∇r_R−r_R∇r_L)] dt.
Here cut measure ρ+ h_L h_R/m_θ(s) is actual same-θ condition, E_cut r_Lr_R=c_θ, so centered term really covariance. This formula removes common shared likelihood response at every θ; integrate θ to obtain actual conditional forward-minus-reverse. For fixed θ, the legitimate martingale energy above yields
 |integrated gradient part|≤√[c_θ(1−c_θ)/2] (∫ E_cut |v|² dt)^1/2.
(Each of two terms gets this bound; factor 1/2 averages them.) For shared likelihood, scale each Gaussian point likelihood by its peak to make ≤1, let m̃_θ(s) be resulting shared probability weight. Actual fixed schedule conditional Doob drift differs by 2∇log h_R, diffusion √2. Relative entropy of conditioned path w.r.t unconditioned is E_cond log(K_S/m_θ)≤−log m̃_θ, hence ∫E_cond ||∇log h_R||²dt≤−log m̃_θ, similarly h_L by reversal. This is a genuine conditional score integral bound. The covariance term requires weighted source ||(r_Lr_R−c_θ)v||_{2,cut,time}, not merely unconditional variance; whole v energy need not be Jp-small. Also intermediate θ propagation does not give raw actual physical d×B identity for original sign partners. This is a possible *pricing* comparison, not a replacement for (1) or proof of target. The root independently works on true same-stationary switched-path ratio.

## 5. Scope

Exact physically shared derivative contributions with a constant third propensity are gone, both by normalized Doob PDE and centered raw parity edge/endpoint formulas; no merely algebraic restatement of unnormalized full movie. The remaining fees explicitly involve actual shared/third dependence, parity defect directions G,H and third propensity gradients, correct probability normalization, and source conditional mismatch. They need true low/high signed estimates in nonconvex actual family. Current Ward/Gram and uniform full radial tails do not bound them at the physical Jp scale; cannot assert improved asymptotic numerical upper absent those estimates. All original acquisition, detector, and confirmation unchanged; Gate D still open.
