# Original full five-frame actual parity telescope: audit and exact observed p_B source quotient

Source-only actual fixed-drive M1, original B three-leg five-frame same h=.004 and detector, physical signs and time labels equal priors. Companion to tirg_actual_full_movie_parity_telescoping/REPORT_ZH.md (root) and collaborator kernel.md/channel.md. No samples/confirmation/protocol change.

## 1. Independent audit of the complete movie signed telescope

For each drive sign σ, fσ forward noisy movie density, rσ reverse using true stationary Pσ†. Root telescopes rσ−f_{−σ}. Endpoint from density difference ρσ−ρ_{−σ}=2σρ_s d is +2σ〈d,C_{−σ}〉. Gap j: reverse prefixes all j prior gaps, opposite-sign forward suffix after current gap. Adjoint prefix in actual ρσ is L_j=M_j Pσ M_{j−1}...Pσ M0 1; current Duhamel Pσ†_h−P_{−σ,h}=2∫Pσ†_{h−t}(∇ℓσ·∇) P_{−σ,t}. Therefore A=Pσ,h−t L_j and B=P_{−σ,t} R_{j+1} exactly, no sign error or missing detector multiplications. Four gaps j=0,1,2,3, t∈[0,h]. True weighted stationary Hodge G=Π_grad(dF) and ρσ∇ℓσ=ρ_s[(1+σd)G+σ∇d]. Pair gradient term by IBP; divergence has −σ sign. Thus set

 φσ(y)=σ C_{−σ}(y)+Σ_{j=0}³∫₀ʰ [F·Π_grad((1+σd) A∇B)−σ div_{ρ_s}(A∇B)]dt,

 and the stronger individual-sign identity (before average) is

 **rσ(y)−f_{−σ}(y)=2〈d,φσ(y)〉_{ρ_s}.**

Average gives root r−f=〈d,φ_++φ_-〉, E[ε O]=−½〈d,∫O(φ_++φ_-)〉. All factors correct. Exact weak interpretation at bounded detector tests as root; derivative/divergence and integrability not uniformly paid on all y or physical R. For unbounded domain, no formal L² kernel boundedness assumed. Localization preserves sign identity only when endpoint and gradient terms all retained.

## 2. Both measured drive-posterior and common arrow from SAME actual source kernels

Let m_B=(f_++f_-+r_++r_-)/4 actual full B mixture density, U=E[s|Y_B], W=E[ε|Y_B], V=E[sε|Y_B]. Exact label algebra yields

 U=(r_+−f_-−r_-+f_+)/(4m_B)
  = 〈d,φ_+−φ_-〉/(2m_B),
 W=−(r_+−f_-+r_-−f_+)/(4m_B)
  =−〈d,φ_++φ_-〉/(2m_B).

In particular p_B=||U||_{m_B} genuinely comes from the *difference* of the same actual Hodge/propagation/density-mismatch sources, not hidden ||d||. Common marginal S=(b,c complete movie), W_S=E[W|S], target √H_bc=||W_S||. By physical translation+inversion U,V conditionally zero on S. J_B=√(fixed arm B direction H) and ||V||≤J_B by conditional Jensen over drive label (collaborator convention). Nothing implies W_S≤p_B J_B by these algebra identities alone.

For any admissible B test v and common test o define actual latent source vectors

 B* v=½∫ v(y)[φ_+(y)−φ_-(y)]dy,
 A* o=−½∫ o(S(y))[φ_+(y)+φ_-(y)]dy.

Then 〈d,B*v〉=E_m Uv and 〈d,A*o〉=E_m W_S o. In finite tests use bounded cells/characteristics, first ensure source vectors in actual L²(ρ_s) or use localized weak vectors. Actual m_B enters observed norms. One may symmetrize B tests to playback-even, drive-reflection-odd, and A tests to playback-odd, drive-reflection-even: m_B invariant under both, U and W lie in corresponding sectors. Source vectors can be projected onto state parity-odd subspace because d odd; no claim that observation sectors coincide. In particular no ordinary conditional expectation map from U to W_S (they have different label symmetry). Any contraction must mix via actual physical kernel/another odd direction, not just conditional Jensen.

Concrete multiplier from existing B odd direction: for bounded common o, v=o V is playback-even/drive-odd and ||v||_{m_B}≤J_B||o||∞. Define independently actual explicit source residual

 R_o=A*o−B*(oV).

Then exact
 **〈d,R_o〉=E_m[o (W−UV)]=E_m[o Cov(s,sε|Y_B)].**
 Product part paid |〈d,B*(oV)〉|≤p_B J_B||o||∞. This is the actual conditional covariance remainder (different reveal schedules allocate pieces differently, but endpoint identity exact); its explicit source contains all four reached gaps, not only hidden b+c local curl. For common full K_t integral, E εo exactly by shared-first label invisibility. Thus any signed relative bound on this source residual, or improved B-test representation below, would close the actual common channel. No new observation required. But R_o not automatically small; existing low-leg normal form, rotational elimination and high-shell coercivity alone do not establish it.

## 3. Exact finite-dimensional observable-source quotient (not an arbitrary hidden norm bound)

Freeze actual coefficients φσ once from the true dynamics, including true d in those coefficients. Consider these kernels as linear maps on a test source z in actual state Hilbert (physical d is one such z, not an independent allowed variation of coefficients). This is an analytic witness-space quotient, not counterfactual physically arbitrary drive. Take orthonormal finite B tests v_j in L²(m_B) and common tests o_i in L²(m_S), within their proper symmetry sectors. Let β_j=B*v_j, α_i=A*o_i. Define source Gram G_{jk}=〈β_j,β_k〉ρ_s, cross C_{ij}=〈α_i,β_j〉, Agram_{ik}=〈α_i,α_k〉. All actual source vectors; no need another detector. Projection onto span of β gives

 K=C G^+,
 α_i=Σ_j K_{ij} β_j + r_i,
 r_i⊥span{β_j},
 residual Gram R=Agram−C G^+ C^T≥0.

Here G^+ is Moore–Penrose (any dependencies have exact zero cross). For actual d, let ℓ_j=E_m U v_j, so ||ℓ||₂≤p_B. Then common test coefficients exactly

 w_i=E_m W_S o_i=Σ_j K_{ij} ℓ_j+〈d,r_i〉.

Hence
 **||w||₂≤||K||op p_B + sqrt(Σ_i |〈d,r_i〉|²).**

With a certified true d projection residual one may further bound the second by sqrt(||R||op) ||d−Π_β d||₂, where
 ||Π_β d||²=ℓ^T G^+ ℓ.
This is strictly a residual directional cost after actual observed drive response, not setting hidden d equal p_B. The explicit residual can instead be priced by signed actual propagator/physical response constraints without global ||d||. For uniformly critical family a sufficient route is ||K_R||op≤J_B R^{o(1)} and actual residual pairing norm≤p_B J_B R^{o(1)}, with common bin/test tail relative at same scale. Opposite signs in K allowed; do not estimate entries one-by-one if exact operator bound available. No empirical adaptive choice based on hidden response; at mathematical level complete fixed test sets or actual source orthogonal projection.

For an actual independent physical source subspace E (e.g. specified relative thermal/spin responses) one may first project α_i,β_j onto E; then exact finite necessary-and-sufficient contraction **for every z∈E** is

 Σ_i |α_i〉〈α_i| ≼ M² Σ_j |β_j〉〈β_j| on E,

with M=J_B times desired subpower (same physical normalization). In finite dimensions can test generalized eigenvalue; if common source has a component on nullspace of B-source operator in E, no finite M suffices. This is a strict test of a proposed general contraction, not proof of physical obstruction unless E is truly specified and reachable. Physical actual d may be smaller than worst source; retain exact per-d residual.

## 4. Full original movie, rigorous quotient formulation and domain

Whenever actual bounded source operators A,B are well-defined into L²(m_S), L²(m_B) on closed physical E, contraction ||Az||≤M||Bz|| for all z∈E equivalent to:
  (i) ker B⊂ker A on E, and linear map Bz↦Az on ran B bounded by M;
  (ii) existence bounded K:closure ran B→L²(m_S) with A=K B there, ||K||≤M;
  (iii) A*A≼M² B*B on E;
  (iv) for every common test o, there exists B test v of norm≤M||o|| with Π_E A*o=Π_E B*v (take adjoint K*, extended zero on orthogonal complement), and conversely by duality.

Proof directly define K on ran B from (i), extend continuously; no closed-range assumption. This is necessary-and-sufficient observed p_B **source quotient**, specifically between real four-gap parity sum/difference kernels. A pointwise test v=oV with explicit residual is one informative partial factorization candidate (bounded o L∞ norm instead of L² matters). For full L² common operator, finite bin truncation of actual posterior with Gaussian binning theorem gives increasing subspaces; need relative tail/binning error, and uniform bound M on growing tests. If source operators on arbitrary states unbounded, retain statements on finite source/test domains or formulate weak quotient: exact for actual bounded tests and their source forms, and uniform finite Gram controls plus relative approximation/tail suffice for actual d. Do not claim kernel density φ/m Hilbert-Schmidt without proof. Existing actual passive/active stationary moments do not determine these Gram/cross projection bounds.

This answers why root all-terms-d telescope is not itself measured p_B contraction, and gives precise physically checkable residuals: sum/difference true propagation kernel alignment (or actual orthogonal residual overlap), tied to V_B product and complete conditional covariance. It does not prove such alignment or the actual critical Jp relative fee. Gate D still open. No new physical acquisitions.
