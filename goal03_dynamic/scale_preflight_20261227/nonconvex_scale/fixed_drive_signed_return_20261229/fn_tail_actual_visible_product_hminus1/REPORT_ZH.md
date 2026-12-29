# True original cut visible product: fiber H⁻¹ flux, exact density ratio, and the measured-versus-latent cost

Original actual fixed-drive M1, fixed five frames, real B cut Z, original independent Gaussian readout. This is a source-only alternative to normalized detector tails for the *visible posterior-product term* V_o. It does not assume outer windows independent given noisy Z and does not assert any actual C_o+D_o estimate.

## 1. Exact hybrid representation at the original real cut

Keep Z=Y^B_k at the original exposure as a **real noisy observed parameter** (including its third B mode). Let X_a,X_b be the noiseless common-mode outer windows, excluding the cut exposure, in their true playback order. If a window included the cut reading, that reading is fixed by z and assigned exactly once. Let ν_Z be the actual cut law and η_z(dx,dy)=Law(X_a,X_b|Z=z) the actual **joint** mixture (s and playback ε equally mixed as in original experiment), with marginals μ_a,z, μ_b,z.

Define latent signed marginal kernels by their true conditional label densities:
  A_s(dx)=a_s(x,z) μ_a(dx), a_s=E[s|X_a,Z];
  A_o(dx)=a_o(x,z) μ_a(dx), a_o=E[s ε|X_a,Z];
and B_s,B_o similarly. Since ε has same cut law by stationarity and is conditionally independent of s given Z, both odd kernels have zero mass for each z. All four densities are bounded by 1. Original independent detector noises in the distinct outer windows, conditional on actual noiseless windows and Z, give the exact convolution from these signed kernels to the observed A_s,A_o and B_s,B_o of the collaborator. In particular

  **V_o^hyb(dz,dx,dy)=ν_Z(dz)[A_s⊗B_o+A_o⊗B_s](dx,dy).**

Convolving in the two outer window coordinates by their actual whitened unit Gaussians and projecting the third cut mode gives exactly the original observed visible signed product V_o. The associated positive reference is the true hybrid film m_hyb=ν_Z η_z, not the product of conditional marginals.

The conditional product density ratio is

  r_z(x,y)=d(μ_a⊗μ_b)/dη_z.

At finite positive gaps, actual elliptic physical diffusion and projected coordinates admit positive conditional densities; no uniform ratio follows. Equivalently if full latent cut K includes true physical sign and playback labels, the pre/post windows are conditionally independent given K,Z (actual stationary Markov property, not conditioned on Z alone). Write f_a(K,x)=dμ_a(·|K,Z=z)/dμ_a,z, f_b likewise. Then exactly

  **r_z(x,y)^−1 = E[f_a(K,x)f_b(K,y)|Z=z]
                 =1+Cov(f_a(K,x),f_b(K,y)|Z=z).**

The product reference corresponds to two separate posterior draws of K given the same z; the true joint uses one shared K. A near-collapse of this conditional likelihood covariance to −1 is a genuine density-ratio problem, not removed merely by Markov cut independence.

## 2. Exact fiber flux using the zero-mass time-odd kernels

Work in original detector whitening on outer window coordinates. Suppose actual odd marginal sources have weak divergence witnesses

  B_o=−div_y(μ_b w_b),  A_o=−div_x(μ_a w_a).

This is a separate conditional H⁻¹ criterion on the **latent** window laws (or the variant below with partial original readout). No fixed-time zero mass is assumed for even mark. Then V_o^hyb has exact fiber flux relative m_hyb (zero cut-coordinate component):

  **w_hyb(z,x,y)=(r_z b_s(y)w_a(x), r_z a_s(x)w_b(y)).**

Indeed multiplying by η_z cancels r_z, and weak differentiation in x or y respectively produces the two tensors. All factors on the other side of the cut are independent of differentiation in that side, not probabilistically independent under η_z. The squared norm is exactly a sum because the two derivative components occupy disjoint coordinate blocks:

  ||w_hyb||²_{m_hyb}=E_ab+E_ba,
  **E_ab=∫ν_Z(dz)∫ r_z(x,y)|a_s(x)|²|w_b(y)|² μ_a(dx)μ_b(dy),**
  E_ba=∫ν_Z∫ r_z |b_s(y)|²|w_a(x)|² dμ_a dμ_b.

This is the precise required joint density-ratio price.

Define α_{a,s}(z)=∫ |a_s|² dμ_a, β_{b,o}(z)=∫|b_o|²dμ_b (latent), and D_{b,o}(z)=||B_o||_{H^-1(μ_b)}. Conditional Poincare, if independently established on the actual latent window, gives D_{b,o}²≤C_{P,b}(z) β_{b,o} because b_o has zero total mass. Riesz on gradient closure gives w_b with this energy. If r_z≤K(z) almost everywhere, an explicit sufficient actual bound for E_ab is

  ∫ν_Z K(z) α_{a,s}(z) C_{P,b}(z) β_{b,o}(z),

and symmetric counterpart. This is **not** obtained by multiplying unconditional sign and odd norms or using one marginal Poincare constant alone.

## 3. Sharper weighted conditional flux criterion; no blanket sup density ratio

Set R_{a,s}(z,y)=∫ r_z(x,y) |a_s(x,z)|² μ_a(dx). The exact E_ab becomes ∫ν_Z∫ R_{a,s}(z,y)|w_b(y)|² μ_b(dy). Thus the best source-specific criterion in that product-flux construction is

  **D_{b|a,s}(z)²=inf_{−div(μ_b w)=B_o}∫ R_{a,s}(z,y)|w(y)|² μ_b(dy).**

An equivalent sufficient dual witness is, for all smooth test f on the odd window,

  |∫ f dB_o|² ≤ D_{b|a,s}(z)² ∫ |∇f|²/R_{a,s}(z,y) μ_b(dy),

with positive regularization R_{a,s}+δ and limits when necessary. This follows by weighted Riesz and Cauchy. If a_s vanishes identically then that tensor is zero; otherwise no requirement of globally bounded r_z. Symmetric construction for D_{a|b,s}. Joint source criterion

  **∫ν_Z[D_{b|a,s}²+D_{a|b,s}²]≤(p_B J_B)² R^{o(1)}**

would supply actual V_o H^-1 flux on the whole real cut, with no detector normalized exponential-moment hypothesis. This is weaker than bounding separately the worst conditional density ratio and the unconditional moments of those ratios; it is still a genuine weighted conditional transport statement, not presently proved.

## 4. Actual detector H and conditional KL, without changing original cut

For V_o alone the signed density after final outer noise has conditional Gaussian integration-by-parts representation E[w_hyb(X)·N|observed whole hybrid movie], since Z untouched and w has zero cut component. Thus its L² under the true observed reference is ≤||w_hyb||² (squared posterior norm), exactly root's Gaussian H^-1 argument. Subsequent projection of the cut third mode to common movie can only decrease this L². This works for a signed component even if it is not pointwise dominated by the reference.

If the **entire** actual hybrid signed directional source (including C_o+D_o) admits such fiber flux w_total, then its hybrid P,Q are actual probabilities with common ν_Z, dν/dm in [−1,1]. Apply root's slowed linear interpolation η(t)=−cosπt separately on each fixed z, preserving z throughout, with velocity η' w_total/(1+η d). Integrating fiber action gives a coupling with equal real Z and conditional outer-state transport cost ≤2π² ||w_total||². Original outer-window Gaussian likelihood KL data-processing then gives

  **KL(P_obs||Q_obs)≤π² ||w_total||²,**

and reverse likewise, even when the cut itself is already observed. No artificial cut de-noising required; the original detector noises on *outer* windows pay the transport. For full complete KL both components need a common hybrid pre-noise flux, and true original positive reference; a component's signed interpolation alone is not a probability path.

## 5. What measured p_B,J_B actually buy: mixed-reference improvement for H only

The measured posterior marks U(Y)=E[s|Y], W(Y)=E[sε|Y] imply on OBSERVED marginal windows

  α_{a,s}^{obs}(z)=E[E(U|Z,Y_a)²|Z=z]≤p_z²:=E[U²|Z=z],
  β_{b,o}^{obs}(z)≤j_z²:=E[W²|Z=z],
  ∫p_z² ν_Z=p_B², ∫j_z² ν_Z≤J_B².

They do not upper bound latent α,β: latent windows are more informative about labels than the original noisy window, and posterior contraction goes from latent to observed. Thus with **fully latent outer hybrid** one needs a genuine inverse detector/transport stability condition, e.g. α_{a,s}^lat≤L_s(z)p_z² and D_{b,o}^lat²≤L_o(z)j_z², or a direct weighted version. If r_z≤K(z), a sufficient condition is
  
  ∫ K(z)L_s(z)L_o(z) p_z² j_z² ν_Z≤p_B²J_B² R^{o(1)}
  
plus symmetric term. Even separate unweighted ∫p_z² and ∫j_z² do not give their product expectation (the cut may localize both marks on the same rare event). One sufficient cut condition could be suitably bounded L² norms of p_z²/p_B² and j_z²/J_B² under ν_Z, a separate actual static posterior-concentration condition. This is much more targeted than all fixed exponentials of normalized latent amplitudes.

For the H bound on V_o alone one can avoid paying the even-side inverse detector cost. In term A_s⊗B_o leave the even-side window **already observed** and the odd-side outer window latent. The original true positive mixed joint law η_z^{obs a,lat b} now enters, ratio r_z^{mixed}=d(μ_a^{obs}⊗μ_b^{lat})/dη_z^{mixed}. Construct only odd-window flux w=(0,r_z^{mixed}a_s^{obs}w_b) in this mixed reference. Its exact energy is
  ∫ν_Z∫ r_z^{mixed}|a_s^{obs}|²|w_b|² dμ_a^{obs}dμ_b^{lat}.
The even factor now pays p_z² by measured tower; the odd-side flux still needs actual latent negative norm with measured j_z, and the actual mixed density ratio. Final original odd-window Gaussian Jensen pays its observed H² component. For symmetric term swap windows, and combine by L² triangle in the same final measured law. This does **not** directly yield full KL from root transport because the two components are built under different hybrid pre-noise laws; use common fully latent hybrid if invoking the KL action theorem.

## 6. Why zero mass, measured small norm and true conditional Poincare alone are insufficient

A strict auxiliary scalar counterexample (not actual M1): latent X~N(0,1), signed source b_k=sin(kX), odd total mass0, true latent Poincare constant1. With original independent N~N(0,1), E[b_k|Y=X+N]=exp(-k²/4) sin(kY/2). Its measured L² ≤exp(-k²/4). But choose f(x)=sin(kx)/k in the latent H^-1 dual; ∫ f b_k dμ=(1−exp(-2k²))/(2k), gradient L²≤1, so latent H^-1 ≥c/k. For k≈sqrt(logR) a polynomially small measured odd marker therefore coexists with only logarithmically small latent flux. No contradiction with Gaussian detector/noise or Gaussian tails. It excludes any generic measured J→latent H^-1 bound based on conditional Poincare and zero-mass alone.

Similarly conditional cut product: if p_z²=j_z²=1 on one rare cut event of mass ε and 0 otherwise, unconditional p²=J²=ε, yet ∫p_z² j_z²=ε, not ε². This is an algebraic limitation, not a claim about original M1, but shows the actual joint cut budget cannot be skipped. The ratio r_z may create another amplification when true common cut posterior couples its two windows.

**Scope:** exact zero-mass odd hybrid flux decomposition, fiber transport criterion, weighted product/mixture density ratio, and mixed even-observed H route established. Remaining actual physical statements are conditional latent odd transport at measured J scale, joint cut factor and density-ratio/weighted flux; the entire C_o+D_o and A third-mode sources remain separate. No physical data, no detector/protocol changes, Gate D NOT PASS.

## 7. Alternative directly on the true conditional joint fiber (source ratio, not flux ratio)

There is a second useful sufficient criterion that avoids first solving a marginal transport and then multiplying its flux by r_z. For each fixed even-window value x and real cut z, let η_{b|a,z}(dy) be the actual conditional latent law of the odd window in the actual joint mixture η_z. Since r_z(x,y)=dμ_b,z/dη_{b|a,z}, the row signed density of A_s⊗B_o relative to η_{b|a,z} is a_s(x)b_o(y)r_z(x,y), and its row mean is zero exactly:

  ∫ a_s(x)b_o(y)r_z(x,y) η_{b|a,z}(dy)=a_s(x)∫ b_o(y) μ_b,z(dy)=0.

For an arbitrary joint smooth test f(x,y,z), subtract the **true conditional mean** E[f|x,z] in this row. If C_{b|a}(x,z) is a true conditional Poincare constant of η_{b|a,z}, Cauchy gives

  |∫ f d(A_s⊗B_o)| at fixed z
    ≤ [∫ μ_a(dx) C_{b|a}(x,z)|a_s(x)|² ∫ b_o(y)² r_z(x,y) μ_b(dy)]^1/2
       [∫ |∇_y f|² η_z(dx,dy)]^1/2.

Equivalently solve the row zero-mass divergence directly relative to η_{b|a,z}; the resulting flux along y has total energy at most

  **E_ab^row = ∫ ν_Z(dz) μ_a(dx) μ_b(dy)
                      C_{b|a}(x,z)|a_s(x,z)|²|b_o(y,z)|² r_z(x,y).**

Analogous opposite-row cost for A_o⊗B_s. Because derivative blocks are disjoint, a sum of these row energies ≤p_B²J_B² R^{o(1)} is another sufficient true hybrid flux criterion. This involves the density ratio multiplied by actual **source weights**, rather than the unknown marginal odd flux squared. It can be weaker or stronger depending on actual joint conditional gap; it is useful if a physical Markov bridge/conditional covariance theorem supplies C_{b|a} directly. No marginal or conditional Poincare constant is assumed from hard cutoff or detector smoothing. In the mixed even-observed route of §5 the identical row argument uses actual mixed η^{obs a,lat b}, preserving measured even a_s. This pays only the corresponding H component unless all sources share one pre-noise hybrid as described previously.
