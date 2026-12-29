# True mass-increment commutator: direct shell covariance initial layer gains one engineering inverse-square-root power under actual directional increment control

Original fixed-drive M1, actual stationary law ρ, original h=.004. Let D normalized imbalance (any fixed physical normalization D=S_b−S_c or scaled), V=u Σ_H real shell power, high shell H disjoint observed b,c and tangent theorem conditions r_R/R²≥−1, sufficiently thin outer shell. Other agent's actual high tangent contraction Λ=.1 R² holds along full moving-low actual trajectory. No Gibbs substitution and no new simulation. This extends tirg_actual_mass_increment_high_initial_layer (shifted signed endpoint), but treats actual commutator from fn_history_imbalance_radial_cross_signed/ACTUAL_VARIABLE_MASS_SIGNED_COMMUTATOR, not same shifted endpoint initial term.

## 1. Exact actual decomposition of the centered mass-increment message

For actual P_t, multiplication M_V, exact Markov product identity (differentiate P_{t-s}(P_s V P_s D)):

 [P_t,M_V]D=(P_t V−V)P_t D+2∫₀ᵗ P_{t-s} Γ(P_s V,P_s D)ds.

This is true conditional martingale covariance plus conditional mean mass increment; no independent low/high conditional law. Centering V by any constant drops identically. Split actual UP gradients into high/low; for V, high initial q0=∇_H V, low initial zero. Exact high tangent
 ∇_H P_s V=S_H(s) q0+∫₀ˢ S_H(s−u) A U_L^V(u)du,
 ∇_H P_s D=∫₀ˢ S_H(s−u) A U_L^D(u)du,
 since D low. Here A=(Db)_{LH}^T, all true external/low feedback retained. Define actual direct covariance initial piece only:

 K_t=2∫₀ᵗ P_{t-s}〈S_H(s)q0,U_H^D(s)〉ds.

Actual full commutator additionally contains (P_tV−V)P_tD, low gradient covariance, and driven high covariance. We do not discard any. Contrast with root endpoint C_init, whose high gradient U^D evaluated at s+h (does not have short-time initial smallness); this direct K_t uses U_H^D(s) at small s and pays an improved fee.

## 2. True positive-power relative bound, engineering units, no extra R² rescaling

Let D centered. Define collaborator actual time-even resolvent diagnostic
 E_Λ(D)=〈D,D−Λ(Λ−L)^−1D〉ρ
       =½∫₀∞ Λ e^−Λs E[(D(X_s)−D(X0))²]ds.

From exact stationary dissipation −d||P_sD||²/ds=2||∇P_sD||² and ||P_sD||²≥2〈D,P_sD〉−||D||², integrate by parts:

 ∫₀∞ e^−Λs||∇P_sD||² ds ≤ E_Λ(D).

Then true L¹ contraction P and actual shell S bound, weighted Cauchy,

 ||K_t||_{L1(ρ)}≤2||q0||₂∫₀ᵗ e^−Λs||U_H^D(s)||₂ ds
 ≤ (2||q0||₂/√Λ) sqrt(E_Λ(D)).

Using collaborator shell/memory.md exact stationary energy estimate Λ E_Λ(D)≤𝓔(D)+||T D||_{−1,Λ}² (T=v·∇ actual current, negative norm dual to Λ||w||²+𝓔(w) no reversibility),

 **||K_t||₁≤ (2||∇_H V||₂/Λ) sqrt(𝓔(D)+||TD||_{−1,Λ}²)**, uniformly all actual t∈[0,h].

This is real additional Λ^-1/2 gain over total-dissipation direct estimate. For actual engineering common mass V=uΣ_H power, ∥∇_H V∥² proportional u² E Z_H (constant depends real/complex sum convention). Actual true radial bound EZ_H≤EZ=O(R) under verified physical parameters, u~R, gives ∥q0∥₂≤C R^{3/2}. Thus **||K_t||₁ ≤ C R^(-1/2) sqrt(𝓔(D)+||TD||_{−1,Λ}²)** directly in original engineering mass units. No dividing original observation by R². For normalized imbalance D, 𝓔(D) explicit low powers; if physical normalized low power moments and current negative norm subpower, this component is R^-1/2+o(1). Parameter envelope and actual directional current bound not automatically uniform. It is an absolute suppression of one high-initial covariance channel only, not relative to p_B J_B (which may decay faster). Even if this piece cheap, low forcing can feed high response repeatedly.

## 3. Actual higher-moment extension to marked pairing (relative directional short increment only)

For real p≥1, define true stationary increment diagnostic M_{D,p}(a)=||D(X_a)−D(X0)||_{2p}. Along true stationary path X_[0,t], backward Doob martingale M_r=P_{t-r}D(X_r) has quadratic variation 2∫|∇P_{t-r}D|²dr. For each last-window length a≤t, BDG for continuous martingale increments yields

 ||∫_0^a |∇P_sD(X_{t-s})|²ds||_p
 ≤ C_p ||D(X_t)−P_aD(X_{t-a})||_{2p}²
 ≤4 C_p M_{D,p}(a)².

(The last inequality by conditional expectation of D(X_t)−D(X_{t-a}), not independent endpoints.) Since e^−Λs=e^−Λt+∫_s^t Λ e^−Λa da, define
 B_{D,p,Λ}(t)=e^−Λt M_{D,p}(t)²+∫_0^t Λe^−Λa M_{D,p}(a)² da.
 Then true weighted bracket norm ≤4C_p B_{D,p,Λ}(t).

Pointwise actual vector Feynman-Kac domination |S_H(s)q0|(x)≤e^−Λs P_s|q0|(x). Express K_t(X0) as conditional expectation along stationary path X_{t-s}. Use conditional Jensen, pathwise time Cauchy, then Hölder in law; first factor ||∫e^−Λs(P_s|q0|)²(X_{t-s})ds||_p≤Λ^-1||q0||_{2p}² by Minkowski/true stationary contraction. Second factor bracket above. Hence

 **||K_t||_p ≤ C'_p (||q0||_{2p}/√Λ) sqrt(B_{D,p,Λ}(t)).**

No assumption pointwise high gradient along atypical trajectory. This permits pairing with actual parity source in its dual L^q if that source norm independently paid, instead of using an L1 result improperly for unbounded mark.

Actual short-time increment sufficient condition avoids huge common radial damping via forward/reverse martingales. Forward Dynkin increment D_a−D0=∫L D+M_f, reverse D0−D_a=∫L† D+M_r (reverse actual stationary diffusion, same D=1). Subtract: Δ D=∫_0^a T D ds+(M_f−M_r)/2. BDG gives

 **M_{D,p}(a) ≤ C_p √a ||∇D||_{2p}+a ||T D||_{2p}.**

This is actual time-symmetric drift cancellation, not a new clock or weak Taylor. It implies B_{D,p,Λ}(t)≤C_p[Λ^-1||∇D||_{2p}²+Λ^-2||T D||_{2p}²] using sup e^−Λt t^j and exponential moments. Therefore

 ||K_t||_p≤ C_p ||q0||_{2p}/Λ [||∇D||_{2p}+Λ^-1/2||T D||_{2p}].

Under actual normalized low moment/gradient subpower, true shell power moments imply ||q0||_{2p}≤R^{3/2} times fixed constant, and if actual directional TD≤R^{1+o(1)} this again gives R^-1/2+o(1) in engineering mass units for each fixed p. This is explicit physical sufficient condition on actual current radial imbalance, not assuming full stationarity Gaussian or independent hidden shell. Existing true full radial moments/Fisher do not pay this directional current bound; actual current Hodge/cross-charge cancellation would be next required evidence.

## 4. Relative p_BJ_B and remaining true low feedback

In original variable mass signed formula this K_t is part of [P_t,M_V]D associated with parity-gradient mismatch ∇ℓσ·∇P−σD. To infer a relative bound, require the actual marked/physical pairing of K_t with that gradient source (or its equivalent d_par Hodge-divergence form) to pay p_B J_B, not merely our absolute R^-1/2 estimate. One sufficient (not necessary) condition is dual norm of reached parity-gradient source ≤p_B J_B R^{1/2+o(1)} while direct K_t above R^-1/2+o(1); this separates the concrete engineering suppression from independently observed normalization. It is not currently proved. Pure-gradient cancellation may further improve a joint signed estimate; do not treat separated norms as true signed direction.

Most importantly the conditional mean increment (P_t V−V)P_tD and the forced high/low covariance terms remain EXACT and could be leading. True tangent contraction alone controls homogeneous high initial variation, never these low feedback paths. In particular stationary global radial mass, mass increment variance, and p_B are not interchangeable. This result gives a concrete new positive-power fee for an actual high-shell covariance subterm and a realistic low-direction short increment criterion for its marked extension, but not the entire mass term or critical Jp. No new physical observations; Gate D remains open.
