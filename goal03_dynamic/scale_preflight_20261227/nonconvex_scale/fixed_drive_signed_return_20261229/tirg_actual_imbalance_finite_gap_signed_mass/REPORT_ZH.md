# Actual finite-gap direct joint return to power imbalance is a single signed critical-mass insertion

This strengthens the exact double-operator identity to the original finite gap h=.004 without assuming a constant mass or expanding g. Notation x=(D,W), z=(ZΣ,ZΔ), B0=S_b S_c, μ(X)=2r+V from one common high shell disjoint from b,c,d,k. Exact actual full generator block:
 Lx=A_x x−μ x+Cz+R_x,
 Lz=A_z z−(3/2)μ z−108g eΔ B0+R_z,
 A_x=[[-63,27],[27,-63]], A_z=[[-126,−54],[−54,−126]],
 C=g[[108,0],[252,216]].
All residuals true, including all low feedback and other active sources. R3 absent k is not included. Stationary P_t is original full nonreversible semigroup. μ≥2r at each fixed box, so the finite-time Feynman–Kac weights below well defined even if μ negative; no R-uniform bound asserted.

## 1. Exact concatenated path weight with variable actual common mass
Let G_t=exp[t(L−M_μ)]1, G_{s,t}=exp[s(L−(3/2)M_μ)]G_t (positive true concatenated path, not a product of means). For each actual h,
 P_h x=e^{hA_x}G_h x+∫₀ʰ P_{h-t}{e^{tA_x}[G_t(Cz+R_x)+2Γ(G_t,x)]}dt.
The true nested propagation, for r=h−t, is
 P_r(G_t z)=e^{rA_z}G_{r,t}z+
   ∫₀ʳ P_{r-s}{e^{sA_z}[G_{s,t}(−108g eΔ B0+R_z)+2Γ(G_{s,t},z)]}ds.
These follow by differentiating the products e^{...}G x/z; L and multiplication by μ never interchanged. Derivatives can be interpreted weakly with smooth cutoff and actual finite-R polynomial moments; μ is bounded below, not above. Gradient and all residual terms remain part of the complete response.

Isolate exact contribution from the displayed raw direct B0 source in this nested decomposition into D row:
  I_D(h)=−108g∫₀ʰ dτ P_{h−τ}[B0 ∫₀^τ k(τ−s,s) G_{s,τ−s} ds],
where k(t,s)=e_Dᵀ e^{t A_x} C e^{s A_z} eΔ.
Explicitly
 k(t,s)=g e^{−63t−126s}
  [216 sinh(27t) cosh(54s)−(108 cosh(27t)+252 sinh(27t)) sinh(54s)].
The bare constant kinetic transfer exactly zero (Laplace numerator checked in previous report) means
  **∫₀^τ k(τ−s,s) ds=0 for all τ≥0.**
This is a true algebraic cancellation of two routes before the actual mass weighting, not a claim I_D vanishes.

## 2. Turn the whole direct return into a single actual signed mass insertion
For fixed τ, define primitive K_τ(s)=∫₀^s k(τ−r,r)dr, so K_τ(0)=K_τ(τ)=0. Differentiate the actual concatenated weight with respect to split time:
  **d/ds G_{s,τ−s}=−(1/2) exp[s(L−(3/2)M_μ)] [μ G_{τ−s}].**
This is the product derivative of two genuine killed (or positively weighted if μ<0) semigroups; no commutation of differently killed kernels. Integration by parts thus gives the exact complete isolated direct term
  **I_D(h)=−54g∫₀ʰ dτ P_{h−τ}{ B0 ∫₀^τ K_τ(s) exp[s(L−(3/2)M_μ)](μ G_{τ−s}) ds }.**
In contrast to bounding bare difference/sum legs separately, here the *entire* direct quadratic B0 return into imbalance vanishes in the reference μ=0 and depends only on one true critical-mass insertion, all finite h. Equivalently it is weighted by the pathwise difference exp[−∫₀^τ μ](exp[−½∫₀^s μ]−1). Absolute value may be huge if negative μ; neither μ nor its path average asserted small. True critical mass cancellation, not positive high-only damping, is exactly the unpaid factor. All other terms in P_h D (especially radial residual and derivatives) remain.

## 3. Original signed response
Original measured F_bc=½〈D,P_hW〉−½〈W,P_hD〉, so the latter's isolated direct observed-product feedback can now be priced with the **single signed mass insertion** above, rather than independent large source norms. The first radial W arm and all true residual/current terms must be combined (e.g. actual radial cross-charge memory difference is only through real T, as companion report). No assertion of full Jp or θ proof. No new physical data, Gate D unchanged.

## 4. Closed positive primitive and extra time factor (exact physical rates)

The primitive can be evaluated explicitly:
  k(τ−s,s)/g = 144 e^(−36τ−144s)−36 e^(−36τ−36s)
                −90 e^(−90τ−90s)−18 e^(−90τ+18s),
  **K_τ(s)=g e^(−36(τ+s))(1−e^(−108s))(1−e^(−54(τ−s))).**
Thus K has exactly the sign of g on 0<s<τ, and K vanishes at both boundaries. This is no numerical cancellation or oscillatory kernel bound. In I_D the prefactor −54g times K is nonpositive for either drive sign. If μ sign-definite everywhere, I_D has opposite sign of μ (true Feynman–Kac positivity and B0≥0). At physical criticality μ is not known sign-definite, so the actual signed high-mass insertion alone determines sign of this direct term. Inserting K, use (1−e^(−a s))≤a s to obtain |K|≤5832 |g| s(τ−s). Consequently, for a bounded test O and finite actual stationary weighted mass moment
  M_h(O)=sup_{0≤s≤τ≤h}|〈O, P_{h−τ}[B0 exp(s(L−(3/2)M_μ))(μ G_{τ−s})]〉|,
  **|〈O,I_D(h)〉| ≤ 13122 g² h⁴ M_h(O).**
This includes real mass/current and all label-specific propagation in M_h; h⁴ (not an assumed R power) is a new extra time factor after the two joint bare returns cancel. At h=.004, the explicit numeric prefactor is 3.359232×10^−6 g²; it is not a full response error bound until the actual moment is paid. No mass sign or uniform M_h bound assumed.
