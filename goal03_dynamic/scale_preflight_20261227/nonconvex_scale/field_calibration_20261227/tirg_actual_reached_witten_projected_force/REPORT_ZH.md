# True passive Witten 1-form graph estimate: actual reached projected quartic force and high gradients

Original physical normalization ψ=X/√R, V=R³, d=1/V, L_phys=dΔ_ψ−∇U·∇, U with a=K′+r̃ bounded operator (physical cutoff K′≤9), a≥−C. H=Hess U=a+B, B=α P_R M_{ψ²}P_R, α=ũ/2>0. Vector coefficients identify spatial field e_v. True μ with N/V uniformly bounded; finite-R smooth form core. Actual Witten 1-form operator 𝒜=−L_phys+H≥0 (weighted exterior Laplacian, factor d). Goal avoid unproved spatial L4 of arbitrary reached vector while paying actual *projected* force Bv, which directly couples high gradient propagation.

## 1. Exact graph expansion and dimension-free cross derivative price

For true full vector v(ψ), expand
 ||𝒜 v||²=||L_phys v||²+||H v||²
   +2d E Σ_i〈∂_i v,H ∂_i v〉
   +2d E Σ_i〈∂_i v,(∂_i H)v〉.
Quartic ∂_i H=ũ P_R M_{ψ e_i}P_R. Thus cross derivative in spatial integral is ũ∫ψ e_v Σ_i e_i e_{∂_i v}. Complete conjugate-pair Fourier basis gives Σ_i e_i(s)²=N at each point. Cauchy pointwise then across μ×space:
 |2d E Σ_i〈∂_i v,(∂_i H)v〉|
 ≤2ũ d√N (E∫ψ² |e_v|²)^½ (EΣ_i||∂_i v||²)^½
 ≤C[E∫ψ²|e_v|²+d E||∇_ψ v||²]
because dN bounded. This is the important cancellation of apparent modal count by physical noise volume, no arbitrary v support or L4.
Other cross ≥−C d E||∇v||² using H≥−C. Full true form:
 〈v,𝒜v〉=d E||∇v||²+〈v,a v〉+α E∫ψ² |e_v|².
Thus both nonnegative fees ≤C[〈v,𝒜v〉+||v||²]. Therefore
 **||L_phys v||²+||H v||² ≤||𝒜v||²+C[〈v,𝒜v〉+||v||²]**,
 and because bounded physical a,
 **||Bv||² ≤C[||𝒜v||²+〈v,𝒜v〉+||v||²].**
No claim on unprojected ψ² e_v (operator P_R retained exactly), not generic weighted product. This graph estimate on core extends by closure to actual Witten domain with indicated moments. Finite physical φ⁴ smooth confinement supplies actual form; for reached fields can localize and pass by standard monotone form estimates.

## 2. Actual full camera reached gradient force is paid at fixed engineering h

Let u_t=P_t^X f original engineering passive t, v_t=∇_X u_t. Act on v_t as functions of ψ. Exact derivative flow
 ∂t v_t=−R² 𝒜 v_t
 because L_X=R² L_phys and Hess U_X=R² H. At t=0, actual fixed-camera bounded smooth f has v0 finite support, bounded engineering first and second derivative. Thus ||v0||² and 〈v0,𝒜v0〉=O(1): physical derivative term dR||Hess_X f||²=R^-2 times bounded; potential term bounded by actual E Z and finite fixed support.
Spectral dissipation on nonnegative 𝒜:
 ∫₀ʰ||𝒜 v_t||²dt≤〈v0,𝒜v0〉/(2R²),
 ∫₀ʰ〈v_t,𝒜 v_t〉dt≤||v0||²/(2R²),
 ∫₀ʰ||v_t||²dt≤h||v0||² (or scalar energy bound).
Consequently **∫₀ʰ ||B v_t||²dt≤C_f**. This is actual projected quartic interaction force *of the full reached gradient*, not just local v0. For any disjoint analytic safe high shell partition, Σ_j∫||P_Hj B v_t||²≤C_f, hence comparable n_j=n density have a fixed fraction good with each O(n). Multiple camera arms can be summed, independent arrow. Can choose common good shell with earlier actual reached-weighted shell field energy by averaging their sum.

## 3. Direct high reached gradient on good shell via exact vector equation

Let v_H=P_H v_t, H any safe shell a_H≥c>0 disjoint from measured camera input, so v_H(0)=0. This is projection on vector indices (NOT conditional state Q). Exact component flow
 ∂t v_H = L_X v_H−R² a_H v_H−R² P_H B v_t.
True scalar μ contraction and Young give
 ½ d||v_H||²/dt + E||∇_X v_H||² + (c/2)R²||v_H||²
 ≤ C R²||P_H B v_t||².
Integrate:
 **∫₀ʰ||v_H||²dt ≤ C∫₀ʰ||P_H B v_t||²dt;  R^-2∫₀ʰ E||∇_X v_H||²dt ≤C∫||P_H B v_t||²dt.**
Hence common good shells have actual reached high derivative energy O(n), despite arbitrary nonlow intermediate propagation, no clamped dynamics. Still no small factor on entire safe band, no bound each original outer shell, and no uniform actual signed current source norm relative to physical Jp. This is direct real passive high force and reached-gradient shell price, complements hidden odd return and low projected stationary residual obstruction. No new integrations; Gate D unchanged.

Independent audit PASS including core/closure: conjugated physical Witten operator corresponds to matrix Schrödinger operator with scalar potential |∇U|²/(4d)−ΔU/2 growing at infinity (quartic confinement gives sextic leading) and Hess bounded below, finite dimension standard compact smooth core. All graph estimates extend by closure. Also direct form gives
 **∫₀ʰ E||P_R M_ψ v_t||²dt≤∫₀ʰ E∫ψ² |e_{v_t}|²dt≤C_f**,
where M_ψ is spatial multiplication by ψ followed by projection. Thus Σ_j∫||P_Hj M_ψ v_t||²≤C_f; common good analytic shell O(n) for actual projected multiplication, actual Bv, high derivative v_H and earlier weighted field energy. This pays Hodge terms with an exactly matching projected multiplication or fixed shifts, not arbitrary heat-smoothed primitive, nonlinear unprojected product or actual active score. No extra low L4 assumption.
