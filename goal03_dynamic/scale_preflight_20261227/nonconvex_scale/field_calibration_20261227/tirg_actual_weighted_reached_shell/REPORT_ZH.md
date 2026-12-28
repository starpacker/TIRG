# Actual passive weighted force and thin-shell average for full reached camera gradients

Original M1 actual normalized ψ=X/√R, V=R³, D_phys=1/V, U=½〈ψ,(K′+r̃)ψ〉+ũ Q4/24, K′≥0, |r̃| bounded, ũ>0 fixed, original full Fourier projection P_R. Engineering generator D_X=1, L_X=R² L_phys, engineering Hess U_X≥−C R² I. No uniform global critical gap, no Gaussian substitution. All source identities true passive only. This improves unweighted actual average shells by the joint reached observation weight, avoiding product-of-expectations assumption.

## 1. Weighted true radial Q4 and projected cubic energy (arbitrary w)

For any real smooth full scalar w(ψ) with indicated weighted moments (truncation extends form), true Gibbs IBP:
 E w²[〈ψ,K′ψ〉+r̃ Z+(ũ/6)Q4]
 = (N/V) E w²+2D_phys E w〈ψ,∇_ψ w〉.
Since K′≥0 and Z²≤Q4, use 2D|w|√Z||∇w||≤w² Z+D²||∇w||² and Z≤ε Q4+Cε. Absorb for positive ũ:
 **E w² Q4 ≤C(Ew²+D_phys² E||∇_ψ w||²).**
All weights joint, no independence. Applies with |w| after smooth regularization, or sum componentwise.

Second IBP with vector w² P_R ψ³:
 E w²[∫ψ³ K′ψ+r̃ Q4+(ũ/6)||P_R ψ³||²]
 =3(N/V) E w² Z+2D_phys E w〈P_Rψ³,∇_ψ w〉.
First term pointwise nonnegative periodic kinetic IBP. Young absorb force square, previous weighted moment gives
 **E w²||P_R ψ³||² ≤ C(Ew²+D_phys² E||∇_ψ w||²).**
This is actual full projected cubic force, avoids guessing unprojected L6 or generic sharp spherical L4. It controls a genuinely correlated weight, not product of global averages.

## 2. Actual safe-shell weighted energy identity without conditional mean factorization

Take y=P_H ψ actual any analytic safe shell H, a_H≥c, n=N_H/V. IBP with w² y:
 E w²[〈y,a_H y〉+(ũ/6)〈y,P_H ψ³〉]
 = n E w²+2D_phys E w〈y,∇_H w〉.
Apply Young to the two cross terms, absorb c:
 **E w²||P_H ψ||² ≤ C_c[n E w²+E w²||P_Hψ³||²+D_phys² E||∇_H w||²].**
No claim pointwise conditional energy O(n); resonant backgrounds remain. For disjoint analytic safe shells H_j, sums of force energies and gradient energies are orthogonal, so
 Σ_j E w²||P_Hj ψ||² ≤ C[Ew²+D_phys² E||∇_ψ w||²].
For comparable n_j≈n, weighted many good shells satisfy O(n) provided RHS O(1), selected by energy independent of arrow. Also sum with density prefactors ≤C max n_j times RHS. Decomposition does not replace physical original cutoff. Actual physical outermost shell still not automatically good.

## 3. True reached camera gradient weight has exact uniform integrated fees

Let f be actual fixed camera bounded smooth detector observation with uniformly bounded engineering ||∇_X f||₂, u_t=P_t f original passive generator, engineering w_t=||∇_X u_t||. Then
 ∫₀ʰ E w_t² dt≤||f||₂²/2.
Use exact engineering Bochner derivative:
 d/dt E||∇_X u_t||² =−2 E||Hess_X u_t||²−2 E ∇_X u_t·Hess U_X∇_X u_t.
Hess U_X≥−CR² by true quartic PSD and bounded physical r̃. Thus
 ∫₀ʰ E||Hess_X u_t||²dt≤½ E||∇_X f||²+CR²∫₀ʰE w_t²dt=O(R²).
Kato inequality |∇_X w_t|≤||Hess_X u_t||, and ∇_ψ=√R ∇_X, so
 **D_phys²∫₀ʰ E||∇_ψ w_t||²dt≤R⁻⁵ O(R²)=O(R⁻³).**
Substitute §§1–2:
 **∫₀ʰ E[||∇_X P_t f||²(Q4+||P_Rψ³||²)]dt≤C_f**, 
 **Σ_j∫₀ʰ E[||∇_X P_t f||²||P_Hj ψ||²]dt≤C_f**.
For comparable safe shells n density, there exists fixed shell (indeed a positive fraction after appropriate multiple) where weighted actual reached energy ≤C_f n. Multiple fixed camera tests b,c, deterministic time weights uniformly bounded, can be summed to choose common shell. Also use previous fixed-charge analytic boundary average under W=Q4 or ||P_Rψ³||² because true joint W×gradient energy now paid. This is an actual full reached-gradient result, no assumption reached tests stay low or lack hidden resonances. Fixed h=.004, no h rescaling.

Remaining: high Hodge/current products may involve nonlinear weighted high L4 or true active stationary score rather than shell L2. Actual hidden odd low spectral return/physical Jp normalization not bounded; weighted shell average alone cannot justify entire critical relative exponent. No active transfer or uniform fixed-drive Taylor, no Gate D PASS. Zero new physical integrations.
