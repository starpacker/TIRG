# Actual conditional projected score (not merely forcing): noncancellation survives exact high Schur at finite R

Original true passive finite Galerkin quartic Gibbs μ with u>0, D>0, fixed r, K, H, nondegenerate noise. No simulation or physical acquisition. Need a parity-compatible safe high split such that L contains zero and a nonzero retained mode k with 2k outside full Fourier cutoff; then {0,±k} is quartic-gradient invariant and P_H (c+a cos k)^3=0. A safe high outer shell above |k| is allowed **as analytic decomposition**, not changing the original cutoff. For splits lacking such low mode this proof does not apply. For physical sharp ball cutoff there is such k if selected safe high threshold lies above a retained |k|>R/2. All estimates finite-R and constants may depend on R.

## 1. True score asymptotic from quartic coming-down, not Gaussian law

Let physical B be any of pure J or λ quadratic drift and listed gradient directions (uniform field, mass/kinetic coefficient, local C2). Let F_B=div_μ B, actual centered polynomial degree≤5; s_B satisfies L s_B=F_B, centered. It admits s_B(X)=−∫₀∞ P_s F_B(X) ds modulo its mean.

Justification of integral and tail uniform at fixed R: quartic confinement gives generator bound for V_p=|X|^p (even p≥2, smooth near zero) L V_p≤C_p−c_p V_p^{1+2/p}. Thus differential Jensen comparison and bounded early-time growth yield
 E_X|X_s|^p≤C_p[1+min(|X|^p,s^{-p/2})] for 0<s≤1,
 and uniform moment for s≥1. Uniform coming-down at s=1 puts probability≥1/2 in a fixed compact ball from every X. Nondegenerate smooth diffusion transition density at time1 is continuous strictly positive between compact balls, so P_2 has a uniform minorization (positive fixed mass on a compact ball). Iterating yields uniform geometric TV contraction at finite R. Since P_1 F_B bounded and centered under μ, |P_s F_B(X)|≤C exp(−c s) for s≥2 uniformly X. This proves convergence and growth
 **|s_B(X)|≤C(1+|X|³)**,
 using the degree5 bound and integrating min(|X|^5,s^-5/2) on [0,1]. This also constructs actual centered score uniquely in finite-R form domain; standard elliptic regularity applies.

Write U=U4+U2−H X0 with U4=(u/24)∫φ⁴, G4=∇U4. For t→∞, rescale Y_τ=X_{τ/t²}/t from X0=t x. Drift is −G4(Y)−t⁻²∇U2(Y)+t⁻³ H e0 and noise √(2D)t⁻². On each compact τ interval, uniform for x in compact set, localized SDE Lipschitz estimates and moment bounds imply Y converges to deterministic quartic gradient flow Φ_τ(x), dΦ/dτ=−G4(Φ), in probability with polynomial moment convergence. Let F_{B,5} homogeneous degree5 component (zero for source degree≤4). Then
 t⁻³ s_B(t x)=−∫₀∞ t⁻⁵ P_{τ/t²}F_B(t x)dτ → **χ_B(x)=−∫₀∞ F_{B,5}(Φ_τ(x))dτ.**
Uniform on compact x. Tail rigor: τ in [M,t²] has integrand bounded by C(t⁻⁵+τ^-5/2), integral≤C(t⁻³+M^-3/2); τ>t² corresponds physical times>1, bounded integrated mixing tail times t⁻³. No exchange R→∞. Deterministic integral converges since quartic gradient flow |Φ|=O(τ^-1/2) away from origin. Along that same flow d/ds χ_B(Φ_s(x))|s=0=F_{B,5}(x).

For positive ray x=c+a cos k, c>|a|, P_H x³=0. Previous true conditional expansion uses y=z/t, coercive uniform Gaussian tail in z at each fixed finite R, E|y|^p=O(t^-p), no conditional approximation in actual score. Compact-uniform asymptotic + score growth bound and conditional moment then give
 **t⁻³ P_L s_B(t x)→χ_B(x).**
Same on positive constant ray. This is actual marginal score, not bare P_L Ls_B.

## 2. Sharp-cutoff invariant cosine plane defeats exact scalar score calibration

Let X=c+a cos(k·r), 2k not retained, K_k=K>0. The gradient U4 and full VJ,Vλ preserve this plane. For quartic G4=(u/6)P φ³:
 projected φ³ = (c³+3c a²/2)+(3c²a+3a³/4) cos k.
 Since spatial average cos²=1/2,
 VJ=−2 P(φ Kφ)=−K a²−2K c a cos k,
 Vλ=−P|∇φ|²+2P(φ Kφ)=K a²/2+2K c a cos k.
 Actual degree5 forcing is −D⁻¹V·G4. Compute physical pairings:
 〈VJ,G4〉=−uK/6 [4 c³ a²+9 c a⁴/4],
 〈Vλ,G4〉= uK/6 [7 c³ a²/2+3 c a⁴/2].
The c³a² ratio is −8/7; c a⁴ ratio is −3/2. No scalar can match these functions on any open positive cone 0<|a|<c. This cutoff effect is physical here: cannot use unprojected identity −8/7 to erase all actual degree5 response. We did not modify cutoff or use an unretained experimental mode; k itself is retained.

Suppose at fixed R projected native score P_L s_J equals arbitrary constant plus α P_L s_λ + β P_L s_C + γ P_L s_r + δ P_L s_H + ζ P_L s_a (latter kinetic optional). Here s_λ=(1/(2D))∫φ² Kφ centered; s_C=(1/(3D))∫φ³ centered; other gradient scores degree≤2. On constant ray χ_J=χ_λ=0 since VJ,Vλ zero and flow stays constant. χ_C=c³/(3D)≠0, so β=0. On positive cosine cone leading identity forces χ_J=αχ_λ. Differentiate along actual restricted quartic gradient flow, staying in open cone locally. Would require F_{J,5}=α F_{λ,5} there, contradict differing ratios above. Thus
 **P_L s_J is not in the span of actual projected λ, local C2, mass, uniform field, kinetic gradient scores and constants.**
The proof uses a high-frequency *retained low* mode of the analytic split, not necessarily measured b or c, so does NOT establish projection on the actual camera test span. If physical p is more general than these coupled gradients, this does not exclude p.

## 3. Consequence for ACTUAL effective stationary Schur source

Write e=s_J−α s_λ−... with centered physical scores. F_e=L e, full scalar A=−L. Conditional high Q elimination at z=0 gives
 S P_L e=−[P_L F_e−C* A_QQ⁻¹ QF_e].
Here S actual full Schur operator, C=QAP. Conditional projection is in the form domain for these scores: ∇P e=P∇_L e+Covν(e,s_cond), with ∇e∈L² from the Poisson energy bound and the covariance in L² by score cubic growth, polynomial conditional score and finite-R quartic moments. Finite-R full quartic diffusion has only constants in Dirichlet kernel; if effective source zero then energy of full e equals zero after high elimination only in the low minimizer? More directly S is inf over Q lifts of full form, attaining minimum (positive Q gap) and S p=0 implies its minimizing lifted f is constant, so centered p=0. The proven actual marginal residual score nonzero hence
 **the effective stationary Schur source cannot vanish identically for these calibrations at eligible finite R.**
This closes the caveat of the previous projected-forcing-only independence (which could not exclude cancellation by C* A_QQ⁻¹ Q). Finite-R L² positive best residual against closed finite span (all actual scores square integrable). No uniform lower bound as R→∞, no fixed-h signed b,c overlap lower, no finite-drive Taylor remainder. The independent physical Jp may still dominate even with nonzero competing source, and additional actual source directions/observability must be analyzed. Gate D does not pass from this mathematical obstruction. Zero new physical acquisition.
