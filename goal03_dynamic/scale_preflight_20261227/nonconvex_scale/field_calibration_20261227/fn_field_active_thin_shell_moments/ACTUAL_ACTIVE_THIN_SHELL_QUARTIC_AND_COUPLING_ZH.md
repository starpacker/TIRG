# 真物理薄高壳：实际主动 clamped 四阶局域场矩缩放与真被动比较

Pure mathematics, no new physical sampling, no path integration, no confirmation or camera/model change. Actual normalized physical clamped high at zero low background, V=R³, n=N_H/V, ũ=1/3,g̃=.02√3, K_phys=9|k|²/R²≤9. H annulus with | |k|/R−k* |≤δ, k*>0 fixed near outer cutoff, reflection-symmetric retained modes; this is proof subspace selection, not change of physical cutoff. Safe stiffness c=min(K_phys+r̃)>0. Let y=ψ_H, Z=∫y², Q_p=∫|y|^p, normalized unit torus, L=V^-1Δ_y+b_H·D_y. Clamped invariant unique, translation-invariant, confining finite-R actual polynomial. **Not true active conditional at given low observations** (low flux remains). This improves previous radial Q4 merely O(n) in ACTUAL_ACTIVE_HIGH_CLAMPED_COERCIVITY_ZH.md.

## 1. Uniform thin-shell kinetic L4 estimate, rigorously not using sharp projector Lp

Ordinary bandlimited derivative ∂phys,j has Lp norm≤3 times field Lp (standard trigonometric Bernstein with degree ≤R and derivative factor 3/R). To control kinetic form on narrow annulus, let K*=9k*². Choose smooth radial cutoff χ supported |r−k*|≤2δ, identically1 on ≤δ, δ small enough bounded away from zero radially. Multiplier mδ(ξ)=(9|ξ|²−K*)χ((|ξ|−k*)/δ). On H equals actual K−K*, even if H sharply truncated; using smooth multiplier for this identity, not changing projection. On Euclidean R³ inverse kernel radial formula
    Jδ(z)=C/|z| ∫ ρ mδ(ρ) sin(ρ|z|)dρ.
Amplitude O(δ), radial support width O(δ), so by repeated integration by parts (all cutoff derivatives scale δ^-j),
    |Jδ(z)|≤C_N δ²/|z| (1+δ|z|)^−N.
Integrating spherical volume gives ||Jδ||₁≤C uniformly. At radius0 the apparent 1/r singularity integrable (sin estimate removes it). Periodization/scaling of Euclidean kernel to discrete multiplier mδ(k/R) on torus gives L1 kernel upper independent of R,δ by triangle sum. L2 multiplier operator norm ≤Cδ. Riesz–Thorin with L∞ convolution norm≤C gives for p≥2
    ||(K_phys−K*)y||_p ≤ C_p δ^{2/p} ||y||_p.
In particular p=4, even when discrete band gets very thin. No assertion P_H itself has uniform Lp multiplier norm (sharp ball projection would be problematic). Thus
    ∫ y³ A y ≥ (K*+r̃−C₄ sqrtδ) Q4 = c4 Q4.
If uniform outer stiffness K*+r̃ has positive gap over thresholds below, sufficiently thin proof shell δ gives uniform c4. This is a rigorous relative kinetic bound, not pointwise weighted Bernstein or broad-shell contraction.

## 2. Exact actual clamped Q4 generator and O(n²) local fourth moment

The crucial projection good sign: D Q4=4 P_H y³, so quartic drift pair =−(2ũ/3)||P_H y³||². Projection **does not** destroy sign for this specific fourth test. Let U3=P_H y³, C2=P_H|∇phys y|². Noise term V^-1 ΔQ4=12n Z because sum of squares of the real orthonormal complete high Fourier basis equals N_H. Exact
    L Q4 =12 n Z−4〈y³,Ay〉−(2ũ/3)||U3||²+4g̃〈U3,C2〉.
Cauchy complete square inside factor4:
    −ũ/6||U3||²+g̃〈U3,C2〉 ≤ (3g̃²/(2ũ))||C2||².
Orthogonal projection L2 contraction, ordinary directional L4 Bernstein yields
    ||C2||₂ ≤ Σ_j ||∂phys,j y||₄² ≤27 ||y||₄².
Hence coefficient T4=(3g̃²/(2ũ))*729=3.9366 at physical parameters. If c4>T4 uniformly, then
    L Q4 ≤12n Z−4(c4−3.9366)Q4.
Previous actual clamped radial identity gives E Z≤n/(c−.2187) if c>.2187 (half-quartic radial). Stationarity after polynomial cutoff yields
    **E Q4 ≤ 3 n² / [(c−.2187)(c4−3.9366)].**
Translation invariance ⇒ E|y(z)|⁴=E Q4 for every spatial z. Actual local fourth moment has true thin-shell O(n²) scaling without Gaussian replacement, at g̃ fixed (and constants uniform as g̃ small within margins). If retain half quartic square in complete square then T4 doubles to 7.8732; under c4>7.8732 also E||P_H y³||²=O(n²), not full Q6. At c4 only >3.9366, no projected cubic moment assertion. Broad original physical outer K*≈9 with positive margin can choose thin enough shell to meet either stronger threshold if r̃ allows; no inference at arbitrary negative r̃ or arbitrary α. As n→0 ensure these uniform margins; not enough merely c>0. No parameter tuning.

## 3. True active–passive clamped stationary coupling: weak-drive local transfer

Let y_A true active invariant at x=0 and y_P true *interacting* passive Gibbs same c,ũ, same noise amplitude √(2/V). Passive drift b0 is contracting in high Hilbert norm, from Hess U≥c. Drive both with identical Brownian; δY=y_A−y_P satisfies
    d||δY||²/dt ≤−2c||δY||²+2〈δY,B(y_A)〉
                   ≤−c||δY||²+c^-1||B(y_A)||².
A stationary joint coupling exists by time-averaging Feller synchronous joint process with fixed invariant marginals (tight finite dimension), then average spatial translations to obtain invariant translation-symmetric coupling. Actual B L2 norm ≤27|g̃| sqrt(EQ4)=O(|g̃| n); stationarity gives **E||δY||²≤E||B||²/c²=O(g̃² n²)**. No active path contraction required. Same pointwise E|δY(z)|² by coupling translation invariance. Passive high field local fourth moment O(n²) from actual strong convex BL/mgf; no Gaussian dynamics or distinct physical run.

Thus for normalized local coordinates z_A=y_A(x)/√n, z_P=y_P(x)/√n (n>0), ||z_A−z_P||₂=O(|g̃|√n), uniform in V under above margins. For any fixed finite set of points and normalized Lipschitz test, expectation difference ≤C Lip ×|g̃|√n by same coupling. Raw two-point products differ O(|g̃| n^{3/2}) via L2 Cauchy; raw three-point products differ O(|g̃| n²) via one difference in L2 and two factors L4 (all actual). Relative to natural scales n,n^{3/2}, remainder O(|g̃|√n). In particular y_P even parity has zero odd cubic, so genuine clamped odd three-point magnitude≤C|g̃| n². This is an actual weak-drive estimate for fixed point static products (signed comparison with true passive, no Gaussian approximation). It does not bound normalized covariance integrated over volume or Poisson/resolvent nonlinear cross terms (could amplify by V) and not transfer to true actual conditional low flux. No claim entire Jp coefficient.

## 4. Sixth-moment and true conditional obstruction retained

Direct Q6 test has quartic term −ũ ⟨P_H y⁵,P_H y³⟩. Unlike Q4 square, sign not established for sharp projector; cannot replace by ∫y⁸ without explicit projected cross inequality. A negative bound of order Q8 would be worse than linear Q6. Thin annulus kinetic L6 comparison does not remove this issue. E||P_H y³||² under stronger c4 condition is not E Q6; projected complement remains. Radial moment E Z^m scaling or pointwise evaluation bound introduces dimension N_H (not uniform V), so cannot infer local sixth from previous moments. Fourth + L2 coupling allow only lower-degree products; fourth difference or sixth moment scaling still needs further weighted concentration/active form estimates. Thus only Q4 O(n²) and local ≤3 weak-drive transfer paid here, not Q6 O(n³). Nonzero low background and actual ρ_H|L low flux/weighted score terms remain as previous report; clamped invariant isn't that conditional. No acquisition, no Gate D PASS.
