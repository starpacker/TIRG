# Actual passive typical thin-shell energy and sharp-box low L4: source-only shell-average control

Original full real Galerkin ball P_R, physical ψ normalization, V=R³, D_phys=1/V, actual U=½〈ψ,(K′+r̃)ψ〉+ũ∫ψ⁴/24, ũ>0, r̃ uniformly bounded, K′=K/R²≥0. All integrations below mathematical Gibbs identities, no physical samples. Previous resonant x=A cos(R/3) example shows no uniform conditional shell O(n) for arbitrary x. Here recover a *true passive ensemble shell-average* bound directly from full projected cubic, avoiding assumptions about P_H x³ or generic sharp-ball L4.

## 1. Globally bounded actual projected cubic (not unprojected L6)

Use full radial IBP, N/V bounded, to get E Q4=E∫ψ⁴≤C and E Z=E||ψ||²≤C. Now Gibbs IBP with vector P_R ψ³:
 D_phys E div(P_R ψ³)=3(N/V) E Z
   =E〈P_R ψ³,∇U〉
   =E∫ψ³ K′ψ+r̃ E Q4+(ũ/6) E||P_R ψ³||².
Since K′=−Δ_space/R² (convention factors included), first term 3R⁻² E∫ψ²|∇ψ|²≥0. Consequently
 **E||P_R ψ³||² ≤(6/ũ)[3(N/V) E Z+|r̃| E Q4]≤C.**
Does not prove E∫ψ⁶ or uniform Lp for original sharp ball projection. This projected cubic is exactly the one appearing in original physical force.

## 2. Actual unconditional thin-shell variance + mean, no false uniformity

For ANY safe high shell H, a_H=K′_H+r̃≥c, n=N_H/V, y=P_H ψ, x=P_L ψ. Actual conditional high variance trace ≤n/c by strong convexity. Conditional first-moment stationarity:
 a_H ar y(x)=−(ũ/6) Eν[P_H ψ³].
Jensen and invertibility then
 **E_μ||P_H ψ||² = E_{μ_L}||ar y||²+E_{μ_L}Vartraceν(y)
 ≤ n/c+(ũ/(6c))² E_μ||P_H ψ³||².**
This is genuine typical ensemble high energy, not all-background conditional O(n). It retains actual resonant mean via full projected cubic, and needs no bound on P_H x³.

For any partition of safe band into disjoint analytic shells H_j of density n_j,
 Σ_j E||P_Hj ψ³||²≤E||P_R ψ³||²≤C. In a fixed positive-volume safe band split into M shells of comparable density n≈1/M, at least a fixed positive fraction of shells satisfy E||P_Hj ψ³||²≤C′ n, hence E||P_Hj ψ||²≤C″ n. Choose such analytic shell independent of arrow (or bound density-weighted exceptional set). More generally for any nonnegative shell weights w_j,
 Σ w_j E||P_Hj ψ||²≤c⁻¹ Σ w_j n_j+C max_jw_j.
For w_j=n_j, a vanishing mesh yields sum O(max n_j), not an erroneous claim that every shell has uniform O(n).
This is a concrete way to use actual existing quartic moments for typical averaged safe shells, and explicitly addresses deterministic resonant background obstruction. Cannot conclude the physical outermost sharp shell is good; no averaging of original physical cutoff or changing gate.

## 3. Analytic rectangular low split pays actual L4 uniformly

Let analytic low projector B_m retain frequencies |p_1|,|p_2|,|p_3|≤m, acting on the already original bandlimited ψ. Its spectrum is automatically intersected with original P_R; it does NOT replace physical cutoff. Classical one-dimensional periodic interval Fourier projections have L^p operator norm bounded uniformly in m for 1<p<∞ (difference of modulated Riesz projections); tensor product by Fubini/Minkowski gives uniform 3D rectangle L^p norm. In particular
 **E||x||₄⁴=E||B_m ψ||₄⁴≤C_4 E||ψ||₄⁴≤C,**
without assuming uniform L4 boundedness of sharp spherical projections. Same for y=(I−B_m)ψ. Choose m≥αR inside truly safe high condition: outside box |p|≥m, so physical a_H≥c; original ball untouched. This justifies unconditional averaged directional positive thermal curvature in prior report: Markov on actual low L4 gives ≥half probability of bounded background and conditional curvature remainder is globally nonnegative. Each fixed camera direction or band-trace has actual ensemble O(n) lower shift. Uniform weak arbitrary direction lower n/(1+√N_B) as before. Does not produce order n whole-band eigenvalue, nor full active conditional convexity. Analogous fixed-charge crossed-boundary averaging can use box side length m; each axis crossings length≤|q_i| (union bound) and original ball unaffected.

This actual passive ensemble control is stronger than arbitrary conditional worst case. To complete dynamic odd memory need actual weighted source products paired with reached gradients, not simply mean shell energy; a shell with small unweighted E energy may still be correlated with rare reached direction. No uniform critical Jp ratio, no physical acquisition, Gate D unchanged.
