# 真物理 high shell：active clamped Lyapunov、单谱壳收缩与实际条件 resolvent 的加权债

Mathematics only, no physical sampling, no numerical integration, no parameter/camera/protocol changes. Model in normalized physical high variables ψ=X/√R, V=R³, actual normalized generator time L=V^-1Δ_ψ+b·∇_ψ, K_phys=9|k|²/R², max K_phys≤9, ũ=1/3,g̃=.02√3. Safe high subspace H with κ_k=K_phys+r̃≥c>0. Low background x clamped, y high, ψ=x+y. True active b_H=−A y−ũ P_H[(x+y)³]/6+g̃ P_H|∇phys(x+y)|² (other clamped terms included as appropriate; H excludes zero uniform field). Distinguish clamped stationary law from true active conditional rho_H|L; latter has actual low flux. This complements passive high Schatten locality, not a transfer claim or Gate D result.

## 1. Broad-shell radial dissipativity for actual clamped high (x=0)

Set Z=||y||², Q4=∫y⁴≥Z² on normalized unit torus. Projection drops in radial pairing. Actual active radial term exactly
    g̃∫ y |∇phys y|² = −g̃/2 ∫ y² Δphys y,
so |.| ≤(9|g̃|/2) sqrt(Q4 Z) by max K_phys. Complete square with half quartic restoring gives
    〈y,b_H(y)〉 ≤ −[c−243g̃²/(4ũ)] Z −ũ Q4/12.
Physical penalty 243×.0012/(4/3)=.2187. Entire quartic absorption instead gives .10935 but loses Q4; keep half for moments. This proves genuine clamped finite-R inward drift, global existence, invariant law uniqueness by ellipticity and quartic confining drift (local smooth finite dimension), and uniform clamped radial moments if c>.2187, n=N_H/V bounded. Actual L Z = 2n+2〈y,b_H〉 ⇒ stationary E Z≤n/(c−.2187), E Q4≤12n/ũ (use cutoff and coercive quartic). Higher radial moments via L Z^p and diffusion correction 4p(p−1)Z^{p−1}/V, yield fixed moment uniform by induction. Even c lower than .2187, quartic Q4≥Z² controls large Z with uniform moment constants over fixed compact c, but no positive quadratic margin.

This uses actual active polynomial, no assumed Gaussian and no weighted Bernstein. At x≠0, subtract drift at clamped y=0 and use (x+y)³−x³=3(x+y/2)²y+y³/4, cross active radial =−g̃∫ y² Δphys x plus low forcing; finite-R confining persists, uniform moment constants need suitable clamped background norms/forcing. Radial dissipativity does not imply synchronous global contraction or weighted Poincare. Clamped stationary law differs from true conditional law.

## 2. Rigorous actual clamped path contraction on exact one Laplacian eigenshell

Actual DB Jacobian evaluated on any real increment w∈H,
 〈w,Db_H(y)w〉=−〈w,A w〉−ũ/2∫ψ²w²+2g̃∫w∇ψ·∇w
              =−〈w,A w〉−ũ/2∫ψ²w²−g̃∫w² Δphysψ.
If H contains only modes with same K_phys=K*, then Δphys y=−K*y. Hence Δphysψ=−K*ψ+(Δphys+K*)x. Complete square exactly pointwise in ψw:
 〈w,Db_H(y)w〉≤−[c−g̃²K*²/(2ũ)−|g̃| ||(Δphys+K*)x||∞] ||w||².
At x=0 physical penalty at K*≤9 is ≤.1458. With any fixed positive margin m, exact same-noise contraction rate m (normalized time), semigroup Lipschitz gradient bound, clamped stationary symmetric Poincare gap≥m in diffusivity-normalized form V^-1 E|∇f|², LSI entropy ≤2/(mV)E|∇f|² by usual stationarity integration. True interacting nonreversible clamped result, no passive comparison. But single sphere eigenshell rank at most O(R²) (integer lattice count using fixed first two coordinates at most O(1) third hits), n_H→0, not finite volume fraction shell needed for previous Schatten locality. In broad annulus ψ residual (Δphys+K*)y cannot be controlled pointwise relative to ||ψ w|| by ordinary sup/operator norm. Need a weighted Bernstein or weighted directional form. Original degree3 SOS at R3 is not uniform higher R. No claim broad-shell path contraction.

## 3. Passive weighted multiplication controls active Jacobian in normalized Witten form, not transport

At x=0 true high conditional Gibbs μ has Hess U≥c, s=∇_ψ log(ρ_H|L/μ_H|L). Root actual weighted multiplier proof applies to any centered linear eval ℓ_j=∂phys,j ψ(z) (even Gibbs), squared evaluation norm sum over j ≤9N_H. For any real/vector w(ψ,z) use p=2 weighted multiplier estimate pointwise then Minkowski across space/components:
    ||w ∇physψ||_{μ×space,2}
       ≤3√(n/c)||w||_μ + (6√n/c) V^-1/2 ||D_ψ w||_μ.
This leverages true strongly convex quartic comparator, not independent w,ψ. Since ||∇phys w||≤3||w|| when w∈H, true DB active Jacobian contribution to μ-paired quadratic form ≤
    a0 ||w||² + a1 ||w|| d,
    a0=18|g̃|√(n/c), a1=36|g̃|√n/c, d=V^-1/2||D_ψ w||.
Young by θ d² gives a1²/(4θ)||w||². Thus active Jacobian is a uniform relative form perturbation of high Witten **diffusion+Hess** on μ; in sufficiently thin fixed high fraction n small, this bound has arbitrarily small form constants if c uniform positive. This is a genuine physical scale estimate, no R3 Gaussian proof. However active scalar generator transport B·D_ψ, B=g̃P_H|∇physψ|², cannot simply be added as skew in μ. Ordinary div_ψ B=0 exactly (sum over real basis e_i∇e_i is derivative of constant spectral norm), but weighted div_μ B=−V B·G, G=∇U. Consequently
    〈w,B·D_ψw〉_μ=(V/2) E_μ[|w|² B·G].
Potentially extensive; sign and weighted price not paid by Jacobian estimate or radial dissipativity. Passive Witten relative form alone is not actual active resolvent coercivity. For clamped true active invariant law this scalar transport cancels in the stationary energy of full L, but passive weighted multiplier transfer then requires actual score form below. No circular use of clamped LSI.

## 4. Actual active conditional weighted score and low-flux bottleneck (precise sufficient condition)

At x=0, or any fixed background where eval ℓ_j centered relative to μ (for nonzero x add μ means and explicit ∇phys x), transfer multiplier to true conditional ρ_H via f√h, h=dρ_H/dμ_H (positive finite-R), localize. Let s=∇_ψ log h. Exact derivative D(f√h)=√h(Df+.5 s f). Then
    ||w ∇physψ||_ρ ≤3√(n/c)||w||_ρ
       +(6√n/c) V^-1/2 ||D_ψ w||_ρ +(3√n/c) V^-1/2 ||s w||_ρ.
Thus active Jacobian cost ≤a0 ||w||²+a1||w||d+a2||w||e, where a2=18|g̃|√n/c, e=V^-1/2||s w||. A precise sufficient *actual directional form* is e²≤ε0||w||²+ε1 d² uniform in the relevant Poisson gradient/tensor class. Then Young controls this by (a0+a2√ε0+(a1+a2√ε1)²/(4θ))||w||²+θ d². No such weighted score estimate follows solely from Eρ|s|² or relative entropy; w unbounded and potentially concentrated on score tails. This is the exact new debt, not bare global conditional Fisher.

Also actual normalized true high generator L_H with low clamped, but evaluated in true ρ_H|L, is not stationary. For compact w,
    〈w,−L_H w〉_ρH = V^-1 EρH |D_H w|² − .5 EρH[|w|² (L_H^*ρ_H)/ρ_H].
True full stationarity L_H^*ρ+L_L^*ρ=0 gives L_H^*ρ_H/ρ_H=−(L_L^*ρ)/ρ=div_L(ρ v_L)/ρ, where normalized v=b−V^-1∇logρ. This exact physical low flux term, not zero even under static matching, needs upper relative bound (e.g. half pairing ≤δ0||w||²+δ1d²) in same directional class. Given sufficiently small such δ and weighted score ε, normalized actual high Witten coercivity follows by c margin and θ+δ1<1, allowing resolvent perturbation. Both conditions unproved; do not assume true conditional high invariant or passive gap.

Even pure clamped x=0 active invariant, E |s|²≤V² E |B|² from true stationary gradient balance; ordinary unweighted L4 Bernstein (not weighted) ||∂phys,j ψ||₄≤3||ψ||₄ ⇒ E||B||²≤729g̃² E Q4=O(1) by §1. Hence full score Fisher/V may be O(V), and relative entropy ≤O(V) from passive LSI. Not enough for small local affinity or weighted form. For actual conditional law root exact low flux adds further signed debt. The genuine finite-R broad-shell radial and passive Jacobian bounds above, and exact narrow eigenshell active contraction, therefore do not transfer existing passive two/three-point directional locality to true actual active conditional critical family. No new physical data, no Gate D.
