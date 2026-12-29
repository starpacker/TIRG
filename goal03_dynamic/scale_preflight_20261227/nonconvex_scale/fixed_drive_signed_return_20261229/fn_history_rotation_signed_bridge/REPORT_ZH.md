# Actual M1 parity-averaged two-endpoint angular bridge: remove symmetric anisotropy as standalone signed source

No new physical trajectories. Original fixed-drive sign partners Lσ=Δ+b0·∇+σ F·∇, b0=−∇H, actual stationary ρσ, reflected by global field inversion. Common b,c powers W,R are even under inversion. h=.004 fixed. F in vector-valued expressions denotes original physical active drift magnitude; denote scalar power arrow by C_h. Use ρ_s=(ρ_++ρ_-)/2, d=(ρ_+−ρ_-)/(2ρ_s), G=∇log(ρ_s/μ), V_s=−G+dF, V_a=F−∇d−dG. True div_{ρ_s} V_s=div V_a=0, V_s=P_sol^(ρ_s)(dF), G=P_grad^(ρ_s)(dF); ρσ vσ=ρ_s(V_s+σ V_a). Prior two-endpoint bridge and root Killing commutator proof audited and used.

## 1. Cross-sign reverse/forward mismatch is pure actual stationary density gradient

Define actual reached positive messages b_{σ,t}=P_{σ,t} W, a_{σ,t}=P^†_{σ,t}W (adjoint in each own stationary law). Set D_{σ,t}=a_{σ,t}−b_{−σ,t} (different from previous same-sign δ). Actual stationary reverse drift =−b0−σF+2∇logρσ. Thus exact generator difference

 Lσ†−L_{−σ}=2∇ℓσ·∇, ℓσ=log(ρσ/μ).

No bare active forcing remains in this mismatch. Duhamel

 **D_{σ,t}=2∫_0^t P^†_{σ,t-u}(∇ℓσ·∇b_{−σ,u})du.**

This uses the actual reverse propagator on left, not an assumed common invariant law. ℓσ derivative is a genuine actual density response, not assumed equal a physical p.

For root Ω=x_i∂_j−x_j∂_i, ΩW=0 laplacian commutes and [Ω,∇H_rad·∇]=0 including full external forces. Let C_Ω^σ=[Ω,Lσ†]. From true mismatch equation,

 ∂_t (ΩD_σ)=Lσ† ΩD_σ+C_Ω^σ D_σ
       +2∇ℓσ·∇Ω b_{−σ}+2∇(Ωℓσ)·∇b_{−σ}.

Here C_Ω^σ=−∇(Ω H_an)·∇−σ[Ω,F·∇]+2∇(Ωℓσ)·∇. Thus symmetric passive anisotropy only acts on D_σ (already stationary asymmetry-driven), or on separately reached b; it is not a standalone signed mismatch source. This is actual fixed-drive, not a symmetric approximate low generator. For comparison same-drive δ=P†W−PW, with S=(L+L†)/2,T=(L−L†)/2 and A=(a+b)/2,B=(a−b)/2, Ω equations have C=[Ω,S],D=[Ω,T]:
 ∂ΩA=SΩA−TΩB+C A−D B,
 ∂ΩB=SΩB−TΩA+C B−D A.
Again C cannot enter signed B without T-driven B or feedback from ΩA. Cross-sign formulation above retains physical parity better.

## 2. Exact parity-averaged signed bridge cancellation, including endpoint radial weights

At fixed t abbreviate B_σ=b_{σ,h−t}, C_σ=b_{−σ,t}, D_σ=D_{σ,t}, so aσ=Cσ+Dσ. As proved in fn_history_size_biased_angular_feedback, each sign has the same scalar C_h and exact size-biased formula

 C_h=∫_0^h E_{ρσ}[−aσ Bσ vσ·∇R+Bσ Γ(aσ,R)−aσ Γ(Bσ,R)]dt.

Average σ. Under involution (σ,t)→(−σ,h−t), B and C swap, σ changes sign. Thus the no-D mixed-sign Va term (product C B symmetric) cancels exactly, as does no-D unweighted angular-message difference (antisymmetric bracket). The remaining baseline terms are

 −∫ E_{ρ_s}[V_s·Q_t]dt,
 +(1/2)Σσ∫ E_{ρ_s}[σ d (Bσ Γ(Cσ,R)−Cσ Γ(Bσ,R))]dt,

 where Q_t=(1/2)Σσ Cσ Bσ ∇R.

The actual D terms must be kept jointly. In each actual ρσ, by symmetric Gibbs-form integration by parts (actual density, not μ),

 E_{ρσ}[−Dσ Bσ vσ·∇R+Bσ Γ(Dσ,R)−Dσ Γ(Bσ,R)]
 =−〈Dσ, H_{σ,t}〉_{ρσ},
 **H_{σ,t}=Bσ Lσ R+2Γ(Bσ,R).**

The v term combines with L_symmetric R to become complete original Lσ R. Thus **no angular derivative of Dσ itself is required**. Direct common radial mass cancels exactly from LσR (root ratio proof), and Γ(Bσ,R) is expressed by sum of Killing commutators over true bσ messages (no explicit radial mass or diffusion forcing). Therefore full exact signed bridge is

 **C_h = −∫〈V_s,Q_t〉ρ_s dt
 +(1/2)Σσ∫〈σ d, Bσ Γ(Cσ,R)−Cσ Γ(Bσ,R)〉ρ_s dt
 −(1/2)Σσ∫〈Dσ,H_{σ,t}〉ρσ dt.** (1)

All terms vanish separately if d=0 (then G=0, ρσ=μ, reverse equals opposite sign). If F purely gradient and actual dynamics reversible, original C_h=0 but remaining terms can cancel jointly; do not price them as if each were individually physical arrow.

## 3. Remove score-gradient denominator from signed mismatch payment

Pair Duhamel with H_{σ,t} in its own actual stationary law. Define Z_{σ,t,u}= (Pσ,t−u H_{σ,t}) ∇b_{−σ,u}, actual forward propagator on H. Then

 〈Dσ,H〉ρσ = 2∫_0^t Eρ_s[ ((1+σd)G+σ∇d)·Z_{σ,t,u}]du.

This uses exact ρσ∇ℓσ/ρ_s=(1+σd)G+σ∇d and adjoint relation, never dividing by 1+σd, so d→±1 not a spurious singularity. Use G=P_grad(dF) and IBP on ∇d:
 **〈Dσ,H〉ρσ = 2∫_0^t Eρ_s[d {F·P_grad((1+σd)Z_{σ,t,u})−σ div_{ρ_s} Z_{σ,t,u}}]du.** (2)

Together with 〈V_s,Q〉=〈d F,P_sol Q〉, (1) expresses the entire two-endpoint signed arrow as one d-pairing:

 C_h=Eρ_s[d Ψ_h],
 Ψ_h=−∫ F·P_sol Q_t dt
   +(1/2)Σσ∫ σ[Bσ Γ(Cσ,R)−Cσ Γ(Bσ,R)]dt
   −Σσ∫_0^h∫_0^t [F·P_grad((1+σd)Z_{σ,t,u})−σ div_{ρ_s} Z_{σ,t,u}] du dt.

This is an actual explicitly reached source with mass-free angular LR and angular message forcing, not a static score or Gaussian reparametrization. Crucially, signed radial weighting, stationary reverse correction, and opposite-sign semigroups all kept before abs. If seeking actual critical bound, sufficient is to pay this *specific projected d pairing* using independent physical p and a relative bound on combined reached Ψ_h of J size; Cauchy applied to each divergence separately may destroy pure-gradient cancellation. Existing high mass cancellation does not price div_{ρ_s}Z, nonradial quartic anisotropy, low hidden b+c feedback, or Ωℓσ. Formula gives actual minimal residual sources, not parameter-free uniform estimate. On a finite-R bounded localization one may price residual directional Lp or solve a Poisson/variational test on Ψ_h; independent critical p,J matching still needed.

## Domain and relation to collaborator full B movie

Near W=0, R bounded but LR has order 1/W and is not automatically L² in four real coordinates. All formulas proved for smooth localized angular tests, e.g. R_ε=S_b/(W+ε) with additional (known) radial mass commutator terms kept until ε→0, or on W>0 weak domain. Limit C_h exists by bounded ratio and actual W0Wh moments; LR local Lp for p<2 plus polynomial state tails, but do not automatically assert every reached Pσ H or div Z has uniform second moments. For unlocalized term-by-term identity require actual integrability; otherwise interpret signed sums by limits of exact localized identities, with no claim of finite bound. Curvature/propagator proofs use actual finite-dimensional ellipticity and existing stationary bounds; no new simulation.

Full B 5-frame marked conditional K_t needs additional conditional likelihood multipliers and their derivatives. The two-endpoint power formula does not identify that entire posterior with a scalar W-weighted bridge. Nonetheless this is a rigorous actual signed reduction of the common b,c power direction at original fixed h; identifies where radial feedback persists while removing passive symmetric anisotropy as a standalone sign source. No Gate D claim.
