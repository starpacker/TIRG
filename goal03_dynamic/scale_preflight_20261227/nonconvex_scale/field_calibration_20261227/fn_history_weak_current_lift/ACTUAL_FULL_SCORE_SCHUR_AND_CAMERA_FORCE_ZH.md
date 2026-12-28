# True full weak-current lift: eliminate low score exactly; thin-shell conditional camera force price

Mathematics-only, actual passive Galerkin Gibbs μ, low retained x and high shell y, conditional high coercivity. No new physical sampling, no original drive/acceptance change. Inherits root `tirg_full_weak_current_lift/REPORT_ZH.md`. Distinguish stationary weak current from actual finite-drive/full finite-gap movie.

## 1. Physical scale convention

In scaled coordinates Ψ=φ/√R, volume V=R³, U=V𝒰(Ψ), B_l=∇_l𝒰, G_l=∇_l U=V B_l. Conditional high Hessian≥η=cV (physical K' +r̃ high stiffness), ũ=u/R bounded. Use ordinary form a(f,g)=E∇f·∇g with **score divided by V** if one normalizes dynamic generator to L_Ψ/V and drift tangent V_phys·∇; indeed density score χ_density satisfies a(χ_density/V,f)=E V_phys·∇f. In this file χ=χ_density/V, Vfield=explicit normalized drift tangent, v=Vfield−∇χ. Clamped χ_H same convention. All formulas also hold engineering coordinates without V normalization by replacing G_l and η accordingly.

P=Eμ[·|x], Q=1−P; Π_grad is orthogonal projection in L²(μ_l;low vector) onto closure of low-only gradients (embedded in full L²μ). Π_sol=I−Π_grad on low-only vector fields. Let U_l=Vfield,l−∇_lχ_H, w=Qχ−χ_H, χ_l=Pχ. Assume these true forms well-defined; use finite polynomial core/local truncation and Hilbert closure when needed. Conditional force derivative identity for q∈Q: P∇_l q=Cov(q,G_l|x).

## 2. Eliminate χ_l exactly without requiring low global gap

After subtracting clamped high stationary equation, full score energy minimization for correction χ_l+w is

    min_{ℓ low, q∈Q} ½E[|∇_H q|²+|∇_l(q+ℓ)|²]−E[U_l·∇_l(q+ℓ)].

For fixed q, optimize low gradient over closure: ∇ℓ=Π_grad(U_l−∇_l q). Thus exact Schur form on Q

    s(q,r)=E[∇_H q·∇_H r]+E[(I−Π_grad)∇_l q·(I−Π_grad)∇_l r].

It is closed on the corresponding completed form domain (or define as completion); crucially s(q,q)≥η||q||² from conditional high Poincare. No low gap; no assuming all low modes slow. This is the Schur complement of the actual coupled generator, *not* just clamped high inverse or root A_Q (which would fix low score rather than eliminate it). Let S be positive Riesz operator of s.

Put U_s=Π_sol P U_l, U_fluc=Q U_l. For q∈Q,

    b⊥(q)=E[U_fluc·Q∇_l q]+E[U_s·P∇_l q]
          =E[U_fluc·Q∇_l q]+<F_{U_s},q>,
    F_W=Q(G_l·W).

Full exact w=S^-1 b⊥ (weak source). Low current projected against any low marginal-solenoidal W is

    <P v_l,W>=<U_s,W>−<w,F_W>
            =<U_s,W>−E[U_fluc·Q∇_l S^-1F_W]−<F_{U_s},S^-1F_W>.

This completely removes χ_l from the low projection correction. The first term uses only specific reachable conditional low gradient Z_W=Q∇_l S^-1F_W, not all low residual directions. For a finite set of camera tests, one can project U_fluc onto their reachable span without changing any pairings. Total absolute bounds (if sources L²):

    first ≤η^-1/2 ||U_fluc|| ||F_W||,
    second ≤η^-1 ||F_{U_s}|| ||F_W||.

These are safe but may crude; cannot replace reachable Z_W with generic low dimensional slow subspace without proof.

## 3. Exact PSD feedback, and why it does not imply b,c signed suppression

For solenoidal W, <q,F_W>=E[W·(I−Π_grad)∇_l q]. Hence A:W↦S^-1/2 F_W is a contraction from low solenoidal L² to high centered L² by form duality (extension by L² approximation even if F_W not ordinary L²). M=A* A satisfies 0≤M≤I. Projected low marginal current is

    P v_l = (I−M) U_s − R_fluc

in low solenoidal space, where <R_fluc,W>=E[U_fluc·Z_W]. In particular W=U_s and U_fluc ignored, same-direction feedback is nonnegative damping: 0≤<U_s,(I−M)U_s>≤||U_s||². Cross feedback satisfies |<F_{U_s},S^-1F_W>|≤sqrt(d(U_s)d(W)), d(W)=<F_W,S^-1F_W> ≤||W||². But for distinct W, off-diagonal sign unrestricted, and no relative bound by |<U_s,W>| follows: abstract PSD contraction M=[[1/2,1/4],[1/4,1/2]], U_s=e1,W=e2 has zero original pairing yet nonzero cross feedback. This does not claim this matrix occurs in original model; it proves PSD alone insufficient to control arbitrary direction. Also fluctuation term has no sign. Original b,c fixed-frame arrow is not just low stationary current; needs additional propagated score/current memory, so this argument cannot suppress entire competitor.

For raw finite-camera vector W0=g∇f−f∇g, it is generally not marginal-solenoidal: div_{μ_l}W0=g L_marg f−f L_marg g. Pair with true current equals pairing with W=Π_sol W0, but projection may involve all retained modes and lose finite-support estimates. This is another exact limitation: cannot assign the force bound below to Π_sol W0 without proving its structure/regularity.

## 4. Actual conditional camera force variance and physical shell scaling

For normalized B_l, x-fixed high conditional BL gives

    ||F_W||² = V² E Var_H(B_l·W|x)
       ≤ V ũ²/(4c) E∫|P_H(Y² W)|²,

where Y=x+y in scaled variables, W(x) is low vector represented as bandlimited spatial function; derivative ∇_H(B_l·W)=(ũ/2)P_H(Y² W). Linear low K'+r̃ contributes no high fluctuation. Define H_W²=E||P_H(Y²W)||². Then exact weak-lift absolute price

    |<w,F_W>| ≤ (ũ/(2c)) ||U_fluc|| H_W
                         +(ũ²/(4c²)) H_{U_s} H_W.

This formula tracks V correctly: η=cV, F_W has factor √V, not an unearned R^-1 suppression. First source dependence can be reduced to reachable Z_W, as above.

At **clamped bounded fixed Fourier background x** and finite-support fixed low W, for R large P_H x³=0 and P_H(x² W)=0. This is not the actual full marginal x distribution. Actual conditional high law at this background has strong convexity cV and ∇_y U(x,0)=0. Pointwise centered high fluctuations δ=y−m, m=E_x y, satisfy E|δ(z)|²≤n/c and E|δ(z)|³≤C n^{3/2}, n=N_H/V, via conditional concentration of linear field. True SD mean equation

    H0 m+(ũ/6)P_H[(x+m)^3−x³+3(x+m) Eδ²+Eδ³]=0.

Multiply by m and integrate: H0≥c, pointwise m[(x+m)^3−x³]≥m⁴/4 (quadratic in x discriminant). With bounded ||x||∞, small n, RHS terms ≤C ũ[n||m||+n||m||²+n^{3/2}||m||]; absorb quadratic and Young ⇒ ||m||²+ũ||m||_4⁴≤C n². Physical ũ bounded below positive, hence E∫y⁴≤C n², E||y||²≤C n. Constants depend bounded x and safe c,ũ, no R. Consequently at such background

    E_x||P_H(Y² W)||² ≤C ||W||∞² [n ||x||∞²+n²].

In particular x=0 gives H_W|x=0=O(n)||W||∞; nonzero fixed x can O(√n||x||∞). This is a true nonGaussian conditional camera-force estimate. It does not control full stationary shell transfer for arbitrary retained x: many retained modes can still be high-ish, P_H x²W may be nonzero, ||x||∞ uniform unproved, and U_s may involve all retained modes. Also even local bounded background estimate of squared price contains n x², whose curvature is O(n), potentially same order as generated local C2—no automatic n² suppression for b,c. Need specifically prove full low background force compression H_{U_s}, reachable fluctuation U_fluc·Z_W, and marginal solenoidal projection support/regularity, plus dynamic memory. No blanket adiabatic approximation.

No new physical samples or gate changes. Gate D unchanged.
