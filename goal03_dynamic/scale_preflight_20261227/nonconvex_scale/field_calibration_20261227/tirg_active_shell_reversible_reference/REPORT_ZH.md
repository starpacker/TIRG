# 实际主动高壳的精确 gradient 分离：单本征壳完全可逆，薄壳真非梯度余项随壳宽下降

数学-only；physical normalized clamped high SDE at fixed low background x (initially x=0), ∂t y=−(K'+r̃)y−ũP_H(x+y)³/6+g̃P_H|∇phys(x+y)|² + noise √(2/V). Original physical g̃=.02√3,ũ=1/3. H 是证明中的高 shell，**原 full physical cutoff/low coupled law 不改**。这是真 clamped system 的恒等式，不是 true active conditional invariant.

## 1. Exact eigenshell: active high local term is gradient

For high y,
    P_H|∇y|²=P_H(y K'y)−½ K'P_H y².
If all retained high modes have same K*=K', then exactly

    P_H|∇y|²=(K*/2)P_H y².

This is gradient of cubic scalar potential, so at x=0 that **actual active clamped eigenshell is exactly reversible**, not just contractive:

    U_rev(y)=½〈y,(K'+r̃)y〉+(ũ/24)∫y⁴−(g̃ K*/6)∫y³.

True Hess(y)≥c−g̃²K*²/(2ũ) if safe quadratic c>0, by completing square in y. Original physical K*≤9 => penalty ≤.1458. If positive margin, exact true cubic-plus-quartic Gibbs with noise 2/V; all stationary time reversal arrows vanish for every observable and lag. A single eigenshell has vanishing rank fraction in thermodynamic limit, not whole active model.

## 2. Thin annulus cubic reversible comparator with explicit non-gradient remainder

Write K'=K*I+δK on H (K* near outer or any representative). For y shell,

    B_H(y)=g̃ (K*/2)P_H y² + R_H(y),
    R_H=g̃[P_H(y δK y)−½δK P_H y²].

First term included exactly in true reversible comparator above. The second can include gradient and non-gradient, but whole residual small unconditionally at clamped stationary state under safe thin-shell hypotheses. Use δ = physical annulus width (outer safe near constant K*), ||δK||op=O(δ). A smooth radial extension of (K'−K*) restricted shell yields L4 op ≤C sqrt(δ) by finite-volume periodized L1 kernel bound O(1) plus L2 O(δ) interpolation (proved independently in true thin-shell active Q4 report). Sharp projection P_H is used only in L², no assumed uniform L4 projector.

Hence for any shell y,
    ||R_H(y)||₂ ≤ C|g̃| sqrt(δ) ||y||₄².
At true clamped active stationary, E Q4=O(n²), n=N_H/V, so ||R_H||_{L2(ρ_A)} ≤ C|g̃| n sqrt(δ). Reversible comparator drift strongly monotone margin d_rev>0. Synchronous stationary coupling actual A to **cubic reversible** P (not just passive quartic) gives

    (E||y_A−y_rev||²)^1/2 ≤ C |g̃| n sqrt(δ)/d_rev.

Because δ~n for thin fixed physical annulus, relative field scale √n error O(|g̃| n). True rev moments: evenness not required, translation invariant high shell excludes zero so mean0; strict convexity gives all fixed local subGaussian moments O(n^{p/2}), and global composites accordingly. Actual active Q4^m/Gaussian-free global composite moments from prior proof all fixed orders.

For normalized quadratic/kinetic Z,O by n and cubic C by n^{3/2}, L1 difference O(|g̃|sqrt(nδ)); L1/L4 interpolation L2 O((|g̃|sqrt(nδ))^{1/3}), so stationary two-time signed normalized composite arrow uniformly ≤C(|g̃|sqrt(nδ))^{1/3}. When δ~n this is O((|g̃|n)^{1/3}), and exact δ=0 arrow vanishes. This is a strict **clamped physical thin shell reversibility approach**, stronger than coupling to passive quartic which counted gradient cubic as if irreversible. It does not give full field TV, derivative wrt low or actual coupled flux.

## 3. Fixed low finite-charge background exact cross split

If pure low |∇x|² high projection vanishes, cross
    2P_H(∇x·∇y)= [M_x,K']y + P_H M_{K'x} y,
where M_x=P_H multiplication by x P_H, commutator ordinary real skew. The symmetric second term is gradient, added to reversible comparator potential (-g̃/2∫ (K'x)y²). First is O(M/R)||y||₂ for fixed low support, M=||x||∞. Cubic comparator Hess now
    K'+r̃ + (ũ/2)(x+y)² −g̃ K* y −g̃ K'x
    ≥ c−g̃² K*²/(2ũ)−|g̃|(K*M+||K'x||∞),
positive for sufficiently small fixed low background and safe outer stiffness. In old actual bounded-background clamped estimate E Q4≤C(n²+M⁴ n), EZ=O(n). Thus sync error against reversible comparator same background is
    O(|g̃| [sqrt(δ)(n+M²√n)+M√n/R])
under its positive Hess margin and prior d0/d4 conditions. For nonconstant x, spatial norm/coupling only (translation invariance not assumed). This is exact conditional clamped algebra; actual full low background contains many retained modes, not necessarily fixed or slowly varying.

No physical acquisition/confirmation or acceptance change. The proof shows why a high infinitesimal active shell can be nearly reversible even at fixed physical g, but low coupling/current feedback, conditional vs clamped, and full critical movie still essential. Gate D NOT PASS.

Lattice nuance: n~δ is a radial-volume relation for fixed thin shell as R→∞, or varying δ≫R^-1 with lattice error controlled; not for every ultra-thin sequence or exact eigenshell. The uncombined general bound O(|g̃|√(nδ)) for normalized field remains kept. For fixed low x supported low charges, cross commutator can alternatively be bounded by C min(δ M,D1+D2) where D1=||∇phys x||∞,D2=||Δphys x||∞, preserving exact eigenshell gradient cross part. Nonconstant x reversible reference higher global Q4 moments use same Lyapunov test with self gradient multiplier K*/2≤4.5 rather than full derivative Bernstein27 and small linear Kx, under stated safe margins.
