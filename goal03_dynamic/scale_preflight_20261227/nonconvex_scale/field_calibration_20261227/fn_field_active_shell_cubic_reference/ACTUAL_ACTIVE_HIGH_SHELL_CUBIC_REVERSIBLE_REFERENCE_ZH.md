# 真物理薄高壳：exact reversible cubic reference 与主动非梯度余项的改进缩放

Pure mathematics, no new physical samples, numerical paths, model/camera/confirmation changes. Original normalized physical high H, V=R³,n=N_H/V, K=−Δ_phys=9|k|²/R²≤9, ũ=1/3,g̃=.02√3. Thin annulus width δ in radial |k|/R about k*>0, K*=9k*², δK=K|_H−K*I, ||δK||op≤Cδ. Safe A=K+r̃≥c>0. This is clamped high analysis at x=0 or fixed bounded finite low background; **not true active conditional** (low probability flux remains). Uses previous actual thin-shell fourth moment and Q4 powers, not Gaussian substitute.

## 1. Actual exact eigenshell is reversible, not merely contracting

For real y∈H, product rule before projection:
    |∇phys y|² = y K y −(1/2)K y².
P_H commutes with K, gives exact actual quadratic active drift
    B(y)=g̃ K*/2 P_H y² + ℛ(y),
    ℛ(y)=g̃[P_H(y δK y)−(1/2)δK P_H y²].
On exact single Laplacian eigenshell δK=0, remainder identically zero. Actual clamped drift is then precisely reversible gradient, not just small nonequilibrium:
    U_ref(y)=½〈y,A y〉+ũ∫y⁴/24−g̃ K* ∫ y³/6,
    b_ref=−∇_y U_ref.
Stationary true interacting Gibbs exp(−V U_ref) d y, detailed balance because actual scalar potential. Hess_ref=A+ũ/2 P_H M_{y²}P_H−g̃ K*P_H M_yP_H; completing square yields ≥c_ref I, c_ref=c−g̃²K*²/(2ũ)≥c−.1458. Thus if c_ref>0 exact uniform contraction, BL/LSI true cubic+quartic Gibbs. Translation symmetry and H excludes zero ⇒ actual E_ref y(x)=0 even though sign parity broken, local linear field subGaussian proxy n/c_ref via LSI, all fixed local moments O(n^(p/2)); no Gaussian law assumption. Single eigenshell has n→0 in 3D (lattice rank ≤O(R²)), and even if c_ref≤0 quartic confining still reversible (only strong convex conclusion fails).

## 2. Thin annulus remainder L2 improves relative drive by extra √δ

Use already-proved smooth radial extension multiplier L4 bound of δK on H (its Euclidean kernel L1 O(1) after amplitude δ and width δ in d=3, interpolation with L2 O(δ) yields L4 op O(√δ); torus periodization uniform R). Therefore at any field y,
    ||ℛ(y)||₂ ≤ |g̃|[||y||₄||δK y||₄ + .5||δK||op ||P_H y²||₂]
                ≤ C|g̃|(√δ+δ)√Q4(y).
Earlier actual clamped zero-background theorem proves E_A Q4=O(n²) with uniform margins c>.2187, c4=K*+r̃−C√δ >3.9366. Actual clamped invariant thus ℛ L2 ≤C|g̃| n√δ for δ small (no path contraction assumed). Sync stationary coupling to true reversible cubic reference (passive original would be weaker because it keeps gradient quadratic drive as error). Same Brownian, reference monotone c_ref:
    E||y_A−y_ref||²≤c_ref^-2 E||ℛ(y_A)||²,
true finite-R stationary coupling via time averaging, translation average gives pointwise L2 equality at x=0. Hence local normalized field L2 error **O(|g̃|√(nδ))** (raw field O(|g̃| n√δ)).

Density n~δ only under suitable thick-enough annulus: lattice count N_H= (volume of spherical shell)R³+O(R²), so n comparable δ asymptotically for δ≫1/R (e.g. first R→∞ for fixed small shell fraction then δ→0). Do not replace δ by n for an arbitrary ultra-thin or sparse sequence. Under comparable n, relative error O(|g̃| n), an extra √n over original passive reference.

## 3. Actual normalized clamped composite arrow tends to zero (not full camera KL)

Actual high radial Q4^m bounds prior: E Z^m=O(n^m), E Q4^m=O(n^{2m}) for all fixed m. Reference true cubic Gibbs same by LSI; both uniform fixed moment margins. Spatial neutral/quadratic source O_a≈∫ e_a y² ≤Z times bounded external mode; cubic C_a=∫ e_a y³ ≤√(ZQ4) times mode bound. Thus normalize quadratic by n, cubic by n^{3/2}, all fixed moments bounded (not claims for arbitrary local p>4). At each time under stationary synchronous coupling, contrast normalized composite L1 ≤C |g̃|√(nδ) via one difference in L2 and actual fourth norms. Interpolate L1/L4 to normalized L2 ≤C(|g̃|√(nδ))^(1/3). For two-time stationary centered products of these finitely many normalized composites at any fixed t (including original .004 in consistent normalized time), subtract the reversible reference product and use Cauchy on each arm; reference antisymmetric moment exactly zero. So actual clamped normalized composite arrow ≤C(|g̃|√(nδ))^(1/3). Under δ~n this is O((|g̃| n)^(1/3)). This is not an upper on entire conditional detector KL or all hidden directions, nor on original actual M1 arrow. It shows active self-shell non-gradient response is smaller than treating entire quadratic vertex as irreversible; on an eigenshell exactly zero despite nonzero drive. No critical scale or low propagation transfer proven.

## 4. Fixed finite low background x: additional gradient reference and commutator

As previous bounded background theorem, x real finite low support, ||x||∞≤M, D1=||∇phys x||∞=O(M/R), D2=||Kx||∞=O(M/R²), pure x³ and |∇x|² outside H so high projections zero. Product rule mixed term:
    2P_H∇x·∇y = P_H(x K y+y Kx)−K P_H(xy)
                 = P_H(y Kx)+P_H(x δK y)−δK P_H(xy).
First term is symmetric linear gradient on high. Set true reversible reference potential
    U_ref(x,y)=U_pass(x,y)−g̃K*/6∫ y³−g̃/2∫(Kx)y².
Here U_pass includes actual full quartic at x+y and quadratic terms, not quartic replaced by y. Remainder now ℛ(y)+g̃[P_H(x δK y)−δK P_H(xy)] where mixed bracket exactly P_H[M_x,K]y, antisymmetric as real operator on H. Bounds on its L2 operator norm:
    ≤2Cδ M, and ≤6D1+D2
(second by ordinary product commutator K and ∥∇phys y∥≤3∥y∥). Use minimum. Reference Hess completes square in ψ=x+y:
    H_ref≥[c−g̃²K*²/(2ũ)−|g̃| ||(K−K*)x||∞]I;
indeed −g K*y−g Kx=−g K*ψ−g(K−K*)x. Thus strong convexity may hold uniform for bounded small M, same actual coupling contraction. On exact eigenshell even with this fixed low background the actual clamped drift is gradient (pure low force if present can be included as constant linear potential; scope here excludes it).

Actual active Q4 bound from prior bounded-background theorem E Q4=O(n²+M⁴n), E Z=O(n) with d0,d4 margins. Coupling consequently
    ||y_A−y_ref||_{L2(space×law)}≤C|g̃|[√δ(n+M²√n)+min(δM,M/R)√n].
For M≤C√n and δ~n gives O(|g̃| n^{3/2}) raw. True reference radial and Q4 moment powers at same x can be proven by same actual Q4 generator: self K*/2 P y² active-shaped term bounded by K*/2≤4.5 rather than27 from full ∇y², coefficient (3g²/(2u))(K*/2)²≤.10935 in Q4 completion; linear Kx forcing gives D2² Z, x y² and x² y quartic cross same as old bounded background proof. With safe uniform positive margins, E Z^m=O(n^m), E Q4^m=O(n^{2m}) for M≤C√n; radial cross term g∫y²Kx bounded by |g|D2 Z, self cubic radial still ≤(9|g|/2)√(Q4 Z). Thus same composite moment difference estimates in spatial averages under fixed deterministic background. Nonconstant x breaks translation symmetry, no uniform pointwise local moment transfer asserted. No derivative w.r.t x or averaging w.r.t actual low law inferred.

## 5. What remains for TIRG

This isolates actual self-high quadratic vertex gradient part exactly, and gives improved active clamped remainder on finite fraction thin shells. However real full active conditional law at a given B camera observation is not invariant under high clamping; low conditional probability current and derivative/memory terms do not vanish merely because clamped self shell reversible or near-reversible. Need actual signed conditional low-flux/score bounds and matching physical p,J at full fixed movie. Non-shell cross vertices not included. No entire critical Jp theorem or Gate D PASS. No new physical data.
