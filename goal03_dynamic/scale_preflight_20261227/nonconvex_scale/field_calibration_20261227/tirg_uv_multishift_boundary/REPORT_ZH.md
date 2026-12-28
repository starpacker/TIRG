# Original sharp UV 多步 low transfer 的格点边界定理：任意有限整数 shift，planar loop perimeter

要处理 three-vertex one-loop weak g²u high covariance terms，不可将 multi-step high mask 都替换成单一 output charge。这里严格证明 actual retained sharp lattice sphere 的 leading weighted surface for ANY fixed finite shifts, and planar triangle perimeter; 不调用格点球高精度结果或数值拟合。它只支付数学 UV boundary coefficient，不证明 full dynamic diagrams 全部已经列出。

Let finite S⊂Z³ with 0∈S, fixed independent R. D_R(S)=∩_{s∈S}(B_R−s) ⊂ B_R, B_R Euclidean radius R. h_S(n)=max_{s∈S} n·s≥0. Desired
 **lim_{R→∞} Σ_{p∈Z³∩(B_R\D_R)}1/(9|p|²) = (1/9)∫_{S²} h_S(n)dΩ.**
q_p=9|p|²+m fixed m>0 gives same limit. This is not a change of original UV cutoff; D_R arises because every internal momentum in one actual perturbative loop must belong to original retained ball.

## 1. Volume loss

For r n along ray and fixed s, |rn+s|≤R iff positive upper radial root
 r≤−n·s+sqrt(R²−|s|²+(n·s)²)=R−n·s+O_S(R^-1),
uniform n. D_R contains origin for large R; intersect all gives r_D(n)=R−h_S(n)+O(R^-1).
Hence
 Vol(B_R)−Vol(D_R)=R²∫ h_S(n)dΩ+O(R).
Latent lost points lie R−O_S(1)≤|p|≤R; weight1/(9|p|²)=1/(9R²)+O(R^-3).

## 2. Exact leading lattice discrepancy o(R²) via smoothing and oscillatory boundary (self-contained)

Need not assume domain counts equal volumes at order R². For arbitrary fixed nonzero reciprocal lattice k, divergence theorem for sphere-patch boundary:
 ^hat{1_D}(k)=−[1/(2π i |k|²)]∫_{∂D} (k·n_x)e^{-2πi k·x} dS_x.
Sphere patch center −s parameter x=R n−s, outward n. Patch condition all s' true:
 n·(s'−s) ≤−|s'−s|²/(2R).
Thus indicator Ω_{s,R} on sphere converges in L¹ to exposed normal cone Ω_s={n:n·s=max_t n·t} (ties great circles measure0 for distinct shifts). Patch normalized integral is
 ∫_{S²}1_{Ω_{s,R}}(n)(k·n)e^{-2π i R k·n}e^{2π i k·s}dΩ.
Replace by Ω_s in L¹ with o(1) error. Rotate axis to k: dΩ=dθ dz for z=n·k/|k|, integrate θ to obtain L¹(z) on [−1,1]. Riemann–Lebesgue gives this oscillatory integral→0. Thus for every fixed k≠0,
 **|^hat{1_D}(k)|/R²→0**, and uniform bound ≤C_S/|k| after division R², since boundary is finite sphere patches. The same is true for B_R and for D_{R±ε}(S) with fixed ε (replace R by R±ε). Edges are surface-null.

Choose nonnegative smooth mollifier φ_ε of integral1, support radius ε. Sandwich indicators by convolution:
 1_{D_{R−ε}}*φ_ε ≤1_{D_R}≤1_{D_{R+ε}}*φ_ε
 (triangle inequality for all shifts). Smooth compact convolution Poisson summation:
 Σ_{p∈Z³}(1_D*φ_ε)(p)=Vol(D)+Σ_{k≠0} ^hat{1_D}(k)^hatφ_ε(k).
At fixed ε, Schwartz decay and uniform R²/|k| bound give dominated convergence: nonzero frequency sum=o_ε(R²). Volume difference of D_{R±ε} vs D_R ≤C_S ε R²+o(R²), union of sphere layers or radial bound. Divide sandwich by R², limsup absolute discrepancy≤C_S ε; then let ε→0. Therefore
 **#(Z³∩D_R)=Vol(D_R)+o(R²)** 
uniform in R→∞ for each fixed finite S. This argument does NOT give an O(R) lattice error; only leading needed. For single shift, previous integer lattice-string method gave O(R^-1) weighted error stronger.

Combining both counts, number of lost lattice points/R²→∫h_S. Weight replacement error O(R^-1) using lost count O(R²). The desired weighted limit follows. No high moment equilibrium approximation involved.

## 3. Planar case: polygon perimeter

For S all in fixed plane, let planar convex hull C. On sphere h_S(n)=sinθ h_C(φ), area dΩ=sinθ dθ dφ. Then ∫h_S dΩ=(π/2)∫₀^{2π} h_C(φ)dφ=(π/2) perimeter(C). Last identity elementary Cauchy support/perimeter for convex polygon (on each normal cone h=v·n, integrate summing edge differences; degenerate segment use twice length). Thus
 **L(S)=π perimeter(conv S)/18.**
For two shifts {0,a}, perimeter=2|a|, reproduces π|a|/9. For three shifts {0,s,t}, even degenerate,
 **L=π(|s|+|t−s|+|t|)/18**.
For low b,c planar original physical modes, this pays nonanalytic geometry of a genuine multi-step retained high loop rather than treating it as output-only. Further finite-volume weighted denominators have same limit if their leading symbol at outer shell is c/(9R²) uniformly; all subleading terms O(R^-3) per lost lattice point vanish. It remains necessary to identify all dynamic coefficient time placements and effective high loop vertices; this lemma alone is not Gate D nor actual u=1. No new physical integration.
