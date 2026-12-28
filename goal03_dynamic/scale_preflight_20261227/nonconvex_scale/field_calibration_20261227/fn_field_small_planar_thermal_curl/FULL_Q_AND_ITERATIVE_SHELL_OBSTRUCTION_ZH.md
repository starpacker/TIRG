# 真 passive clamped thermal curl 向 full Q / 多壳迭代的精确欠项

Complement to actual small-planar thermal curl and root nonzero slow-background/free energy results. No physics integration. Original fixed h, actual active Gate D not inferred.

## 1. Audit broad slow bounded background and local free energy

tirg_nonzero_low_thermal_curl/REPORT_ZH.md correct under its stated c>0, ũ lower/upper bounded (original 1/3), bounded slow x, 3L below H. Quartic strong monotonicity yields c||δY||²+ũ||δY||₄⁴/24, stationary comparison error O(n²); require ũ lower bound for true Q4 uniform. Radial Gibbs energy moment recursion yields coarse E Q4^m=O(n^m) by induction on E(y·∇F)F^(m−1). Gaussian tangent linear covariance op O(1/V), grid Bernstein O(R³) log sup correct, actual forcing estimates O(n² logR). Pullback derivative exists by finite-R smoothness, strong contraction uniform in bounded x neighborhood of same slow support and polynomial moments; no actual active derivative. Exact trace inverse identity rank only f and derivative f finite bandwidth, not 1/f; derivative and trace boundary cost correct. Thus actual clamped passive nonzero bounded slow x curl O(n^1.5 sqrt logR+nδK+L/R). Complementary prior small planar theorem obtains stronger local Hess symmetry derivative control but only shrinking amplitudes.

tirg_nonzero_shell_free_energy/REPORT_ZH.md: convex interpolation t Hess A+(ũ/2)[(1−t)x²+t(x+y)²] positive, t-weighted quartic difference gives Eδ²+t Eδ⁴≤Ct²n². Hence exact true cubic expectation difference O(t n²) via Cauchy δ × y² and true Q4 O(n²); Gaussian odd cubic zero. Integrate log partition derivative yields actual interaction error O(n²); trace logdet rank/stiffness, C1 and C2 tangent coefficients correct. No claim of full effective potential for arbitrary retained low background.

## 2. Exact full Q vs conditional high Schur correction

Work passive genuine reversible L in engineering D=1 (or insert D consistently), P conditional low, Q high-centered. Let S=−Q L Q with closed form, S_H conditional high diffusion gap, S_L^Q low derivative form restricted Q; true S=S_H+S_L^Q. B0=Q L P. For low smooth q_g, instantaneous FULL high corrector w_g=S^-1 B0 q_g. Thermal test U_f=Σ_i E_i^HH ∂_i q_f (matching high block and low wavevectors as in root). Then exact
 <∇_H U_f,∇_H w_g>=<Q U_f,B0 q_g>−E ∇_L Q U_f·∇_L w_g.
The first term is the clamped instantaneous thermal covariance; anti part equals conditional thermal curl and leading local gradient cancels in prior theorem. Second term is true low feedback, not absent. Indeed
 ∇_L Q U_f=Σ_i (E_i−W_i)∇_L∂_i q_f−Σ_i ∂_i q_f∇_L W_i, W_i=E[E_i|L].
Even for linear q_f only second term survives. More generally write R q=W·∇q, then W derivative part of correction w.r.t. q_f is
 +E [Σ_i ∂_i q_f∇W_i]·∇w_g
 = E∇(R q_f)·∇ w_g − E[Σ_i W_i∇∂_i q_f]·∇w_g.
For linear q_f exact equals −<B0(R q_f),S^-1 B0 q_g>. Let C=B0* S^-1 B0 true selfadjoint positive semidefinite low Schur operator. Antisymmetric mean correction (linear q_f,q_g) is
 −<R q_f,C q_g>+<R q_g,C q_f>=<q_f,(C R−R† C) q_g>.
Thus even W local gradient does not imply vanishing: symmetric positive response matrix C and symmetric Jacobian W need not commute. E.g. C=diag(1,2), J_W=[[2,1],[1,2]] positive symmetric gives nonzero commutator. This algebraic example is not actual M1; it proves no cancellation from symmetry of each alone. Actual directional commutator or additional conditional invariant structure needed.

Engineering E^eng=R E^phys, ∇_X W^eng=√R ∇_ψ W^phys=O(√R n) in slow directions. Multiplying by physical g_R~R^-1/2 gives O(n), same natural scale of leading thermal response, not extra power from prior O(1) high corrector energy. Centered E_i Hess-q_f term can be cheaper (Var E^eng=O(n/R) conditional), but mean derivative feedback remains. The original actual active S and full time retardation are harder still. This is exact static passive full-Q obstruction; not proof all physical terms actually large.

## 3. Why simple successive-shell error summation fails, and a valid shrinking-annulus aggregate

At x=0, take independent reference Gaussian high fields y_A,y_B of disjoint shells, each actual reference stiffness safe and pointwise mean square z_A,z_B=Θ(n_A),Θ(n_B) by translation. Exact derivative of true normalized quartic marginal free-energy at ũ=0:
 (1/24) E∫(y_A+y_B)^4 = (z_A+z_B)^2/8.
Individual shell zero-background corrections sum (z_A²+z_B²)/8, missing cross term z_A z_B/4. With many shell densities summing fixed n_tot, cross total is Θ(n_tot²), not Σ n_j²→0. This demonstrates even at first physical perturbative derivative why one cannot ignore effective couplings after each shell.

Sequential exact elimination of A before B would include at this order new retained local mass contribution (ũ/4) z_A ∫y_B², i.e. mass shift ũ z_A/2; a local log potential approximates this only if its control extends to retained y_B. But y_B high-ish, not deterministic bounded slow x: P_H x³ generally nonzero, x high derivatives/extensive support, and preceding nonlocal error estimates were only on slow backgrounds. Higher local interactions and residual nonlocal derivative feedback then alter next shell stiffness and forces. This is a concrete missing closure, not permission to iterate static proof on altered interaction.

A valid weaker aggregate: partition one shrinking outer annulus with total n_tot→0, radial spread δ_K=O(n_tot+R^-1), safe stiffness a. Direct one-shot true free-energy theorem yields
 U_eff(x)-U(x,0)−const = Σ_j (n_j/2)∫log(1+ũ x²/(2a_j)) +O(n_tot²+n_tot δ_K+L/R),
for fixed slow bounded x and any representatives a_j of subshell stiffnesses (variation≤Cδ_K, log uniform Lipschitz). No boundary error per subshell because proof integrates union in one shot. This is a first-order additive local correction across a shrinking total shell, not actual repeated elimination/effective-action closure. For finite total density, order-one cross effects must genuinely be included. One possible controlled framework is analytic local potential with uniformly positive safe-shell Hessian and bounded complex strip derivatives (P_H V'(x) exponentially small for analytic nonlinear function of truly slow x), plus independent uniform nonlocal residual estimates at the next retained shell's typical amplitudes. Neither second requirement nor full physical parameter flow is yet established.

No new physical integration, Gate D remains NOT PASS.
