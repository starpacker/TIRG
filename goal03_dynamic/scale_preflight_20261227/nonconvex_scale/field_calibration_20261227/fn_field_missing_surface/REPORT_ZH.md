# 物理尺度 missing-projector 热收缩：安全高壳 double-sum 面积极限

Pure geometry and exact finite-R Gibbs Ward continuation, no physics simulation, no parameter tuning, no confirmation. See `fn_field_surface_thermal_ward/ACTUAL_SURFACE_TRACE_THERMAL_WARD_ZH.md`, `tirg_physical_mass_surface/REPORT_ZH.md`. Original b,c powers |b|=√2, |c|=√5, Δ=√5−√2. Physical scale u_R≈R/3 and r_R may be negative; low κ_l=9|l|²+r_R must **not** be inverted if unsafe. This is partial explicit scalar covariance coefficient, not full mixed kernel.

## 1. Exact safe partition

T={αR≤|t|≤R}, B_R sharp integer Fourier ball, r_R/R²=ρ_R bounded. Assume shifted t high gap κ_{a−t}≥cR² for a fixed b,c or a=0. Choose a second high mask Hβ={βR≤|l|≤R}, 9β²+ρ_R≥c' >0 (uniform) so missing-projector l contractions safely divide. M_R(t)=Σ_{l∈Hβ,t−l∉B_R}κ_l^-1, exactly even in t. Define

    D_a^safe=Σ_{t∈T,t−a∈B_R} κ_{a−t}^-1 M_R(t).

The physical term is −u_R D_a^safe Cov(S_i,S_j), using exact Ward already derived; remaining low/unsafe missing cubic is kept as original −(u_R/2)Σ_t κ_{a−t}^-1 Σ_{l outside Hβ,t−l∉B_R} E[W_a X_l Q_{a−l}], with W_a=f_j X_{−a}. For these l no new assumption κ_l nonzero or positive; cannot apply algebra dividing at possible zero/near-zero. This partition introduces no physical cutoff change, only splits proof.

## 2. Rigorous continuum leading difference

For safe l weights, standard unit-cell lattice comparison of the scaled domain intersection of ball/annulus and shifted exterior ball, whose boundaries have uniformly bounded area, gives

    M_R(t)=R mβ(t/R;ρ_R)+O(1),
    mβ(x;s)=∫_{β≤|y|≤1, |x−y|>1} dy/(9|y|²+s).

Indeed scaled integrand uniformly bounded and Lipschitz on high shell, interior cells error O(R^-1) in scaled integral, boundary cells O(R²) of O(R^-3) mass; multiplication by R gives O(1) uniform t in ball. Rotationally invariant mβ, Lipschitz in x by volume of translated ball symmetric difference. At |x|=1, angular domain cosθ<|y|/2, hence

    mβ(1;s)=2π ∫_β^1 z²(1+z/2)/(9z²+s) dz >0.

No random estimate. For D_a difference from D0, first extend all t∈T to permit a−t just outside cutoff (high positive shifted gap). Taylor w(a−t)−w(t), odd first derivative cancels because T inversion symmetric and M_R even, Hessian O(R^-4); M_R=O(R), O(R³) lattice points ⇒ internal smooth shift O(1). Then subtract lost outer t strip count π|a|R²+O(R) (root rigorous lattice count) for sufficiently large R so inner shell far from outer. On lost t, |t|=R+O(1), |a−t|=R+O(1), and

    κ_{a−t}^-1 M_R(t)=mβ(1;ρ_R)/[(9+ρ_R)R]+O(R^-2).

Therefore **D_a^safe−D_0^safe=−π|a| R mβ(1;ρ_R)/(9+ρ_R)+O(1)**;

    D_b^safe−D_c^safe=πΔ R mβ(1;ρ_R)/(9+ρ_R)+O(1).

If ρ_R→s, u_R/R→γ, the −u_R times this difference has leading **−πΔ γ mβ(1;s)/(9+s) R²**. It really enters same surface order as root trace. In b−c sign convention root partial coefficient including this safe contribution is

    lim (A_b−A_c−u_R(D_b^safe−D_c^safe))/R²
      = −πΔ [9+3s+γ mβ(1;s)]/(9+s).

This assumes ρ_R bounded and safe masks, not low positivity. At s=−3 the root trace+mass partial cancellation is lifted by this nonzero safe contribution for γ>0, but unsafe terms still unpriced and may contribute same or greater order. For s<−3 sign can compete; do not infer actual model mass or tune it to cancel. If s≥0 all missing l except absent l=0 safe in limit, and this contraction **reinforces** trace sign, cannot cancel it. Cov(S_b,S_c) factor remains (could itself vanish), and all other non-scalar terms/weighted divergence/propagation unproved.

## 3. Full nonnegative anchor and unsafe sector

For ρ_R≥0 (bounded), l=0 not missing anywhere t retained; ∑_{0<|l|<βR}κ_l^-1≤CβR by shell count, true even missing weight. Thus contribution of this low-l portion to D_a−D0 ≤CβR +O(β) by same even smooth shift and outer strip estimate; after dividing by R let β→0. Hence full D_b−D_c over R converges to πΔ m0(1;s)/(9+s) if ρ_R→s≥0; no claim of uniform O(1) remainder at s=0 without stronger mass bound. Closed positive-s anchor

    m0(1;s)=2π[5/36−sqrt(s)/27 atan(3/sqrt(s))−s/324 log((9+s)/s)],
    m0(1;0)=5π/18.

At s=0 this gives coefficient πΔ*5π/(18*9). For negative s full l inverse has potential pole; extending the integral through pole is mathematically invalid and cannot represent actual finite cutoff Ward. Keep unsafe missing polynomial, even if some low κ_l algebraically nonzero but arbitrarily close to zero. No uniform signed cancellation conclusion.

## 4. Deterministic lattice check (not physics)

`missing_surface.py` computes exact rational D via cubic orbit of t and count histogram of l shell charges. R=8,12,16; T squared fraction≥2/3; all three mathematical cases preserved including negative-mass R8 exclusion where shifted high denominator fails. Db−Dc over R:

| R | s=0,full | s=1,full | s=−3,safe l squared≥2/3 |
|---:|---:|---:|---:|
|8|.0460269|.0430707|unsafe high shift; not evaluated|
|12|.1330102|.0943948|−.0466683|
|16|.1566503|.1048837|.0197595|

Finite sizes visibly not limiting (negative safe sign change retained); proof uses exact geometry not fit. Exact rational values MISSING_SURFACE.json. No actual trajectory, no physical critical p_R proof, neither finite h nor Gate D. Need remaining unsafe weighted conditional cubic source and actual low/full mixed terms, not more geometric extrapolation.
