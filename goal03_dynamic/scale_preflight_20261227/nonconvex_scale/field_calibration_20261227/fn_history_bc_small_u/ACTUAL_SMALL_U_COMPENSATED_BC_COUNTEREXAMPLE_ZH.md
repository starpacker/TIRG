# 真小正 u 相互作用反例：静态 SH/均匀场精确补偿，原固定 h 的 b,c J² 响应仍非零

2026-12-28。仅数学 proof，不作物理积分。原 R3 柱 Fourier 球（123实模）、K=9|k|²、h=.004、同 b,c power geometry，r=1。这里改变 u 为充分小但严格正的真实相互作用系数，研究独立物理 λ,J,H 参数数学族。**不是原冻结 u=1 的结论，不是临界极限，也非 Gate D。** 目的为严格反驳“SH/短时曲率抵消加上相互作用即可保证固定时距箭头抵消”的普遍逻辑。

## 1. Mathematical family and uniform passive continuity

真实 finite-R drift notation
 b_{u,λ,J,H}=−(K+I)X−(u/6)Pφ³+λ Vλ+J VJ+H e0,
 Vλ=−P|∇φ|²−2P(φΔφ), VJ=2P(φΔφ).
在 passive λ=J=H=0, u≥0, true Gibbs μ_u∝exp[−〈X,(K+I)X〉/2−u∫φ⁴/24]，strong convexity≥1。All fixed-order moments uniformly bounded for u in compact [0,u0], either density comparison with μ0 or radial stationary Lyapunov. u=0 Gaussian mean0 with q_k=K_k+1.

为在 u=0 附近也定义二次源的真参数响应，引入仅数学 auxiliary stabilizer:
 b^stab=b_{u,λ,J,H}−[κ(λ²+J²)/6]Pφ³.
固定 R finite dimensional trigonometric unit-sphere compactness gives c_R>0: ∫φ² w²≥c_R||X||²||w||² (nonzero trig polynomials product not identically zero). Quadratic V derivatives bounded |w·D(λVλ+JVJ)w|≤C_R sqrt(λ²+J²)||X||||w||². Extra negative quartic Hessian −κ(λ²+J²)c_R||X||²||w||²/2 absorbs by Young into ≤C_R²/(2κ c_R)||w||². Choose κ sufficiently large so total Db_sym≤−I/2 uniformly u≥0, λ,J,H in neighborhood. H does not affect Hessian. Thus actual nonexplosive unique stationary diffusions, stationary radial moments uniformly bounded across these small parameters (b(0)=H e0 bounded, inward drift by monotonicity). This avoids any unproved Gaussian perturbation normalizability or Novikov.

At u>0 fixed the unstabilized original-style family itself retains global contraction in a sufficiently small neighborhood, by using original u quartic Hessian to absorb O(|λ|+|J|)||X||||w||² (radius may shrink as u↓0). We use stabilizer only to establish uniform differentiability/continuity at common passive line; later remove its influence on arrow coefficient.

## 2. Rigorous stationary sensitivity continuity (no trajectory computation)

Construct stationary two-sided passive X_t^u by actual contractive pullback driven by common additive Brownian, r=1, with uniform actual Lp moments. For u small compare same-noise OU X^0:
 d|X^u−X^0|/dt≤−|X^u−X^0|+(u/6)||P(φ^0)^3||.
This follows monotonicity of b_u with difference b_u(X^0)−b_0(X^0) as forcing. Integrate from −∞, Minkowski yields ||X_t^u−X_t^0||_{Lp}≤C_p u uniformly t. Actual passive Jacobian propagator J^u(t,s) solves ∂tJ=Db_u(X_t^u)J, ||J||≤e^{−(t−s)}. Variation of constants with Db_u−Db_0=−u D(Pφ³)/6, true moments of X^u gives
 ||J^u(t,s)−J^0(t,s)||_{Lp(op)}≤C_p u (t−s)e^{−(t−s)}.

At passive parameter line any direction B_l=ℓ Vλ+VJ+H1 e0 (or independent basis probes) has actual stationary tangent Y^u:
 Y_t^u=∫_{−∞}^t J^u(t,s) B_l(X_s^u)ds.
For parameter-linear perturbation with stabilizer along λ=ℓ ε,J=ε, second path tangent Z^u solves
 Z_t^u=∫_{−∞}^t J^u(t,s)[D²b_u(X_s^u)[Y_s^u,Y_s^u]+2 DB_l(X_s^u)Y_s^u+C_l(X_s^u)]ds,
 C_l=−(2κ(ℓ²+1)/6)P(φ^u)^3 is ∂²_ε b^stab, explicit reversible gradient.
Same formulas for general parameter Hessian by polarization. Uniform moments and exponential contraction imply finite Lp of tangents for every fixed p. For continuous bounded ℓ(u),H1(u), polynomial difference inequalities + X^u,J^u convergence + dominated integration imply Y^u,Z^u→Y^0,Z^0 in all fixed Lp.

Justification actual differentiation of stationary pullback, not a formal score: start finite past at deterministic state, differentiate finite-dimensional random flow w.r.t drift parameters; additive noise leaves deterministic tangent variation equations. In common stabilized neighborhood, uniform contraction and radial moment estimates above give uniform finite-p first/second tangent integrals. As past time→−∞, trajectories converge exponentially in Lp; Jacobians and tangents converge on each fixed window via polynomial coefficient differences and dominated stochastic moments, remote tail controlled by e^{−(t−s)/2}. These estimates hold uniformly on compact small-parameter neighborhood and for passive u in [0,u0]. Uniform limits of C² expectation functions with their first/second tangent derivatives justify C² parameter response of stationary polynomial moments and fixed finitely-many-time polynomial correlations (including products at 0,h). For each u>0 fixed unstabilized neighborhood same argument (radius may shrink) applies. No need differentiate any limiting critical law.

Therefore exact actual first derivatives of mean X0, static SH, and second derivatives of original b,c F(h)=E[S_b(X0) S_c(X_h)−S_c(X0) S_b(X_h)] at passive line extend continuously to u=0. Finite h=.004 fixed throughout.

## 3. Independent exact static compensation in actual small u

Let C_u(λ,J,H)=(μ_{u,params} SH, μ_{u,params} X0), SH=Re μ[X_a X_b bar X_d] (same b,c,e geometry by cubic symmetry). At λ=J=H=0 both odd means zero by field inversion (true passive μ_u even). Gaussian u=0 derivatives:
 ∂λ SH=72/(10·19·46)>0,
 ∂J SH=−77.28/(10·19·46),
 ∂H SH=0 (three distinct nonzero modes, uniform Gaussian field shifts zero mode only),
 ∂H μX0=1.
Thus Jacobian ∂_(λ,H) C at u=0 determinant72/(10·19·46)>0 (∂λ μX0 allowed nonzero). Actual derivatives continuous by §2, so determinant nonzero for all sufficiently small u>0. Ordinary local implicit function theorem at each such u in unstabilized neighborhood gives C² λ_u(J),H_u(J) with λ_u(0)=H_u(0)=0 and
 **μ SH=0, μ X0=0 EXACTLY** for all sufficiently small J (not just linear order). Field inversion transforms (λ,J,H)→(−λ,−J,−H), so uniqueness implies both compensation curves odd. The independent directions are determined only by physical static criteria, not by the time-arrow output.

First slopes ℓ(u)=λ_u′(0), H1(u)=H_u′(0) from the actual 2×2 response solve, continuous at0. At u=0, ℓ(0)=77.28/72=161/150, H1(0)=−(ℓ(0)−2) E_γ∫|∇φ|², from true zero-mode stationary mean equation (r=1). This equals old Gaussian Wick-order field compensation. For u>0 neither Gaussian value assumed; only convergence. Can also define stabilized-family compensation with same first slopes, since κ(λ²+J²) has zero first derivative at passive. For either family compensation is odd, second λ/H derivatives at zero vanish.

## 4. Transfer true finite-gap quadratic arrow coefficient; stabilizer removable

At any passive u, reversible generator means F(h)=0. First derivative of power F in any odd quadratic/constant source is zero by global field sign: f,g powers even and the entire perturbation sign changes under inversion. Along compensated curves,
 F_u(J;h)=c_2(u) J² + o(J²)
with c_2=½∂²_J F at passive (fixed h), via actual stationary path tangent proof above. For stabilized family, c_2(u) continuous at0 by §2 and continuous compensation slopes.

Order-two auxiliary stabilizer changes second derivative of drift by conservative quartic gradient C_l, and changes Z tangent through linear response to C_l only. At each passive u, this extra response coefficient to C_l is zero in arrow: family with only quartic coefficient perturbed is exactly reversible for every small parameter, so derivative of F(h) vanishes for all h. Chain rule/corresponding tangent equation transfers the same c_2(u) to original-style fixed-u unstabilized family. Higher λ,H compensation derivatives at0 vanish by odd uniqueness; even without this, first response of F to those directions zero. Thus no changed physical quartic at final u>0.

At u=0, root independent exact arithmetic fixture COMPENSATED_SH_BC_GAUSSIAN_RESPONSE_ZH.md and JSON gave
 −988/10^9 < c_2(0) < −987/10^9
at h=.004, λ/J=161/150 and mean compensation. It is actual derivative of the stabilized family, not merely formal: stationarity differentiated on each finite-degree Wick word is valid by uniform moment/tangent proof; first/second stationary recurrences and finite-time Duhamel coincide with fixture. Reversible ε² stabilizer contribution cancels as above. Hence by continuity there exists u_*>0 such that all 0<u<u_* retain c_2(u)<−987/(2·10^9)<0. For each such interacting u and sufficiently small nonzero J,
 **F_u(J;.004)<0, despite μ SH=μ X0=0 exactly.**

Original R3 geometry: b+c outside cutoff; true power curvature identity (row-output Db convention) for Fbc=μ[S_bP_h S_c−S_cP_h S_b] at this physical independent λ,J is
 Fbc''(0+)=−8 J(K_c−K_b) Re μ[X_b X_(c−b)bar X_c].
Reversible λ, mass, field have symmetric Jacobians and disappear. Cubic x↔y gives triangle SH. Therefore exact compensated curve with SH=0 yields **Fbc''(0+)=0 for every small J, while true fixed h=.004 arrow is nonzero**. Independent circular detector power products preserve expectation even with noise; no new simulated movie needed. Pure J eigenfield label at finite scale need not be pure odd-solenoidal. Static curvature does not determine actual dynamic response.

## 5. Limits

This proves existence of a genuine positive quartic interacting family in original finite R3 geometry (r=1, sufficiently small u>0) showing insufficiency of single compensated SH/curvature for finite-gap J² exclusion. It does NOT supply explicit numerical u_* or J neighborhood, nor assert result at original u=1,g=.02, nor fixed physical critical trajectory R→∞. No inference about Wilson p/J exponents, actual p_R calibration sufficiency with richer independent probes, or overall Gate D. The example rules out universal symmetry/static shortcut, not the possibility of an actual critical cancellation proved by additional physical input. Zero new physical integrations.
