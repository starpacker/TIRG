# Actual fixed-drive R3 hidden-source spectral power upper, via exact connected Wick graph audit
2026-12-30 Shanghai. Reopened mainline after overnight stall. Original R3 positive mass, fixed physical drive, no new trajectory or confirmation. This is an independent rigorous **finite-box upper** on exactly the original collaborator hidden source P(H_m), NOT a proof of a uniform negative-mass bound.

## 1. Actual source and inherited comparison
Use D=∇/R, V=R³, ψ=X_eng/√R, q=∫ψ, η=ψ−q, A=∫η², G=∫|Dη|², C=∫η³. The original actual source is H_m=aG−m A/6−C/18, with a=.18√3 and m=Eq. Its exponential-window power obeys P(H_m)≤Var_μ H_m by Jensen, no independence of its true time correlations. Use the actual R3 stationary Gaussian density-radius certificate already inherited in e22a62e31b663f295997043d7f5ea0a983f33736: ||dμ/dγ−1||₂≤.4251917227372341, q_k=9|k|²+2.974, and m∈[.333387860614901575,.618085383009601685]. Actual connected S∈[.3022081073,.3797304730]/3. No separate conjugate-field data.

Let v_k=1/[3(9|k|²+2.974)] for 122 nonzero modes and zero otherwise. Under γ, η is centered Gaussian with translation-invariant covariance c(x)=Σ v_k e^{ik·x}. Let F=H_m−Eγ H_m, F₂=a(G−EγG)−m(A−Eγ A)/6, F₃=−C/18. Gaussian rank2 and rank3 are orthogonal because no zero leg in C (the internal contractions in η³ integrate to zero). The exact Gaussian variance is r₂+r₃, r₂=2Σ[(a|k|²/9−m/6)v_k]², r₃=Eγ C²/324. Crucially retaining the active−thermal cross term reduces r₂. For any m in its certified interval, E_μ F² is a convex quadratic in m for fixed true μ, so it is bounded by the larger endpoint value. There is no fitting of m or assumption of γ-independent true modes.

## 2. Exact fourth moment of the Gaussian cubic, instead of a large hypercontractive fee
For any four spatial points, write C as Wick cubic because its integrated internal contraction is zero. All cross-Wick pairings of four degree-three vertices have no self edge. Let opposite edge multiplicities be a,b,c≥0, a+b+c=3. The possible patterns and counts under labeled half-leg pairing are:
- (3,0,0): three disconnected matchings, 108 total pairings, giving 3(EγC²)²;
- (2,1,0): 1944 connected pairings, six labeled patterns each 324;
- (1,1,1): 1296 complete-graph pairings.
The counts follow (3!)⁴/(a!²b!²c!²) for each fixed labeled pattern; check.mjs also independently enumerates all 3348 allowed actual Wick pairings.

Define w_k=Σ_l v_l v_{k-l}. The second moment is Eγ C²=6Σ_k v_k w_k, and the exact graph integral is
 Eγ C⁴=3(Eγ C²)²+1944 I_210+1296 I_111,
 I_210=Σ_k v_k² w_k²,
 I_111=Σ_{p,q,s} v_p v_q v_{−p−q} v_s v_{p−s} v_{q+s}.
The I_210 graph is a four-cycle with alternate c² and c edges; I_111 follows momentum conservation at the four oriented K4 vertices. All factors use the actual frozen *reference* covariance and original sharp ball, zero weights when outside/nonzero absent. The I_111 loop has 247728 feasible triples. Exact outward integer arithmetic verifies
 Eγ C²=.035474812730442985 (rounded display)
 I_210=.000000671592988020687
 I_111=.000000384683344751145
 Eγ C⁴=.005579513398289699,
 hence cubic kurtosis about 4.434, much cheaper than the generic chaos-fourth bound.

For centered Gaussian independent real quadratures, F₂=Σ d_i(Z_i²−1), d_i=(a|k_i|²/9−m/6)v_i. Its exact fourth moment is M₂=3r₂²+48Σ d_i⁴. Let M₃=Eγ C⁴/18⁴. Odd cross powers between rank2 and rank3 vanish under Gaussian reflection, so
 Eγ F⁴=M₂+6 Eγ F₂² F₃²+M₃≤M₂+6√(M₂M₃)+M₃ .
Use the true L² density comparison (not a physical Gaussian law) to obtain
 Var_μ H_m≤Eμ F²≤r₂+r₃+σ√[M₂+6√(M₂M₃)+M₃−(r₂+r₃)²].
All quantities computed at each outward m endpoint and maximize by convexity of actual EμF². This uses exact fourth of cubic, not any hidden assumption about actual fourth moments.

## 3. Result and scope
Exact 10⁻²⁷ grid with directed integer rounding, square roots enclosed by integer root, check both endpoints independently. Largest actual variance cap is .000576852888458946. Consequently:
 **P(H_m)<.000577, V P(H_m)<.01558, P(H_m)/S<.00573**
 in the actual original R3 mass r_R=1 box. The bound is under the same inherited stationary density certificate as B06 earlier; it is not an empirical estimate. The generic rank-specific hypercontractive route had .0021901 (V×≈.05913), so the graph fourth treatment is over 3.7× sharper in actual source power. See check.mjs and RESULT.json. No association with a finite-h camera KL.

## 4. Genuine cross-scale sufficient criterion, not an extrapolation
The same graph calculation provides a precise method if a positive comparison physical mass δ>0 is available uniformly: v_k≤C/V for all nonzero modes. Then number of modes O(V), triangles O(V²), and K4 feasible triples O(V³); Σ v_k w_k=O(V⁻¹), I_210=O(V⁻³), I_111=O(V⁻³), EγC⁴=O(V⁻²). The quadratic variance and fourth are O(V⁻¹) and O(V⁻²) respectively for bounded m,a. Hence EγF²≤C/V, sd_γ(F²)≤C/V. Importantly the needed L² density comparison is **only the scalar source distribution**: if r_F=dμ_F/dγ_F is the pushed-forward density ratio of F, then EμF²−EγF²=Eγ[(r_F−1)F²], so P(H_m)≤C(1+||r_F−1||₂)/V. No full high-dimensional χ² constraint is needed. A uniform actual scalar-source comparison would exclude χ divergence in the collaborator window −.234≤τ≤0. At present the original R3 certificate supplies this only at its actual finite positive mass; no uniform actual scalar ratio at negative mass established. Need source-direction concentration / actual low-history covariance, and cannot use the positive-mass Gaussian comparator as evidence at another τ.

Current bottleneck: actual negative-mass cross-scale power, not this finite-box numerical bound. The companion connected response ledger shows a genuine slow critical cloud would require normalized order-three/four cumulant growth with one zero-mode leg. No new samples, no confirmation, no altered Gate. Gate D OPEN.
