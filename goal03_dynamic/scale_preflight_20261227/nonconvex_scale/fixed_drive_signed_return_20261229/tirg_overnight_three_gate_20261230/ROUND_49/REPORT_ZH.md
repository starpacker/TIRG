# 夜间并行轮 49：原真实 field–mass 联合 Fisher 的不可恢复正比例下界，任意软方向与完整连续历史

**Gate D OPEN。** 0 新物理积分。继 ROUND44 causal residual、ROUND45 active-only path loss，本轮将实际热反馈债变成一个严格 first-gate response / Gate3 information-projection 定理：对原 full continuous 3D M1，任何低波 field 与 mass 的联合微扰方向，即使完整无噪连续低场路径已知，也永久丢失严格正比例的完整路径 Fisher。真正利用 actual high conditional bridge，既非 clamped 近似，亦不假设静态独立、临界性、均匀混合。微扰只用于原参数的数学导数，不进行独立共轭场实验，不修改原零外场固定驱动或任何确认条件。

## 1/3. 从逐 Fourier mode 到任意软子空间单位组合：uniform irreducible force covariance

取原 finite R full stationary X，V=R³, b=−9KX+tX−P X³/18+aP|DX|². t=−τ∈[0,.234]. Mathematical low cube L，β∈[.218,.30]；soft linear space E_s 为所有 |physical wavevector|≤.03 的 real Fourier linear combinations，dimension d_s/V→(4π/3)(.03)^3. Let e∈E_s with ||e||₂=1, may be localized; **do not assume uniform ||e||∞**. F_e=b_e=<e,b>. High gradient F_e,H=P_H[−e X²/6−2a div(e DX)] (linear restoring term orthogonal high).

Use ROUND44 smooth multiplier S support ±.8 e_x radius .19, plateau .175, and A bumps ±.4 radius .07 inner .04. The exact second difference of f_e=S F_e,H under X±3 φ_x (φ_x localized A packet) now holds **for arbitrary e**, not merely one mode:
  f_e(X+3φ_x;x)+f_e(X−3φ_x;x)−2f_e(X;x)=−3 C_R e(x),
  C_R=V^-2 Σ_{p,q same-sided A} A(p/R)A(q/R)>10^−7.
Reason: same-sided u packets sum within .14 of ±.8; adding any soft k≤.03 hits S=1 (radius .17<.175), opposite sided sum within .17 of zero hits S=0. Thus exact Fourier factor **same C_R for every soft k**, not an approximate derivative argument. Packet norm V||φ_x||²≤.003, true Fisher matrix ≤10.3 V I gives TV(X±3φ_x,X)<.27 uniformly x. For e(x)≠0, r_e=5×10^−8:
 if all three |f_e|≤r_e|e(x)|, second difference ≤4r_e|e|<3 C_R|e| contradiction. Hence P(|f_e(X;x)|>r_e|e(x)|)>.15.

Define w_e(x)=clip to [−|e(x)|,|e(x)|] of f_e(x), v_e=S w_e. Then
  **E <v_e,F_e,H>=E∫w_e f_e≥.15 r_e²∫ e²>3×10^−16=:c_e.**       (1)
Unlike previous basis-mode clipping, amplitude envelope follows e; localization does not cost sup norm.

For any derivative of S up to K, absolute smooth convolution kernel has uniform L1 (periodized Schwartz kernel). Thus deterministic envelopes for |v_e|,|Dv_e|,|Kv_e| given by these absolute kernels * |e|, each L²≤C||e||₂=C, and L¹≤C. Even if e localized and sup grows with R, actual symmetry E X⁴(x)=Q≤59.38, E|DX|²(x)=G<.55 gives
  E||Db(X_u) v_e(X_s)||² ≤ C
for any s≤u: bound each |v| and derivative by deterministic envelope, integrate true pointwise stationary moment. No false independence of v_e(X_s) from X_u. Actual temporal continuity also uniform: E|X_u(x)−X_s(x)|²=E||X_u−X_s||²≤C|u−s| (translation and true aggregate drift/noise), same for D increment by band≤1, and E|X_u²−X_s²|(x)≤C√|u−s|. Hence if v_e chosen from X_s, E D_v F_e(X_u)≥c_e/2 for all u−s≤Δ with one sufficiently small fixed Δ independent e,R. Pair error estimate uses deterministic ∫|e| envelope_v≤C, not ||e||∞.

ROUND44 adapted path shift over final interval, v known from its start, leaves entire simultaneous low history unchanged. Small-ε Girsanov differentiability valid at each finite R (v sup finite there), averaged score budget ≤C_Δ V by envelope above uniformly R/e even when ε-neighborhood depends on R. E score|observed low history=0, expectation directional derivative≥c_e/2. As in ROUND44:
  **E Cov(b_{E_s}(X_t)|entire low continuous history) ≽ (c_f/V) I_{E_s},**
uniform c_f>0 (finite initial history requires t≥Δ).
This strengthens old trace/individual-mode residual bounds to **positive definite hidden predictive innovation in EVERY soft linear direction**, not assuming residuals independent. Constants tiny but strict. Still thermal force predictability (even at a=0), not time irreversibility by itself.

## 1/3. Joint field & mass: nondegenerate hidden integrated-force sensitivity for every mixed direction

Take deterministic parameter direction (e, λ) with e∈E_s, ||e||²+λ²=1. Mathematical perturbation b→b+h(e−λ X) at fixed original stationary initial μ (mass sign chosen so λ>0 increases τ). No new protocol: this is only derivative of original path law. Define radial F_R(X)=<X,b>
  =−9||DX||²+t||X||²−∫X⁴/18+a∫X|DX|²,
and mixed force F_{e,λ}=b_e−λ F_R. Uniform nonzero bounded high derivative pairing can be proved even if linear field and mass contributions cancel in first order:

**Case small |λ|.** Normalize ê=e/||e||. Use v from (1) for ê. True radial derivative
  D_v F_R=−18<DX,Dv>+2t<X,v>−(2/9)∫X³v
               +a∫ v|DX|²+2a∫X DX·Dv.
Deterministic envelopes L²/L¹≤C and true translation moments E|X|³≤Q^(.75), E|X DX|≤sqrt(zG), etc imply E|D_v F_R|≤C_Rad uniform in e,R. Choose fixed λ0>0 small so ||e||≥1/2 for |λ|<λ0 and λ0 C_Rad≤c_e/4. Then E D_v F_{e,λ}≥c_e/4 independent direction.

**Case |λ|≥λ0.** Use second smooth high multiplier S_m supported ±.5 e_x radius .14, plateau .12 (min x .36>cube .30). Choose localized shift ψ_x from real even nonnegative bumps A_m centered ±.5 radius .035 inner .02, normalized Fourier coeff V^-1. V||ψ||²≤.0004 eventual; actual stationary TV per unit shift ≤.5 sqrt(10.3*.0004)<.033. Let f_{e,λ}=S_m high gradient of F_{e,λ}. Highest cubic piece is +(2λ/9) S_m X³ from radial quartic; field contribution degree2, other radial drift terms degree≤2. Third finite difference under shifts X+jψ_x (j=0,1,2,3):
  Δ³ f_{e,λ}(X;x)=(4λ/3) S_m(ψ_x³)(x).
All Fourier bump terms nonnegative in the constant at x. For two positive and one negative inner A_m packets (and reverse), sum within .06 of ±.5 where S_m=1. count/V>.00003 per inner ball hence S_m(ψ_x³)(x)>2(.00003)^3>5×10^−14=:c_m. Strict magnitude >(4/3)λ0 c_m independent e and x. Put r_m=λ0 c_m/12, 8r_m below difference. At least one of four values abs>r_m; sum TV of shifted laws ≤6*.033<.2. Consequently P(|f_{e,λ}(X;x)|>r_m)>.2, uniformly x. Choose v=S_m clip_1(f_{e,λ}), deterministic sup,D,K envelopes bounded. Then E D_v F_{e,λ}=E∫f clip(f)≥.2 r_m²>0, independent R/e/λ.

Both cases provide v∈hidden high, chosen from X_s, uniform positive initial pairing c_0>0. Temporal difference of radial derivative costs C√|u−s|: X³ difference pointwise expectation by local Cauchy between ΔX second moment and stationary X fourth moment; |DX|² and X DX differences analogously. Combine with deterministic envelopes above and e norm≤1. Thus one fixed very small Δ>0 yields
  **E D_v F_{e,λ}(X_u)≥c_0/2** for all s≤u≤s+Δ, all normalized directions. 
True Db v mean square bounded uniformly in both cases (envelope proof), no higher local moments or q-marginal symmetry assumed. Both high supports outside cube L. All numeric constants merely strict geometry; do not pretend useful practical magnitude.

## 1/3. Exact observed Fisher loss for original true path, even complete low history and all bridge endpoints

For field–mass perturbation h(e−λ X), fixed actual μ initial, standard same diffusion Girsanov score:
  S_{e,λ}(T)=√(V/2)∫_0^T <e−λ X,dW>,
  F_full(e,λ)= E S² = (VT/2)[||e||²−2λ m e_q+λ² z],
because e mean overlaps only q, m=E q, z=E||X||². Finite R small-h likelihood derivative in L² from true Q exp tail (linear drift perturbation, controlled). This is path Fisher at original parameters, not stationary measure derivative under h (would require separately perturbed initial density). True observed low path score is conditional expectation, and exact information loss E Var(S|low path). For arbitrary e,λ (Euclidean normalized), full Fisher≤(VT/2)(1+z)≤4.355 VT.

Exact Ito endpoint identity:
  S_{e,λ}(T)= (V/2)[<e,X_T−X_0>
       −(λ/2)(||X_T||²−||X_0||²−2n T) − ∫_0^T F_{e,λ}(X_u)du],
n=dimension/V. Given full endpoints, score uncertainty entirely integrated mixed hidden force. Fix small interval length Δ from above. Choose smooth/hat θ≥0 zero endpoints, peak1, integral Δ/2, v chosen from initial full X_s. Shift only hidden trajectory ε θ v; preserves entire low history, endpoints and earlier full past. This is exactly ROUND44 likelihood derivative with E Z_v|O=0, O=low path and full endpoints (and can include outside interval observations preserved by shift). For test F_int=∫ F_{e,λ}:
  E[(F_int−E[F_int|O]) Z_v]=E∫ θ D_v F_{e,λ} ≥ c_0 Δ/4.
Score variance E Z_v² ≤ C V/Δ (choose Δ≤1, ||θ'||² integral O(1/Δ), actual Db v energy controlled as above). Therefore
  **E Var(F_int|O)≥ c_Δ/V, c_Δ>0 fixed, independent R and normalized mixed direction.**        (2)
Consequently E Var(full interval score|O)≥c_Δ V/4.

Partition [0,T] into n_T=floor(T/Δ) full intervals plus remainder. Enrich low observer by giving full states at all boundaries. Original Markov full diffusion conditional bridges independent given endpoints; further conditioning each interval's complete low path preserves product. Conditional covariance of sum of scores then adds (endpoint terms known), and lower (2) each interval under true stationary segment marginal; the remainder variance nonnegative. Removing extra observations can only increase residual variance. Thus for T≥2Δ:
  E Var(S_{e,λ}(T)|full continuous low path)≥ (V c_Δ/4) floor(T/Δ) ≥ c_Δ VT/(8Δ).
Equivalently **PSD matrix of full-vs-low path Fisher loss**
  **F_full(T)−F_L(T) ≽ c_* V T I on E_s × real mass direction, c_*>0.**      (3)
Since full matrix≤4.355 VT I, choose fixed η_f>0 with
  **F_L(T) ≼ (1−η_f) F_full(T).**
Works simultaneously for every soft mixture, including modes whose physical k→0, not just trace of fixed fraction of modes. Original noisy sparse camera is additional data processing, so likewise cannot saturate full field–mass Fisher even with ideal measurement. If d_s~const V, trace lost at least c_* V² T on these d_s field directions. No claim trace is thermodynamic EPR: dimensions, parameter directions and hidden field sensitivity are distinct.

### Physical first-gate response constraint (not static FDT)

For any low-observable A at final time, with initial μ fixed, derivative wrt original infinitesimal h equals Cov(A,S_{e,λ})=Cov(A,E[S|low path]). Hence
  |R_{A,e,λ}(T)|² ≤ Var(A) (e,λ)^T F_L(T)(e,λ).
In particular pure q field e=e0, λ=0, χ=V Var q:
  **|R_q(T)|² ≤ (1−η_f) χ T/2**  (T≥2Δ).
If true static conjugate response Χ exists and its genuine physical response time T_resp defined by |R_q|≥c|Χ|, then
  T_resp≥2 c² Χ²/[(1−η_f)χ]
provided T_resp≥2Δ. If future actual critical family has independently proved Χ~χ~R^(2−η), the response clock lower is order χ; if Χ and χ have different exponents, use exact ratio. This is not proof Χ diverges or that T_resp equals original separately defined autocorrelation clock. It demonstrates unavoidable information loss in using noisy or even full-low histories to calibrate jointly conjugate field & mass, not a false equilibrium susceptibility inference. No use of separate conjugate-calibrated experiment to modify original zero-field sensor/physics.

## 3. Related weak-drive active-score projection loss (separate limiting diagnostic)

At passive a=0 stationary P0 (same original interaction otherwise), perturb active coefficient mathematical h with **initial P0 law fixed**. Full path ratio to its time reverse derivative at h=0:
  A'_0=V∫ P|DX|²∘dX.
This follows as in ROUND45; endpoints in path ratio independent of h for fixed initial density, conservative drift cancels. Forward first score S_β and reverse S_β∘Θ difference equals A'_0. Small-h L² regularity finite R follows true Q moments/exp tail and compact Girsanov (β² pointwise bounded by C Q via derivative L4 on band). Passive moment constants valid at a=0; not extrapolating to fixed a strength or uniform in critical R.

Use same deterministic high packet loop of ROUND45. A'_0 has deterministic third finite difference magnitude >6 ε³ c_w independent trajectory. O includes full endpoints and low continuous path, invariant under shifts; E[A'_0|O] unchanged. True passive translated path TV≤C_T |ε| as ROUND45. Therefore residual A'_0−E[A'_0|O] cannot be small at all four shifts; same union argument yields
  E_0 Var(A'_0|O)≥c_T'>0
for eventual R each fixed duration T. Conditional bridge independence and additivity of action give linear time accumulation. At finite R joint small-h expansion
 I_full−I_O = (h²/2) E_0 Var(A'_0|O)+o(h²)
under common stationary initial passive reference (and reversal-compatible O). This is actual perturbative hidden **time-odd score** loss, not just scalar field Fisher or ROUND44 thermal prediction. It proves a nonzero microscopic background of the projected active score lost even with dense low movie. It neither fixes J²/Jp IR order nor supplies uniform weak-to-finite-drive remainder or original fixed-h observed nonzero tensor. Do not use quadratic coefficient of hidden UV loss as singular EPR.

**判决**：actual (1)–(3) and weak active-score loop hold on original Galerkin physical model without data acquisition. First gate actual zero-field critical family, strict A/B original frozen frame order across true ξ, independent z/θ/Jp dominance remain OPEN. This is information/response constraint, not Gate D PASS. 0 new integration, no changed cutoff/field/gate, confirmation sealed.
