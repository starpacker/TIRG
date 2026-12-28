# 原 M1 的 b,c 双模功率：真实固定帧距的加权有号传播上界（无需高阶 Taylor）

2026-12-28。原 actual continuous stationary Galerkin、固定 g,H=0、原相机 A 的 b,c（经 cubic x↔y 与 B 的 b,d 完全共用）、同一 .004/5 frames detector。只数学，零新物理积分；不证明 Gate D。目标是避免此前 degree10/absolute L³ 定价损失，建立明确的 p_R J_R 源上端，而不是把单个静态曲率自动外推 h。

## 1. Actual power witness 与 truly physical sign variables

设 f=(|X_b|²−P_b)/P_b, g=(|X_c|²−P_c)/P_c, P_i=actual steady powers (normalization fixed at same box)。f,g under R parity even（B 的 c/d naming irrelevant），h=.004。
 F(h)=E_{ρ+}[f P_h^+ g−g P_h^+ f].
这是原 detector 每条边中心化功率差的真实均值（σ_noise independent, subtract noise power or unconditional mean）；4条邻边平均保持时间奇性。实际共用边缘 exact by spatial cubic symmetry. The goal concerns this physical power moment, not all neutral pair statistics or full KL automatically.

True partners bσ=b0+σ b1, ρσ, ρ_s,d. vσ=bσ−∇logρσ. V_s=(ρ+v++ρ−v−)/(2ρ_s), V_a=(ρ+v+−ρ−v−)/(2ρ_s), both div_ρs-free. E=b0−∇logρ_s=−P_grad^(ρ_s)(d b1), V_s=E+d b1=P_sol(d b1). Actual
 Q:=b1−V_a=∇d−d E.
No d→±1 division. True mathematical pure-odd reference drift
 bσ⁰=∇logρ_s+σ V_a,
 Kσ its semigroup, same stationary ρ_s, Kσ†=K−σ. R_*Kσ=K−σ, R-fixed f,g, thus Eρ_s[fK_h^σg−gK_h^σ f]=0 exactly (finite h any θ). By actual previously proved reference existence via stationary superposition, local smooth positive densities and nonexplosion under fixed-R stationary ρ_s; initial true ρσ≤2ρ_s, reference also defined at ρσ-a.e. states. The actual-reference drift difference
 **δbσ=bσ−bσ⁰=E+σQ=(1−σd)E+σ∇d.**
This nonsingular exact source is parity asymmetry, not assumed small global.

## 2. True one-arm Duhamel with proper stationary weighting

For any physical f, define Δ_f(t)=P_t^σ f−K_t^σ f. Exact forward Duhamel
 Δ_f(t)=∫₀ᵗ P_(t−s)^σ [δbσ·∇K_s^σ f]ds.
Since actual P^σ stationary contraction in L²(ρσ),
 ||Δ_f(t)||_{ρσ}≤A_f^σ(t):=∫₀ᵗ ||δbσ·∇K_s^σ f||_{ρσ} ds.
This purposely propagates ACTUAL semigroup on left, not assumed contraction in common ρ_s. Only reference derivative weighted in actual stationary arm. Formula valid by first smooth compact truncation/localized generator Duhamel then limits if displayed L² costs finite; actual true finite-R polynomial f,g have second moments, and K_t f L²(ρσ) by ρσ≤2ρ_s. If reference gradient fee fails integrability, set A=∞ (no false upper). No derivative of skew drift needed.

For s∈[0,h], U=P_(h−s)^σ f,V=P_s^σ g; U0=K_(h−s)^σ f,V0=K_s^σ g. Define W(U,V)=U∇V−V∇U. Exact actual stationary forward-only derivative of 〈U,V〉 yields
 F(h)=∫₀ʰ 〈vσ,W(U,V)〉_{ρσ} ds
 (all σ same observed F by R transformation). Pure odd reference F0=∫〈σVa,W(U0,V0)〉ρ_s=0. Since ρσvσ=ρ_s(Vs+σ Va),
 F=∫〈Vs,W(U0,V0)〉ρ_s +∫〈vσ,W(U,V)−W(U0,V0)〉ρσ.
Expand W difference =W(ΔU,V)+W(U0,ΔV). Weighted vσ div-free lets move derivatives OFF the error:
 〈vσ,W(ΔU,V)〉=2〈ΔU,vσ·∇V〉,
 〈vσ,W(U0,ΔV)〉=−2〈ΔV,vσ·∇U0〉.
Therefore exact **signed propagation upper at the original h**:
 |F(h)|≤
  ∫₀ʰ |〈V_s,U0∇V0−V0∇U0〉ρ_s| ds
  +2 ∫₀ʰ A_f^σ(h−s) ||vσ·∇P_s^σ g||_{ρσ} ds
  +2 ∫₀ʰ A_g^σ(s) ||vσ·∇K_(h−s)^σ f||_{ρσ} ds.
This preserves true physical sign cancellation before absolute bounds. No degree10 static polynomial or L³ derivative required, no h→0. Both pure limits preserved by each bound term:
- d=0 (pure odd): E=Q=Vs=0 so error and direct flow zero;
- pure gradient drive reversible: v±=0, Vs=0; actual directional current factors vanish even if δbσ not zero.
This is stronger than raw absolute projected drift or unaudited J² counting. It is a sufficient bound on b,c signed power propagation; not a bound on all pair KL.

The physically independent critical matching payment is explicit: along true normalized physical probes f,g, prove A_f,A_g ≤p_R ξ^{o(1)} (projected asymmetry of actual perturbation on reference chains), directional actual current norms integrated on above chains ≤J_R ξ^{o(1)}, and direct V_s=Hodge(d b1) reference signed source ≤p_R J_R ξ^{o(1)}. Then entire fixed-h b,c moment cannot be stronger than p_R J_R up to subpowers. These are concrete actual source/transport conditions, not setting p_R from observed F. Existing true static SL/SH intervals prove no such source norms; global parity Fisher/energy can be much larger. Conditional high-shell coercivity and actual critical time normalization remain independent. Thus no claimed scale bound yet.

## 3. Correct normalization: raw power direction not full angular/VL score

Use original detector observed normalized centered powers and 4-edge mean O. Highest-degree pure noise component is (1/4)Σ_(j=0..3)[B_j C_(j+1)−C_j B_(j+1)]/(P_bP_c), B_j=|η_bj|²−ν_b,C_j=|η_cj|²−ν_c. Independent circular complex noises, these eight products mutually orthogonal; each variance ν_b²ν_c². All lower-chaos terms orthogonal conditionally to pure-noise component. Therefore
 E O²≥(1/2)(ν_b/P_b)²(ν_c/P_c)².
If both physical relative SNR noise ratios are nonzero and ξ^{o(1)} (including inverse), the lower variance pays normalization: above actual |F| bound would imply this witness squared standardized amplitude ≤p_R²J_R² ξ^{o(1)}. This does NOT upper bound all neutral pair posterior directions or full K_* ratio; actual strongest event/other angular sectors still need separate control.

## 4. Related exact raw single-gap formula with first gradients only

As independent derivation, raw p=(F++F−)/2,q=(F+−F−)/2 in actual joint sign, A=[[L0,B],[B,L0]], B=b1∇. For left/right raw chain U,V as above, Wp=p_U∇p_V−p_V∇p_U, Wq=q_U∇q_V−q_V∇q_U, Wx=q_V∇p_U−q_U∇p_V. Starting from exact raw parity telescope:
 Ψ=p_U q_V−q_U p_V, Ξ=p_U q_V+q_U p_V, Ξ(h)−Ξ(0)=f q_h^g−g q_h^f.
Along true chain ∂sΞ−L0Ψ=2(q_U L0p_V−q_V L0p_U)−2(∇p_U·∇q_V−∇q_U·∇p_V)+p_U Bp_V−p_V Bp_U+q_U Bq_V−q_V Bq_U.
In ρ_s IBP for L0=S_s+E∇ cancels all mixed gradient terms, and combining P_grad(d b1) from raw formula gives exact
 F(h)=∫Eρ_s[Vs·(Wp−Wq)+2 d b1·Wq+2(∇d−dE)·Wx]ds.
Only first gradients, no L0 derivative. In orthogonal label coordinates u0=p+dq,u1=sqrt(1−d²)q, true joint Dirichlet = Eρ_s[|∇p+d∇q|²+(1−d²)|∇q|²]; q∇d is controlled by previous odd barrier when weighted appropriately. This raw formula is useful for signed cancellations but separate absolute term estimates may fail gradient-only zero; the weighted reference bound in §2 preserves both zeros by construction.

## 5. Original R3 certified curvature & minimal finite-gap SIGN preflight (not upper theorem)

For unnormalized powers S_b,S_c, Fraw(h)=μ[S_bP_hS_c−S_cP_hS_b]. True active curl original Fraw''(0+)=8g(K_c−K_b)SH, second sum triangle b+c outside original R3; genuine SH certified negative. Inherited exact interval [−.0002333414546979314976,−.0002227004111624599296] (see ACTUAL_NEUTRAL_POWER_SECTOR_ZH). At R≥4 b+c enters, new hidden triangle signed source (must not drop for critical family).

Direct difference Fraw(2h)−2Fraw(h) exact double integral F'' and removes F'; unsigned M3 threshold .05567510. For any global Poincare gap≥1 in original R3, Cauchy-product absolute proxy ||L†Sb||||L²Sc||+||L†Sc||||L²Sb||≥4 sqrt(P_bP_c)>.1261 using old Pb≥.047734,Pc≥.020851. This lower is on selected absolute proxy, not actual F''' or remainder, so no large absolute moment computation worthwhile.

Signed source ODE as prior ab preflight: α=2q_b=41.948,β=2q_c=95.948, F=(centered raw); (∂+α)(∂+β)F=S(t)=μ[(L†+α)f P_t(L+β)g−(L†+β)g P_t(L+α)f]. K=(e^-αt−e^-βt)/(β−α), H=∫K, C=K+(α+β)H. F(2h)−cF(h) c=C(2h)/C(h) cancels F' exactly. Exact Fraction alternating Taylor bounds (BC_SIGNED_ODE_BUDGET.json SHA 80b7cebc3f6c4b10d7b2693fcd8b9be3d9b52ac4e933bd8e7fb7c9ba329b8dcd, source included) give c≈1.9524974773853572, D=H(2h)−cH(h)≥9.39021498981609e−6, static signal≥2.09120473913593e−9. Q1=∫W s ≤4.72095084913179e−8, Q2 triangle upper ≤1.56583743213788e−10 for M2=sup|S''|. Thus sufficient strict sign if Q1 |S'(0)|+Q2 M2 <signal (S' alone<.04429626; M2 alone<13.35518). Actual degree10 static source & dynamic remainder unpaid; old ab graph doesn't automatically transfer. No fixed-gap sign inferred.

Conclusion: new exact actual finite-gap propagation upper with real asymmetry-source × actual irreversible-flow conditions, independent of high derivative ansatz and no full hidden density ratio. This is concrete rigorous interface for user's next critical step, not already proven ξ subpower. No new physical runs, no Gate D PASS.
