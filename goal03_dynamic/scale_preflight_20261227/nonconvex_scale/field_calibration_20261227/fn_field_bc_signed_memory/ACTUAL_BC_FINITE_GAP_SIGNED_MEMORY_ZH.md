# 原 M1 b,c 双功率固定帧距 signed memory：真实正交传输、parity defect 与 relative source 费用

2026-12-28，原连续 actual stationary M1，原 b=(-1,-1,0), c=(1,2,0) complex powers（共轭不影响功率），h=.004 五帧，不换 camera/新物理积分。b,c 与 B 的 b,d 完整边缘经 x↔y cubic symmetry 真正相同。承接 ACTUAL_NEUTRAL_POWER_PAIR_SOURCE_ZH.md 和 ACTUAL_NEUTRAL_POWER_SECTOR_ZH.md。本结果给精确 finite-gap signed transfer，非 h→0 Taylor，不证数值固定 h 排零或临界 Jp 上界。

## 1. Actual two-power Mori memory and signed finite-gap identity

f=S_b−P_b, g=S_c−P_c, S_k=|X_k|², P_k=E S_k. Their real covariance Σ strictly positive definite (true full smooth density, distinct modes); use e=(f,g) Σ^-1/2 as real orthonormal two-vector, choose positive orientation. P orthogonal projection on this two-dimensional span in actual Hilbert. Q=1−P. L actual stationary generator contraction; A=PLP represented in e basis. f,g∈D(L,L†) (polynomial source, actual score growth/tail, cutoffs), hence off-diagonal PLQ and QLP extend bounded finite-rank. L−(PLQ+QLP) is closed generator by bounded perturbation and dissipative (diagonal blocks); Lumer gives contraction on Q, U_t=e^{t QLQ}. No global gap assumed. R(t)=P e^{tL}P is a real 2×2 contraction, R(0)=I. Projected exact Volterra
 R′=A R+∫_0^t K(t−s)R(s) ds, K(t)=P L Q U_t Q L P.
Proof via solve Q component with zero Q initial data. For Re z>0 (or larger if needed) Schur complement gives Rhat=(zI−A−Khat)^−1. Inverse matrix difference yields exact Laplace Rhat−Rhat^T=Rhat[(A−A^T)+(Khat−Khat^T)] Rhat^T. Invert in time:
 **R(t)−R(t)^T=∫_0^t R(u)(A−A^T)R(t−u)^T du
    +∫_{u+v+w=t}R(u)(K(v)−K(v)^T)R(w)^T du dv.**
Hence
 **||R(h)−R(h)^T||≤h ||A−A^T||+∫_0^h(h−v)||K(v)−K(v)^T||dv.**
Every symmetric A/memory contribution enters only the contraction transport, absent from signed numerator. No high-order absolute derivative price or kinetic-rate explosion needed as such.

Unwhitened actual power antisymmetry F_bc(t)=E[f P_t g−g P_t f] = sqrt(detΣ) (R12−R21)(t), up to positive basis convention. Independent circular detector means actual cross-frame power difference equals F_bc(t) after the fixed declared gain; no change of protocol. In 2×2, define scalar
 q(t)=∫_0^t [R11(u)R22(t−u)−R12(u)R21(t−u)]du,
 |q(t)|≤t (determinant of two rows, each norm≤1). qhat=det Rhat. Set a=(A−A^T)12, k(t)=(K−K^T)12; exact 
 **F_bc(t)/sqrt(detΣ)=a q(t)+∫_0^t q(t−s) k(s)ds.**
If q(h)≠0, F_bc(2h)−[q(2h)/q(h)]F_bc(h) eliminates static slope a exactly, not approximate rate cancellation. q(t)≈t at small t; positivity at actual h not assumed. We do not refit a witness on new data; this identifies signed physical kernel needed. R″ skew at 0 = tr(A)(A−A^T)+(K(0)−K(0)^T), by 2×2 Cayley–Hamilton. Thus k(0)=[F″(0)−tr(A) F′(0)]/sqrt(detΣ), not simply curvature. Original true R3 known F_bc″(0)∈[−.0002333414546979315,−.0002227004111624599] from exact SH since b+c outside R3, covariance geometry; R≥4 extra sum triad may enter. This source price alone does not determine a or memory propagation at h=.004.

## 2. True joint sign mixture: projector respects parity exactly, including raw metric

Use physical ± partners, Lσ=L0+σB, B=b1∇ (H=0 original; sign-paired H in independent calibration would be included in B). ρ_s=(ρ++ρ−)/2, d=(ρ+−ρ−)/(2ρ_s), s=sqrt(1−d²)>0. Actual joint Hilbert conditional sign weights (1±d)/2. A raw function uσ=p+σ q has true inner metric [[1,d],[d,1]], not product. Use orthogonal ζ=(σ−d)/s basis: u0=p+d q, u1=s q; norm²=Eρ_s(u0²+u1²). Both powers even under actual parity transform and sign-independent, joint covariance exactly same as original + partner. The true P span lies entirely in slot0 and commutes with J=diag(1,−1), Q also commutes. Thus no projection defect is discarded: selection in raw p,q involves p+dq, not unweighted p. Constant is outside centered P, harmless in Q.

Define L^#=J L† J, another contraction generator (unitary adjoint conjugate; mathematical, not simulation). R^#(t)=R(t)^T since P J=P. Q L^# Q=J(QLQ)†J, K^#=K^T. Actual defect D=L−J L† J has bilinear form from ACTUAL_PARITY_CHANNEL_REACHABILITY_ZH.md / ACTUAL_PARITY_AVERAGED_RAW_TELESCOPE_ZH.md:
 D00=2 V_s·∇, D10=2(∇d/s)·∇, D01=D10*, D11=L11−L11*=2Vopp·∇+divρ_s Vopp.
 Here V_s=P_sol^(ρ_s)(d b1), V_a actual opposite current, Vopp=V_s−2d b1+2d∇d/s², and s²Vopp=(1+d²)V_s−2d V_a.
For real forward chains U,V,
 〈U,DV〉=Eρ_s[V_s·(U0∇V0−V0∇U0)
   +2(∇d/s)·(U1∇V0+V1∇U0)
   +Vopp·(U1∇V1−V1∇U1)].
In d=0, ∇d=0,V_s=Vopp=0; D vanishes exactly. This is genuine stationary parity equal-density limit, not equating bare J RG eigenfield with d=0 (actual compensation reports show not automatic).

## 3. Forward-only weak Duhamel memory defect and relative directional price

Put C_i=Q L e_i, C_i′=Q L† e_i. K_ij(t)=〈C_i′,U_t C_j〉. Since D†=−J D J and J e_i=e_i, C_i′=J C_i−J Q D e_i in weak form. Differentiate 〈J U_{t−s} C_i,U_s C_j〉 in s between 0,t:
 derivative =〈J U_{t−s} C_i,D U_s C_j〉,
 using Q commute J, U_t C_i∈Q and weak adjoint identity. Integrating yields exact
 **(K−K^T)_ij(t)=−〈J D e_i,U_t C_j〉+〈J U_t C_i,D e_j〉
                  +∫_0^t〈J U_{t−s}C_i,D U_s C_j〉ds.**       (M)
Equivalently define ℰ(U,V)=〈J U,D V〉; endpoint term =ℰ(U_t C_i,e_j)−ℰ(U_t C_j,e_i). Both sides use actual forward compressed U_t, never propagate reverse score or assume common-gap. This is precisely Schur memory Duhamel difference, proved also directly by weak bilinear differentiation (no globally bounded D operator required).

In raw p,q variables U1=s q_U,V1=s q_V, ℰ is nonsingular:
 **ℰ(U,V)= Eρ_s[ V_s·(U0∇V0−V0∇U0)
 +2∇d·(−q_U∇V0+q_V∇U0)
 −((1+d²)V_s−2dV_a)·(q_U∇q_V−q_V∇q_U) ].**       (P)
This is exact relative parity source form. No uniform lower bound for 1−d², no spurious odd-diagonal singularity. D00 explicit d b1 Hodge; D10 derivative d pairs a true odd reachable function; D11 combined current has explicit d and V_s times two true odd reachable functions. Odd channel of C_i=s b1·∇e_i is forced by actual B, because Q removes only even 2D span. For U=U_t C_i, odd evolution ∂U1=L11 U1+s b1·∇U0 remains intact; no P subtraction in that slot. With prior odd energy
 E1=Eρ_s[|∇U1+(d/s²)U1∇d|²+U1² |∇d|²/s²],
 and F_odd=s b1·∇U0, actual finite-time energy gives
 sup||U1||≤||C_i,1||+∫||F_odd||,
 ∫E1≤½(||C_i,1||+∫||F_odd||)².
This is only odd forcing price, not a claim of uniform J scale. Thus memory antisymmetry contains explicit parity defect and physical active/reachable factors, not an independent bare nonparity J² numerator. However true d projected may itself be order J, so competitive J² scaling is NOT excluded.

### Finite-R domain checks / s→0

For raw initial C_i (polynomial L on powers minus finite projection), U_t C_i satisfies
 U_t C_i=e^{tL}C_i−∫_0^t e^{(t−u)L} P L U_u C_i du.
PL on Q is bounded by L†e_i norm times contraction; actual sign semigroups preserve finite-time polynomial growth and first derivatives of these polynomial tests via actual finite-R one-sided Db upper: quartic Hessian coercivity on compact unit sphere + active linear derivative Young gives global upper bound (prior fn_field_relative_dirichlet_source/ACTUAL_RAW_PARITY_RELATIVE_DIRICHLET_ZH.md). Actual initial-point polynomial moments via radial coercivity. Thus p,q and gradients of these particular forward compressed chains have polynomial growth (finite R,T constants). J U raw sign value p+(2d−σ)q has no division by s; ∇d polynomial by true logtail/Fisher regularity. Weighted integrations by parts use actual ρ±/ρ_s quartic tails, localized smooth tests then cutoff; all first-gradient terms integrable. In (P), (∇d/s)U1=∇d q_U and s² Vopp removes the other denominators exactly. This justifies the weak Duhamel pairings without pretending J preserves energy domain for arbitrary Hilbert elements. For any extension beyond established chains with unpriced form norms keep fee infinite. No true global critical gap.

### Exact directionally normalized physical criterion

For h0=.004, normalized powers f/P_b,g/P_c, section1 gives
 |F_bc(h0)|/(P_b P_c) ≤ 2h0 |M_bc|/(P_b P_c)
   + sqrt(detΣ)/(P_b P_c) ∫_0^h0(h0−t)|k(t)|dt,
 where M_bc=E[f Lg] and k given exactly (M),(P). This is independent of high-degree absolute F''' products. Current static formula from neutral pair report: 2M_bc=〈d,ζ−Bh_pass〉ρ_s with true passive L0 h_pass=ψ, no OU substitution. The memory terms similarly require signed directional overlaps in (P) evaluated on actual e_i and compressed C_i trajectories. If static M and integrated signed memory jointly bounded by independent p_R J_R times scale in these normalized units, and needed readout/physical time calibration is separately paid, then this b,c power witness has no stronger exponent. The ratio sqrt(detΣ)/(P_bP_c) is actual normalized fourth-moment quantity, not assumed subpower; it can be retained exactly in every fee. Symmetric memory magnitude is not in numerator, and can only transport via ||R||≤1. No proof that (P) weighted fees are sufficiently small under actual nonconvex family; source-specific conditional current/hidden phase transport still required. A single power witness upper is also not uniform over all camera direction tests; this report isolates requested b,c neutral witness.

## 4. Scope

Exact signed finite-gap reduction and first-order actual parity memory have been obtained, eliminating symmetric kinetic propagation and reverse-score singularity. Original R3 curvature is only instantaneous evidence; neither frozen .004 sign nor cross-scale relative Jp upper established. Same camera, no new sampling or physical integration. Gate D remains NOT PASS.
