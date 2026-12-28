# Actual conditional high response：物理尺度归一化与可检验 locality 条件

仅数学。继承 `ACTUAL_CONDITIONAL_JU_LOCAL_GRADIENT_AND_RESIDUAL_ZH.md`。上一报告的 bounded-u, |r|=O(R) 估计**不能直接用于真实物理 family** u_R=R/3, r_R 可能 O(R²)。本报告给 exact normalized relations、非恒定低模式的真实 conditional derivative、明确 locality 必需额外空间 regularity；无新增数据、无假定 sharp cutoff spatial locality。

## 1. 真实 scale 归一化不丢项

令 V=R³, ψ=y/√R, m=√R M, z=Z/R, k=ZK/R³, q3=Q3/R^{3/2}, q4=Q4/R², r̃=r/R², ũ=u/R。空间 rescale 到体积 V torus，z,k,q3,q4 都为 local composite 的 spatial averages（固定 9 系数保留在 scaled K）。物理高 conditional 质量 η≥cR² 若成立，低背景 m=0 方的 Gibbs energy =V[k/2+r̃ z/2+ũ q4/24]。上一 exact extracted constant background m² coefficient C_loc 的量纲归一化:

    C_loc/R² = ũ V Cov(k,z) − (ũ²/18) V² cum(k,q3,q3).

m=0 parity E q3=0，因此 cum(k,q3,q3)=Cov(k,q3²)。剩余 −R_N″(0)/(2R²)=−½ ∂_M²[R_N(√R M)/R³] 仍需支付。Weighted radial SD exact normalized

    Cov(ZK,Z)=2EZ−r Var Z−u Cov(Q4,Z)/6,
    Cov(ZK,Q3²)=6E Q3²−r Cov(Z,Q3²)−u Cov(Q4,Q3²)/6,
    EZ=Σ_H 1/K_k−r E<y,K_H^-1y>−u E<K_H^-1y,P_H y³>/6.

在 u~R,r~R² 时，最后式后两项可与第一项同 O(R)，previous O(1) error 不成立。第一 covariance 中三项也可同阶。一般 high BL 仅给 V Cov(k,z)=O(1)，对 V² cum(k,q3,q3) 的充分 boundedness 尚未证（粗界甚至增长），不能把第二项扔掉。若真实 normalized connected three-point susceptibility 有 boundedness，两项仍可能同物理阶，符号未定。不能从 fixed bounded-u 的 2uΣ1/K 推出物理 leading coefficient。

## 2. 非恒定低模式真 high generator decomposition

固定有限低 Fourier support F，外腿 charges p,q,a 固定且高 H excludes all bounded sums。x=Σ x_p e_p（可用 real directions；complex test 延拓为 bilinear）。在 low output a，high-low cross products 对固定 F 无 high Fourier 支持，故高部分 V_{J,a}^H=−2 O_a(y)，O_a=∫ e_{−a} yKy 不显含 x。High V_H 中线性 x,y 的部分

    −2P_H[xKy+yKx] = ∇_y Q_x + W_x y,
    Q_x(y)=−∫ x yKy−∫ (Kx)y²,
    W_x=−[P_H M_x P_H,K_H] (ordinary real skew matrix).

Proof: M_x symmetric, K_H symmetric，gradient Q_x=−(M_x K_H+K_H M_x+2M_{Kx})y，差为上面 skew commutator。另有 pure-high V_N=−2P_H(yKy)，pure-low output 在 H 为零。故 true high conditional score

    χ_H=Q_x−E_x Q_x+χ_rem,  L_H^x χ_rem=div_{μ_x,H}(V_N+W_x y), E_xχ_rem=0.

Exact adiabatic J drift V_inst,l=E[V_l]−Cov_x(G_l,Q_x)−Cov_x(G_l,χ_rem)。这给 general fixed-low matrix 的 explicit extracted mean+gradient part，而非只有 zero mode。W_x 的每 fixed p multiplier |K_{k+p}−K_k|≤C_p R，所以 ||W_x y||_2≤C_F R ||x|| sqrt(E||y||²)；conditional gap 下 conditional score norm ≤η^-1/2×该值。这只说明 extra linear skew vertex 相对 K~R² 有 momentum factor R^-1；不自动控制其对低 G 的 covariance derivative。pure-high V_N residual 未小化。

## 3. 精确非 Gaussian response tensors 在 x=0

写 Z_f=∫ f y², C_f=∫ f y³, O_f=∫ f yKy；低测试 f_a 为 Fourier conjugate output direction。Conditional potential derivatives U_p=(u/6) C_{e_p}, U_{pq}=(u/2) Z_{e_p e_q}；G_a|0=(u/6)C_{f_a}, ∂_q G_a=(K+r)_{a q}+(u/2) Z_{f_a e_q}；第一常数在 covariance 中消去。Q_x 对 x 线性，Q_p=−O_{e_p}−K_p Z_{e_p}。For mean high piece M_a(x)=−2E_x O_{f_a}, exact

    ∂_{pq} M_a(0)=u Cov(O_{f_a}, Z_{e_p e_q})
                      −(u²/18) cum(O_{f_a}, C_{e_p}, C_{e_q}).

For gradient-score piece N_a(x)=−Cov_x(G_a,Q_x), Q_0=0, differentiate covariance with true conditional log density:

    ∂_{pq} N_a(0)=−(u/2)[Cov(Q_p,Z_{f_a e_q})+Cov(Q_q,Z_{f_a e_p})]
                   +(u²/36)[cum(Q_p,C_{f_a},C_{e_q})+cum(Q_q,C_{f_a},C_{e_p})].

Parity simplifies these cumulants but no Gaussian Wick substitution. a,p,q=zero → ∂²(M+N)=2u Cov(ZK,Z)−u² cum(ZK,Q3,Q3)/9, i.e. 2 times previous C_loc. Pure-low original V_J adds its own derivative structure, not in generated high piece. Residual tensor −∂_{pq}Cov(G_a,χ_rem) exact, cannot set zero by this algebra.

## 4. Sufficient spatial regularity for genuine locality, and exact obstruction

Rescale physical space s=R z on torus volume V, define local normalized composites o(s)=ψ(s)K_scaled ψ(s), z(s)=ψ(s)², c(s)=ψ(s)³. Then normalized O/R³,Z/R,C/R^{3/2} are volume-average Fourier coefficients at wavevectors a/R,p/R,q/R (constant 2π normalization may be absorbed in torus coordinates). For translation-invariant conditional μ0, normalized susceptibilities V Cov(ō_a,z̄_b) on a+b=0, V² cum(ō_a,c̄_b,c̄_d) on a+b+d=0 are the Fourier transforms of connected spatial 2-point and 3-point kernels on volume-V torus (after fixing first location), e.g.

    K2_R(s)=Cov(o(0),z(s)), K3_R(s,t)=cum(o(0),c(s),c(t)).

A concrete sufficient condition for all fixed charges to have same leading normalized coefficient as zero charge is uniform tight L1 absolute masses of both connected kernels over scaled s,t (minimal torus distances): sup_R∫|K2_R|, sup_R∫∫|K3_R| finite; lim_{L→∞}sup_R ∫_{dist>L} |K2|=0, analogous max(dist(s),dist(t))>L for K3. Then compare phase exp(i p·s/R) to1 on bounded ball (uniform O(L/R)); tails small. Thus exact charge-dependent coefficient minus zero charge →0, without assuming thermodynamic limit exists. Bounded first absolute weighted moments yield explicit O(R^-1). K_p Z term in Q_p suppressed R^-2 after normalization if the analogous Z,Z and Z,C,C susceptibility bounds hold. This would make extracted M+N tensor a local scalar C2 leading, with coefficient given by *both* true normalized susceptibilities in §1, not necessarily Gaussian number.

Sharp cutoff high mass gap in coefficient space only controls global Dirichlet forms; it does not establish tight absolute spatial cumulants. Even Gaussian sharp shell covariance is oscillatory r^-2 in 3D (absolute L1 fails). For composites some Wick products improve decay, but true quartic cumulants cannot inherit without proof; possible signed Fourier continuity instead of L1 tightness is an alternative genuine hypothesis. Additional locality for actual χ_rem requires analogous spatial-frequency uniform bounds on conditional Poisson response kernel and its first/second low derivative (or prove its leading component is gradient); high gap alone not enough. Fixed-h actual memory is also separate from adiabatic drift. Thus this is explicit necessary remaining scale/correlation input, not an asserted RG result. No new physics or Gate D.
