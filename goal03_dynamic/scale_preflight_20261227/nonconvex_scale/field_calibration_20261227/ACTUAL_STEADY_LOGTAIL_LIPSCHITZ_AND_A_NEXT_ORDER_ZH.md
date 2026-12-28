# 真 stationary log-tail 余项全局 Lipschitz：A 可见条件概率流的下一阶 exact limit
**真实原 continuous fixed physical drive finite Galerkin R，全部实际 u,r,g,H；无新数据、确认或 camera change。** 前轮 Kato comparison 得 logρ=−U+χ3+χ2+O(||X||)，χ3 C³, χ2 C² on annuli。此处解除限制 R4/5 A 的真正困难：无需假定 O(t) 余项可微分展开，也无需另求 χ1 的 C² transport，直接证明该余项的全局 Lipschitz。继而得到一般 visible minimizer graph 的下一阶 conditional mean/curl 公式。仍未给出所有实际 R 的非零系数或 uniform critical scaling。

## 1. 真 log residual 的 elementary doubling-variable maximum principle
取 V smooth C² globally、外部等于 U−χ3−χ2（compact splice），W=logρ+V。真 Kato tail sandwich 给 |W(X)|≤C(1+||X||)。由 actual stationary elliptic PDE，
 ΔW+|∇W|²+a(X)·∇W+r(X)=0,
 a=−2∇V−b=−G+O(||X||²), r=L*e^(−V)/e^(−V).
实际 U4 quartic Hess≥c_R||X||² I 对固定 R；χ3 Hess O(||X||), χ2 Hess O(1)，故沿线段积分给
 (a(X)−a(Y))·(X−Y) ≤ [C_1−c_1(||X||²+||Y||²)]||X−Y||²,
 a(X)·X≤C_2−c_2||X||⁴.
例如 ∫₀¹||sX+(1−s)Y||²ds≥(||X||²+||Y||²)/6，低阶 O(||X||+||Y||) 吸收。r 的 degree5/4 已 exact transport cancellation，剩下 r_lip (degree≤3 products & Δχ3) 的导数 O(1+||X||²)，以及 r_bnd=Δχ2 的 bounded continuous 部分（compact splice 所有其余项有界）。于是
 |r_lip(X)−r_lip(Y)|≤C_3(1+||X||²+||Y||²)||X−Y||;
 |r_bnd|≤C_4. 不需假设 χ2 C³。

证明 W globally Lipschitz (constant depends on R). 设 s=||X−Y||，φ(s)=L s+K(1−e^(−s)) concave, φ'≥L。先固定 S0 sufficiently large 使 R2=||X||²+||Y||²≥S0 时 drift negative dominates C1. 选 L≥local Lip(W) on containing compact S0 且足够压 C3 和 C4 for s≥1 (nonpenalty term见下)，K足够吸收 2C4 for s≤1。若有 positive gap W(X)−W(Y)−φ(s)>δ，考虑
 F_ε=W(X)−W(Y)−φ(s)−ε(||X||²+||Y||²).
因 W linear growth，global max exists，对 ε→0 有 ≥δ/2，且 X≠Y, R2>S0（compact 中 L 已足够）。n=(X−Y)/s，gradient identities p_X=φ'n+2εX,p_Y=φ'n−2εY。在 max 以 N−1 个 transverse synchronous directions (u,u)，及 longitudinal anti-synchronous (n,−n) 取 Hess trace，得
 ΔW(X)−ΔW(Y)≤4φ''+4Nε.
gradient square difference ≤4ε(L+K)(||X||+||Y||)+4ε²R2.
drift difference =φ' (a(X)−a(Y))·n+2ε[a(X)·X+a(Y)·Y].
source difference ≤C3(1+R2)s+2C4.
PDE pair difference 的 RHS 因此≤(nonpenalty)
 4φ''+φ'[C1−c1 R2]s+C3(1+R2)s+2C4
 plus (penalty)
 4Nε+4ε(L+K)(||X||+||Y||)+4ε²R2+4C2 ε−c2 ε R2².
在 R2>S0，选 L,K 使 nonpenalty ≤−1：s≥1 用 drift difference ×L dominates bounded source; s≤1 用 φ''≤−K/e 吸收 2C4；两情形都先由 L 抵消 C3。若 max pair along ε→0 bounded，penalty tends0；若 unbounded，negative εR2² eventually dominates fixed L,K terms for ε≤1；两者均使 PDE difference 0≤strict negative，矛盾。交换 X/Y 同样。
**|W(X)−W(Y)|≤(L+K)||X−Y|| globally finite R.**
这是真 actual log-tail remainder 的定性强正则性，不要求知道 compact derivative bound numerical value 或 steady LSI。避免先前只有 O(t) amplitude 导致 subleading hidden mean error O(t^-1/2) 的问题。证明与 physical actual stationary positivity 相容；uniform R Lipschitz constant 未证。

## 2. 一般 visible graph 的下一阶 actual conditional Laplace expansion
固定 visible e≠0，真 quartic minimizer x̄(e)=e+y*(e) unique, G_H=0, H=U4''(x̄), M=H_HH>0, D_e y*=−M^-1 H_HL。记 d=∇χ3, C=D²χ3, ξ0=M^-1 d_H。条件 X_L=t e, X_H=t y*+ξ。上轮 ξ→ξ0；现在令 η=t(ξ−ξ0)。subleading exponent polynomial
 A_e(ξ)=−(1/6)D³U4(x̄)[ξ³]+(1/2) D²χ3(x̄)[ξ²]+(∇χ2−∇U2)_H·ξ.
展开 −V(t x̄+ξ) 得 t²[-½ ξ^T M ξ+d_H·ξ]+t A_e(ξ)+lower terms；在 ξ=ξ0+η/t，与 ξ0 exponent 差 →−½ ηᵀ Mη+(∇_H A_e(ξ0))·η。真实 W 的差≤Lip(W)||η||/t→0。全 hidden affine domain 上 ||X||≥t||e||，V_HH≥c t² I for large t（U4 Hess quadratically dominates χ3/χ2, U2），且 ∇_H V at t x̄+ξ0=O(t)。因此 conditional rescaled density 由 exp(−c||η||²+C||η||) 统一 dominate（W Lip），Hessian positive 使 bounded η 内 normalizer 下界成立；all moments convergence。uniform for e compact away0。
故真 conditional
 **E[ξ|te]=ξ0+t^-1 ξ1+o(t^-1)**,
 ξ1=M^-1 q_H, q=∇χ2−∇U2+C ξ0−½ D²G[ξ0,ξ0].
η limit Gaussian covariance M^-1 mean ξ1 是大幅度 conditional local theorem，不是原 steady law Gaussian。未知 residual 已 rigorously 消去，不能把这一 local asympt 当作有限 t 的实际误差上界。

## 3. 原 A 下一阶 actual projected current distributional limit
实际 conditional mean drift expansion:
 E[b_L|te]=−t³ G_L+t²(B2_L−H_LH ξ0)
 +t(−H_LH ξ1−½ D²G_L[ξ0,ξ0]+DB2_L ξ0−∇_L U2)+o(t).
true marginal log expansion 仍只需 amplitude O(t):
 logρ_L(te)=−t⁴ U4(x̄)+t³χ3(x̄)+t² Φ2(e)+O(t),
 Φ2=χ2(x̄)−U2(x̄)+½ d_Hᵀ M^-1 d_H.
其 distributional gradient 在 compact e-away-0 上合法（不 differentiating unknown remainder pointwise）。∇_e Φ2=q_L−H_LH M^-1 q_H。先前 leading t² current
 V2,L=B2_L−d_L 在 A R-even minimizer 上恒0；故 subtract lower terms 得
 **t^-1 E[v_L|X_L=t e] → V1,L(e)=(DB2−D²χ3)_{L,H}(x̄) ξ0−∂_Lχ2(x̄)**
distributionally, for true actual A. 这是真正 finite-drive 下一阶 visible asymptotic，避免先前 hidden mean O(t) unknown。V1 degree1 homogeneous，与 g²/u 因子（χ3∝g, ξ0∝g/u, χ2∝g²/u）一致，是真物理 J×odd asymmetry 混合而非纯 bare readout。若可见 e 有 V1_L(e)≠0，则 actual A conditional current nonzero；无需从 noisy finite .004 derivative 猜测。Agent 正独立计算 exact cosine-block derivatives at R4/5，尚无该尺度数值结论。

这不是 uniform critical R exponent；large amplitude t→∞ 与 system R→∞ 不可混用，L_R 常数可能巨大。original frozen .004、same budget actual I_A<I_B、uniform θ，以及 Jp operator 支配性仍需后续，Gate D NOT PASS。无新增 physical experiments。
