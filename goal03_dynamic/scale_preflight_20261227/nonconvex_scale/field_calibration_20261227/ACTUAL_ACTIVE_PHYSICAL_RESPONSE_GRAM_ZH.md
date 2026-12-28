# 实际非可逆物理探针的正定 Dirichlet response Gram，而非假定静态磁化 susceptibility 正定
真实 ρ_+ 的 continuous active generator L=−A+T, A=−ρ^-1 div(ρ∇), T=v·∇ skew。物理改变 b→b+η∇U（U=X_f 为 conjugate field，U=−M_f 为质量调制）在可微参数点的 actual stationary log score s_U（centered）满足
 (A+T)s_U=A U.
本页针对真实响应（在该 score 的 energy domain 内；其存在性/统一性仍须核验），不购买新实验、不开确认、不将普通 susceptibility 误作正定。若用实际 response solver，可直接采用 weak localized identity。

## 1. 真 active response 的内禀正定性
取实际物理 independent potentials U_i, s_i。
 G_ij=<A U_i,s_j>_ρ.
由 A selfadjoint,T skew，精确
 **(G_ij+G_ji)/2 = <A^1/2 s_i,A^1/2 s_j>_ρ.**
因此只要 potentials 在 mod constants 意义下独立，又 score equation 合法，Gram 的对称部严格正定：若线性组合 s gradient 为零，则 centered score 为0，继而 A U=0 ⇒ U 也是常数，矛盾。该物理 response 不以 passive equilibrium susceptibility 对称性偷换真实 active。注意 A U 是 actual Dirichlet functional，普通 response <U_i,s_j> 可以不对称或没有此正定性；真正物理 mean field 校准的 denominator <X0,s_H> 仍需独立确认。

对任意这样的 U 和真 H^-1 current norm finite，测试 equation by U：
 ||A^1/2 U||²=<A^1/2 s_U,A^1/2 U−A^-1/2 T U>.
cross term <U,T U>=0，因此
 **||A^1/2 s_U||² ≥ ||A^1/2 U||⁴ / (||A^1/2 U||²+||A^-1/2 T U||²).**
完全 nonperturbative。T U=δ_ρ[(U−constant)v]，故双 norm ≤||(U−constant)v||_ρ；也可用先前已证真 current directional H^-1 row bounds 获得大幅更紧项。没有要求 actual v 小。

## 2. 可 explicit 的实际固定 physical family 粗下界
此前真实 score Bernstein 与 radial tail（|r|/R²≤.17, |H|/R^(5/2)≤.15，R≥3）给 |b|≤2R⁴(1+sqrt Z)^3, |v|≤42R⁴(1+sqrt Z)^3, Z=||X||²；上界保守。以 γ=4757/720000, t=40γ·27，定义 C_m=20^m+Σ_(j=0)^m binom(m,j)20^(m−j)j!/t^(j+1)。由真 radial density p_R(z)≤exp[−γ R³(z²−400)] z=Z/R≥20，得 E Z^m≤C_m R^m。均为 analytic number, 无采样。

对于真实 unit linear nonzero Fourier coordinate U=X_k（真实 translation invariance mean=0），Dirichlet energy e=1，且
 ||A^-1/2 T U||²≤||U v||²≤56448 R⁸(C_1 R+C_4 R⁴).
所以任意这类真实 field score 的 Dirichlet energy ≥[1+56448R⁸(C_1 R+C_4R⁴)]^-1>0。该数学 floor 很小，不是实用的 critical amplitude。

对于 U=−M_f=−½∫ fφ²，f=√2cos k 或 sin k 的 normalized nonzero real harmonic，translation mean0，|U|≤Z/√2；e=E|∇M|²≥E X_k²，因为 derivative along zero mode is X_k。真实 stationary L X_k² identity给 E X_k²≥1/E b_k²≥[128R⁸(1+C_3R³)]^-1=e_min. 同样
 ||A^-1/2 T U||²≤28224R⁸(C_2R²+C_5R⁵)=B_M.
由 e²/(e+B_M) 随 e>0 单调增，真 energy score ≥e_min²/(e_min+B_M)>0。它仅是有限实际 scale 非退化及 polynomial worst-case floor；绝非已得到物理 energy primary 的 Δ_E，numerical gap 远不足以区分 A/B。

## 3. 真 mass/field matching 的价值和边界
可独立使用 actual gradient potentials 的 Dirichlet response Gram 归一化物理 parameter directions，避免错误用普通 static covariance 的正定性，也避免从 I_A/I_B 反推 p。要等同 Ising magnetic/thermal eigenoperators，仍需真实 Schur/ward quotient、operator spectrum 与 critical scaling。尤其 nonzero-k charged responses 与 neutral movie arrow 的 overlap 需 spin insertion 和真正 signed projection，不能直接将 above positive rank 当作 visible Jp lower bound。当前没有证明 actual p_R、原 .004、Gate D。

### 独立物理 probe normalization 与 actual calibration 分开
固定 physical field/mass potentials U_H,U_r（不看任何相机 arrow），定义 D_ij=Eρ ∇s_i·∇s_j。真 D positive definite，可构造 s_r^⊥=s_r−(D_rH/D_HH)s_H，其 norm²=D_rr−D_rH²/D_HH>0 并以此为独立的 Dirichlet response basis normalization。这只是在已固定的两个物理 parameter directions 上选择一个数学参考 metric；实际 mean/ξ calibration 的 field compensation 仍应由原物理均值 response 的 Schur complement 给出，**不能**擅自替换成 D-orthogonal calibration 或因此把所需 energy admixture 投掉。两种系数对比本身可作独立 nuisance audit。若未来用真实响应测试物理 Wilson coefficient，先通过这个独立 basis 的 normalization/rank，再对照 actual charged/neutral mixed overlaps 与真实 movie current response；不能以 A/B KL 比值定义 normalization。
