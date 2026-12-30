# 夜间并行轮 12：真实径向漂移平方抵消及 q/全场仿射联合 Fisher 预算

**Gate D OPEN。** 本轮有实际原模型的新平方恒等式，将此前过松的真实漂移、局域密度、UV current 背景界大幅降低，并构造同时使用 q response 与全场径向 response 的新的必要反馈强度证书。原 cutoff/固定驱动、真实连续稳态不变，无新积分或确认集。

## Gate 1：真实全场 radial 残差平方中最危险的 projected cubic term 精确消失

原 b=−9KX−τX−P X³/18+aβ, K=−Δ，β=P|DX|²，D_noise=1/V, n=N/V, n2=TrK/V。写 z=E_f||X||²,Q=E_f∫X⁴,G=E_f||DX||²,`A_grad=E_f∫ X²|DX|²`，W=E_f∫|DX|⁴, Wp=E_f||β||², P3=E_f||P X³||²；E_f 可以是原无权 steady law，或者此前已证 actual 正质量 regular slow q slice（stationary polynomial balances 的 o(1) paid）。令
```
R = −P X³/9+aβ .
```
真实 quartic Itô balance:
 E_f a<P X³,β> = 27 A_grad+τ Q+P3/18−3 n z+o(1).
直接代入平方（保留同一真实截断）：
```
E_f||R||² = P3/81 + a² Wp − (2a/9) E_f<P X³,β>
          = a² Wp − 6 A_grad − (2τ/9)Q + (2/3)n z + o(1).
```
**P3/81 精确消失。** 原真实 bandlimited sharp gradient product 1005d6：Wp≤W≤9 A_grad−5 G²/9。平方非负立即给
```
(6−9a²) A_grad <= (2t/9)Q+(2/3)n z − (5a²/9)G²,  t=.234.
```
相比原 uniform A_grad<17.45，此式直接大幅收紧。真实 radial Itô balance n−9G−τz−Q/18+a E∫X|DX|²=0，配 Cauchy：
 Q≤18[n+t z−9G+|a|sqrt(A_grad G)].
旧原真路径 good lower G>.344，适用于同 actual weighted slow slices。以旧 z≤8.125,Q≤8.125²、a<.312, n<4.189 开始逐次 outward rational，函数 −9G+|a|sqrt(A_grad G) 在 G≥.344、A_grad≤5.10 区域严格递减。三步得到
| bound | initial | first | second | final |
|---|---:|---:|---:|---:|
| z |8.125|7.73|7.71|7.71|
| Q |66.015625|59.68|59.39|59.38|
| A_grad upper from preceding z,Q | |5.10|4.82|4.81|
最后 W≤43.29、a² W≤4.207788。所有数字用附纯 rational arithmetic 脚本验证 strict enclosure；不是拟合 actual field。

## Gate 3：真实非平衡 current 背景与 EPR denominator 新严格界

原 divergence β=0（Galerkin paired squares）。无权 stationarity j=b−s/V 的 solenoidal projection 给 E||j||²=E<aβ,j>≤a² Wp。对 actual slow slice 也严格转移：E_f<aβ,s>/V=−E[β_q a f'(Z)]/(V sqrt(S) E f)=o(1)，β_q=G 一致矩。原 U 的真实 stationary balance E_f LU=o(1), D_noise ΔU/V^0=9n2+nΛ pointwise expectation（D_noise=1/V），结合 ed69d4 weighted current/entropy equality E_f||j||²=E_f||b||²−(9n2+nΛ)+o(1)，得到相同 E_f<aβ,j>=E_f||j||²+o(1)。Cauchy 遂得
```
J_f=E_f||j||² <= a² Wp+o(1) <=4.207788+o(1),
E_f||b||² <= 9n2+nΛ+a² Wp+o(1)<32.217+o(1).
```
τ≤0, Λ=τ+z/6≤7.71/6, n2<2.514。此前 actual drift norm 上界 11.829 降至 sqrt(32.217)<5.677。真实 scalar local marginal score 的静态零通量方程 n p'=E[b(x)|X(x)]p，使 I_local≤E b(x)²/n²，sup p≤sqrt(I_local)/2。原 translation invariant unweighted 或 true q slow slice 的 limiting local density 因此 **sup p<.678**（先前 1.413）。不假设单点 Gaussian。此处 I_local 不是相机时反 KL；该界是对真实局域热活性与实际小球/传播预估的新基础。

原 47f64f7 soft-labeled curl 使用原 full score trace。实际 unweighted 或 weighted slow trace ≤(9n2+nΛ)V²+o(V²)<28.02 V²，替代此前独立每模 path cap 的105 V²。几何 λ_e>.0043 Vκ²、||T||op²≤9κ² 不变。因此原真实 soft EPR direction 的常数可由10^-9 提升至 **7×10^-9**：
 J_phi >=7e−9 Vκ² [E φ ψ_e]²。
若 subtraction 用 w_perp（同旧 denominator factor10），真实有限盒 lower constant **7×10^-10**（仍需 residual Cov scale；不可把原 total UV background 自动扣除）。该改进来自 actual Fisher trace，不从候选 z 或 η 反推。完整奇异 EPR 及 actual exponent 仍未通过。

## Gate 1：新的全态 affine control Fisher 家族

原 q-only necessary D_force≥Λ²/K_q 是单一 score covariance。现在引入 full radial score
 `R_N=N+<X,s(X)>`（N 为实 Fourier rank）。为使缩放 state 保持原同一 Brownian diffusion，需要同时 deterministic time change；不得直接缩放所有噪声再套 Girsanov。

取 cδ(t)=1+δ λθ(t)，shift dδ(t)=δ αθ(t)e0，rδ'(t)=cδ^-2，θ(0)=0 θ(T)=1。定义原真实 stationary process 的路径 transform Y_t=cδ(t)X_{rδ(t)}+dδ(t)。噪声协方差严格仍 2/V；terminal law 是 original stationary law 的 affine transform（不是物理新协议）。对 infinitesimal δ，extra drift score kernel 为
```
u = θ' (α e0 + λ X) − θ [α D0 + λ D1],
D0=Db e0=−τ e0−P X²/6,
D1=b+Db X=2b+R .
```
因此 terminal directional divergence score α s_q+λ R_N 的 Fisher/V 不超过 (1/2)E∫||u||²。证明可用 time-change drift 的 stopped relative entropy derivative；或对 bounded smooth terminal test 作 Duhamel perturbation 与原 martingale representation，得到 terminal score 为适应 Itô score 的 conditional expectation，不需 finite-width polynomial Novikov。True slow slice 以 terminal f(Z_T) 加权 Jensen，actual all-fixed-order normalized stochastic cost bounded（原 true path drift moments），f(Z_T)−f(Z0)→0; 初态权重下 Itô 等距，实际 stationary moment transfer 同 ROUND02。固定 T 再→∞。

令
 A=E_f||α e0+λ X||²=α²+2αλm+λ² z,
 C=−E_f<α e0+λ X, αD0+λD1>,
 B=E_f||αD0+λD1||²。
优化 deterministic theta（√(B/A) base ramp）给 score quadratic cost K_aff≤(C+sqrt(AB))/2。所有系数均可用实际有限矩验证。特别
```
C00=Λ,
C01=−2τm+2aG,
C11=3n−9G−τ z+Q/18,
B00=Λ²+Y/36 (Y=Q−z²),
B11=4(9n2+nΛ)+8 J_f+(4/3)n z+E_f||R||²,
B01=4τ²m−5aτG+(4/3)n m−6 E_f∫X|DX|²
     +(a/6)E_f<P X²,β>.
```
C、B conventional symmetric matrix, cross term 2αλ coefficient。B11 uses new square and actual E_f<b,R>=n z/3+J_f（真实 quartic balance 与 actual energy identity）。B01 uses actual cubic generator E_f<X²,b>=−2nm; L_grad 由 radial identity, last cross |...|≤sqrt(Q Wp)，现在 Wp cap 小得多。

设 r=b_q−E[b_q|q]，D_force=V E_f r²。真实 coordinate IBP with conditional mean-zero removes f' weight derivative, 而真实 q marginal g=s_m/V 在 regular slow u=I_m/V→0、χ→∞ 下给 E_f g'、E_f qg'→0（积分分部、actual normalized score all-order bounds、q→m）。故
```
E_f r s_q = Λ+o(1),
E_f r R_N = −E_f X·∇b_q + E_f q g'
           = a G−2τm+o(1).
```
最后使用真实 mean stationary balance，b_q 的线性、三次、二次 homogeneous Euler derivatives。于是对任意固定 real α,λ，**新的联合必要 feedback lower**
```
D_force >= 2 [α Λ+λ(aG−2τm)]²/(C+sqrt(AB)) + o(1).
```
这是超越只用 q score 的 direct two-response inequality，消除 hidden scalar force 对假设独立的需求。α=1,λ=0 精确退回原界。并未在当前轮宣称最坏 moment box 的数值门槛提高；下一轮须将已证 Q/G/A_grad/J 等 joint envelopes 放进区间优化，实际存在/排除临界仍需真实总体 force upper。

## Gate 2：实际 first-generator propagation 费用的新上界来源

ROUND08 的原 frozen frame signed mixed triad certificate 与 ROUND10 true all-cutoff derivative 不变。此次实际真实 b²、score trace 界及 b*=2s/V−b 的 exact aggregate variance E||b*||²=E||b||²（unweighted，或 regular weighted slice o(1)），将原 forward/backward 两个 generator 全态 norm 统一压至 <32.217 second moment，无 Gaussian approximation。可代入 ROUND08/10 的实际 mode propagation bounds 与 true variogram，提供更紧但仍保守的 upper；对特定原 B triad 的跨 R sign，还欠相应 **directional** b_i/ψ_c b_j rates（不能拿全态 norm 当作时反小量）。因此不宣称 finite h 证书通过，也不改变原 R3 same-box conditional PASS。