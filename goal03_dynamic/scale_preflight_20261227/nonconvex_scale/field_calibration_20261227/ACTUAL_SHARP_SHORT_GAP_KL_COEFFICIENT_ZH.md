# 真实 noisy five-frame 的精确短帧距 KL 系数：无需全路径 DQM 或指数尾假设
固定 actual finite R stationary diffusion (dX=b(X)dt+sqrt2dW), reverse drift b†=b−2v, 原线性可见 camera O=CX, detector noise covariance Γ>0. 五帧 t_i=ih (i=0,…,4)。此前已证真实 A/B R3–6 conditional current 非零故 I=Θ_R(h²)。这里给**精确 limit**，利用 joint Gaussian detector coupling entropy chain rule，而非直接假设 observed KL 可二阶 Taylor。h→0 为数学 family，不改原 h=.004 protocol，不新增物理采集。

## 1. 共同 Brownian 与 Gaussian conditional joint experiment
将真实 stationary forward X 和 reverse X' 从同一个 X0~ρ 与同一 W 开始；smooth local drift, stationary nonexplosive 边缘。记 underlying randomness ω=(X0,W)，law π fixed; latent movie means
 Z_h^+=(C X_{ih})_{i=0}^4, Z_h^-=(C X'_{ih})_{i=0}^4,
 D_h=(Z_h^+−Z_h^-)/h.
则
 D_h→D_0=(2i Cv(X0))_{i=0}^4  in L²(π).
理由 additive noise 正好抵消；时间积分平均的 b(X_t),b†(X'_t) 在 L² 连续 at0（真实 stationary b,b† L² 已由 Fisher/drift moment 证明，先 bounded continuous approximation 则由 path continuity，尾用 stationarity）。共同 Z_h^±→Z0=(O0,…,O0) a.s./L²。

用 joint (ω,Y) laws P_h^J=π(dω)K_{Z_h^+}(dy), Q_h^J=π(dω)K_{Z_h^-}(dy)，K Gaussian covariance Γ_5=diag(Γ,...,Γ)。观测 marginal P_h,Q_h 为真实 forward/reverse noisy movies。由于共 underlying law，**exact joint entropy**
 D(P_h^J||Q_h^J)=½ h² E_π||Γ_5^−1/2 D_h||².
定义 joint limiting score S0(ω,y)=D0ᵀ Γ_5^-1(y−Z0), base Q0^J=π K_Z0。则 joint KL/h²→½ E_Q0 S0².

## 2. 真 signed joint derivative L¹ 与可见 score
Gaussian kernel shift derivative:
 [K_{Z_h^+}−K_{Z_h^-}]/h
 =∫₀¹ D_h·∇_z K_{Z_h^-+u hD_h} du.
由 D_h→D0 L²,L¹, Z_h^-→Z0，Gaussian derivative translation L¹ continuity 及 norm bound C||D_h||，右边在 π×Lebesgue 的 L¹ 收敛到 Q0^J density ×S0。这个结论仅用 L² drift moments，不需要 underlying path likelihood 展开或全场指数矩。因而对于任意 bounded fixed test f，有明确 first signed derivative，visible score
 s(y)=E_Q0[S0|Y=y].
先用 entropy variational formula D(P_h||Q_h)≥h E_P f−log E_Q e^(h f)，bounded f 的 uniform second Taylor（不是 DQM），取 h→0，优化 bounded 截断 s，得
 liminf I(h)/h²≥½ E s².

## 3. Chain rule 给 sharp upper：不可见 score 的剩余能量由 conditional entropy 支付
joint entropy exact chain
 D(P_h^J||Q_h^J)=I(h)+C_h,
 C_h=E_{P_h^Y} D(P_h^J(dω|Y)||Q_h^J(dω|Y)).
对任意 bounded f(ω,y)，conditional entropy variational:
 C_h ≥ h E_{P_h^J}f−E_{P_h^Y} log E_{Q_h^J}[e^(h f)|Y].
Taylor log moment 对 bounded f 一致，得
 C_h/h² ≥ h^-1 E_{P_h^J}[f−E_{Q_h}[f|Y]] −½ E_{P_h^Y} Var_{Q_h}(f|Y)+o(1).
被括号的 conditional centered function 在 Q_h 下均值0；所以第一 term 用 §2 的 signed joint derivative。Conditional expectation 收敛细节：固定 y，Q_h conditional 分子 ∫π f(ω,y) K_{Z_h^-}(y)→∫π f K_Z0 by bounded dominated; denominator 正 Gaussian mixture 同样趋 Q0(y)。故对 bounded f，conditional means/variances pointwise 收敛，Y-marginal L¹ convergence (Gaussian translate + Z convergence)。联合 signed derivative 的 L¹ convergence 允许把有界 varying centered function 带入，得到
 liminf C_h/h² ≥ E_Q0[S0(f−E[f|Y])]−½ E Var(f|Y).
对 S0∈L² 取有界截断 f→S0，conditional projection contraction 给 supremum=½ E[(S0−s(Y))²].
从 joint limit 与 chain rule，
 limsup I(h)/h² ≤½ E S0²−½ E(S0−s)²=½ E s².
与 §2 lower 合并，**actual I(h)/h² limit 精确等于 ½E s²**。该 proof 不假定 global score exponential tails 或将 path DQM 直接搬进 observed KL；Gaussian conditional experiment 和 chain rule 直接保留不可见 score energy。它只在 fixed R,h→0 下，uniform R 不是自动结论。

## 4. Stationary visible divergence-free 抵消 common noise term
at h=0 Y_i=O0+N_i iid N(0,Γ)，Ȳ=O0+Nbar (cov Γ/5)，R_Y=Σ(i−2)Y_i (cov 10Γ)，R_Y 独立于 (O0,Ȳ)。S0=2 Cv(X0)·Γ^-1 Σ_i i N_i. 分解 Σ iN_i=R_Y+10(Ȳ−O0)。可见 current signed measure (mathscr J(o)=ρ_O(o)E[Cv|O=o]) divergence-free by true full stationarity and linear map. Gaussian convolution gives E[Cv·Γ^-1(Ȳ−O0)|Ȳ]=0（等于 convolution divergence /density，因子1/5），故
 s(Y)=2 E[Cv|Ȳ]ᵀΓ^-1 R_Y.
最终
 **lim_{h→0} I_R(h)/h² =20 E||Γ^-1/2 E[Cv(X0)|O0+N_(Γ/5)]||².**
这是真 finite R 原 5 frames 的精确 coefficient，若 conditional visible current 非零，Gaussian injectivity 保证严格 positive，且 finite. 与此前 bounded witness lower 和 shared-noise crude upper 一致但更尖锐。

## 5. 真 A parity homotopy 的 exact jp 平方 coefficient
在真实 stationary parity rectangle b_{j,p}, original A camera R-fixing, ρ_p=ρ_s(1+pd)。其 coalesced observable marginal 对 p **严格不变**（d odd cancels）。实际 stationary flux ρ_p v_{j,p}=j ρ_s(p V_s+V_a)，而 C V_a 的相机可见 conditional 投影 strict0 by R parity。因此
 E_{ρ_p}[C v_{j,p}|O]=jp E_{ρ_s}[C V_s|O].
由 §4，
 **lim_{h→0} I_A(j,p;h)/h² = 20 j²p² E_{ρ_s,noise}||Γ^-1/2 E[C V_s|O+N_(Γ/5)]||²**.
该 formula 在每个合法有限 R homotopy all magnitudes 成立，不需要 p→1 mixed derivative、unknown score 回归，也无 pure J²。Actual (1,1) gives physical coefficient。此处 j,p 为 interpolation multipliers, 不是 RG scaling eigenamplitude。对各 R3–6 actual A/B visible nonzero，真实 positive short-time coefficient 存在；需要 uniform R coefficient upper/lower 与 R-scaling of physical V_s, V_a/energy projection、uniform remainder、实际 h=.004。不能仅从本页 infer critical θ 或 Gate D。

无新增物理数据、没有更改冻结五帧。
