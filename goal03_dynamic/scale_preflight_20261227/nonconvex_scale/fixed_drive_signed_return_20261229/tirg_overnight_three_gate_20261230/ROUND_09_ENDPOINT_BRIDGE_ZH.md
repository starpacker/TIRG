# 原真实 endpoint/bridge 条件噪声底：无慢临界假设的普适物理时钟约束

**Gate D OPEN。** ROUND08 的 early-variogram floor 可进一步直接从双端 Malliavin control 证明，不需要候选 Λ 下界、hidden root decoder、正则 scaling。此处同时给出原固定 frame bipartite camera 的真实 soft innovation 下界；它不是时反 KL 下界，二者不混淆。零新物理积分。

## Gate 1 / 3：任意真实 unit Fourier 坐标，给定整个隐态轨迹及初态，终点方差仍有严格噪声底

原 X_t 实际有限 R stationary diffusion；e 单位实 Fourier mode，F_t=<X_t,e>−E<X,e>，S=Var F，χ=VS。定义 k²=E||Db e||², Λ=−E<e,Db e>。原矩界给 k≤k_max 一致（k>0），|Λ|≤k。令 C=(X_0,H_{[0,T]})，H 为全部 e 正交坐标连续真实路径，**C 包含完整初态，不只观测 camera**。对 joint test g(F_T,C)，构造 deterministic tangent path v=θ(t)e, θ(0)=0 θ(T)=1，hidden path shift identically zero、初态为0。真实 adapted Malliavin duality gives
 E ∂_{F_T}g = E[g ∫sqrt(V/2)(θ'e−θ Db e)dW]。
Cylinder test 稠密逼近；disintegration 得条件一维 score 的平均平方 bound，与 ROUND08 相同，且不涉及初态 score。选择 θ=sinh(kt)/sinh(kT)，直接计算
```
J_T^cond= E I(F_T | C) <= (V/2)[Λ+k coth(kT)] .
```
每个 conditional distribution 的 score IBP 与 Cauchy（截断测试再极限）给 Var(F_T|C) I(F_T|C)≥1；Jensen 后
```
E Var(F_T | X0,H_path) >= 2/[V(Λ+k coth(kT))].
```
因此任何基于完整初态与全部 hidden future 的 F_T predictor MSE 均≥右端。尤其 F_0 是 C 可测，
```
D_F(T)=E(F_T−F_0)^2 >= 2/[V(Λ+k coth(kT))]
       >= 2/[V(2k_max+1/T)].                    (1)
```
后式用 coth x≤1+1/x。真实 time correlation 不可能在任一 fixed physical T>0 完全无 microscopic increment；(1) 对任何 cutoff、任意真实固定 T（亦可随 R 变化）成立，无正则临界候选前提。

原独立 Abel m(T) 的 exponential variance identity:
 χ(1−m(T))= V/2 E_{t~Exp(T)} D_F(t)。
仅积 t≥T 概率 exp(−1)，(1) 给
```
χ(1−m(T)) >= exp(−1)/(2k_max+1/T).
```
因此若真正同一临界族 χ~R^p、独立物理 Tcorr~R^z，且声称无 fast component 的 pure scaling 在 fixed physical 或增长 predecorr 时窗满足 1−m(T)≤C(T/Tcorr)^γ，必有 **γ z≤p**。不必根 decoder/正则 slow slice；这由原非退化微观热噪声和真实 Fisher control 直接支付。若模型有额外 O(1/χ) 快成分，约束不适用该删减后的 scaling ansatz；实际 z/γ 未定，不能用这条下界宣称 z 已知。

## Gate 2：真实双端 bridge 的额外模创新不能被其他 latent measurement 精确决定

选一实 mode e 的内部测量时刻 t*=u，固定两个邻接时间 t_l<t*<t_r，L_-=t*−t_l>0, L_+=t_r−t*>0。条件数据 C 可包括：
- 完整初态（在 t_l 或更早）；
- **整个时间窗的全部 e 正交模态真实轨迹**；
- e 在 [t_l,t_r] 外的全部 path 及两个端点。
shift v(t)=θ(t)e，外部0、θ(t_l)=0, θ(t*)=1, θ(t_r)=0，在两段各用最优 sinh ramp（反向下降同理）。连续 piecewise smooth 即 adapted Malliavin 控制允许，不需要导数在 t* 连续。任意 joint test 导数仅作用在内部目标 F(t*)，所有条件数据 shift 为零。此次 cross ∫2Λ θθ'=0，因为两个外端点为零。于是
```
E I(F(t*)|C) <= (V/2) k[coth(k L_-)+coth(k L_+)] = J_bridge,
E Var(F(t*)|C) >= 1/J_bridge .
```
若 L_± 固定或增长、k uniform upper，真实内部额外模 latent conditional variance 至少 c/V。原五帧间隔 h_phys=R²*.004，可将某个内部帧（三个内部帧）额外实模作为 e；相邻 frame gap 两侧均原 physical h；其余相机 modes、额外 mode 其他帧只是 C 的子集，所以给这些实际 finite movie latent data 后 residual variance 仍≥1/J_bridge。该结论不要求 projected dynamics 为 Markov，不把两近帧视为独立。

原独立 additive Gaussian detector Y=α_R F(t*)+N，N∼N(0,σ²)，与 C 和轨迹独立。以 conditional density sup ≤sqrt(I_cond) 得平均 h(F|C)≥−.5 log J_bridge。条件 EPI 和 convex Jensen 给
```
I(F(t*);Y | C)
 = h(Y|C)−h(N)
 >= .5 log[1+α_R²/(2π e_math σ² J_bridge)] >0 .
```
其中 α_R 是原 physical→raw detector conversion，不被调整；若 α_R∼√R、固定 σ，J_bridge=O(V) 则 crude strict lower∼R^-2。这说明即使给了比实际 shared movie 多得多的完整 hidden traj/initial/endpoints，额外 noisy readout 仍有实际 state innovation，不存在由其他 modes/frames 精确 deterministic 复原的捷径。

**此 MI 是状态创新信息，不是 forward/reversed KL，不可拿正值当作 I_B−I_A 或 theta PASS。** 两台相机都可能有 state innovation；哪台保留的时反信息更多仍需 ROUND08 的真 signed triad 条件、共同 J² 竞争及传播余项。完整 Gate D 严格未通过。