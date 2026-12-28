# 原实际 mixed radial 响应的单侧 reached-current H^{-1} 价格

固定原 actual parity stationary μ=ρ_s，real reversible A=−L_s≥0, energy ||A^.5 f||²=D E||∇f||². 原 θ orientation skew T_a=V_a·∇、T_s=V_s·∇；两 current true μ-solenoidal。one-frame exact mixed ∂λθ:
 M_h(f,g)=∫ [〈P_{h-t}f,T_s P_tg〉+〈D_{h-t} f,T_a P_tg〉+〈P_{h-t}f,T_a D_tg〉]dt.
此时 D_t 是实际 bounded density-insertion (D∇d∇) Duhamel, 已证 dimension-free L²与 A^.5 smoothing。不再要求一个对全配置空间所有 tests 都成立的相对 sector κ。

## 1. 实际 reached negative-Sobolev 方向

定义对任意合法 u，
 J_V(u)=||A^{-1/2} V·∇u||₂ (mean-zero pseudoinverse / dual energy norm, ∞ allowed).
因 div(μ V)=0,
 〈V∇u,w〉=−Eμ[u V·∇w].
故严格 Hilbert dual identity 
 **J_V(u)=D^{-1/2}||Π_grad^μ(u V)||₂.**
这里 Π_grad 是闭梯度子空间 L²(μ) 投影（而非全 EPR norm）。若 u bounded 且 true V L² 则 finite；添加 u 的常数无影响。这是实际已达到 u 的概率流在可激发梯度方向上的投影。定向 J 可由 actual weighted Poisson/Helmholtz 形式变分直接定价，仍不能用 global V² 宣告 physical J scale。

由 skewness，D_t 总可以放在 energy 一侧：
 |〈D_{h-t} f,T_a P_tg〉|≤||A^.5 D_{h-t} f||₂ J_{V_a}(P_tg),
 |〈P_{h-t} f,T_a D_tg〉|≤J_{V_a}(P_{h-t} f)||A^.5 D_tg||₂.
因此由独立 C1=2.914056... energy smoothing,
 **|M_h(f,g)|≤∫ ||A^.5 P_{h-t}f|| J_{V_s}(P_tg) dt
   +C1||d||∞∫[||f||₂ J_{V_a}(P_tg)/√(h-t)
                      +||g||₂ J_{V_a}(P_{h-t}f)/√t]dt.**
此是真实一帧方向上的 one-sided relative current bound, 不用 hypothetical all-domain sector 或全低 ∇P(df) shape。如果实际 J_{V_a}(P_t g)≤κ_g/√t, 同 f，则积分 π κ；若 actual reached current only uniformly bounded from physical directional property，积分≤2√h times bound。仍要求 physical relative d/J source, 并非 Jp 自动成立。D_t bounded d estimate 可由上一份 scalar K_t 精确公式替换更细的 conditional d pairings。

## 2. 对有界真实相机方向的额外 exact compression

对任何实 u,w，Π_grad(uV) 可剔除任意常数 C；对固定另一 test w, 还可剔除任何 u component Φ(w) 因 E[Φ(w)V∇w]=E[V∇Ψ(w)]=0（Φ=Ψ′），也可对保持 V-invariance 的其他 functions 延拓。这样可用实际 conditional projection 消除与 w 无关的流，而不声称 V∇w=0。对实际 detector f,g bounded, P_t 步 bounded, true one-sided J finite；但若用 J≤D^-1/2 ||u V||₂ 代替，会丢掉 signed projection，回到不够精细的全场价格。

## 3. 源物理归一化与缺失

V_s=P_sol^{μ}(d b1), V_a=b1−∇d−dG (D=1 engineering), 真 h=.004 fixed. J_{V_a}(P_t ability) 与原 observed odd detector current 的实际 relation 必须从 projection onto camera reached gradients 证明；前期 high conditional smooth transport、tail localization 能支付坏场 amplitude 但不自动控制核心 Q current. 要证明 Gate D，必须给上述两个 current projection 的相对临界 scale，及 d K_t 的真 signed low p price / pure J² exclusion。R3 finite conditional KL gap不等于这些统一 estimates。 
本 lemma 的用途是精确缩小当前应定价对象：**actual one-sided reached projected current**，而不是要求全系统 sector 或反复构建 detector 表示。由 agent 独立的 D_t H¹→H¹ + complex tilted finite-difference tail estimates可进一步允许 h→fixed 的 near endpoint 与 bad-amplitude current contribution；尚待验证其具体物理方向。零新增积分，Gate D 未通过。
