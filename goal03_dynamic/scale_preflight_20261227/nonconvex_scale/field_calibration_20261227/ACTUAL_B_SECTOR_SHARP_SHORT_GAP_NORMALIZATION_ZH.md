# 真实 A/B 同预算 short-gap 精确系数：odd J 与 even mixed current 的实际可见归一
延续真 finite-R exact sharp KL limit 与 group sector theorem，应用 actual stationary parity homotopy。原 A/B 相机与五帧 Gaussian noise 不变；不新采数据。此结果将真实 short-time normalization 限定到**三种实际 stationary conditional projected currents**，并给 B 任何幅度的非抵消下界。仍需 uniform physical critical limit。

## 1. B 的两个 arrow sectors 各有 exact h² coefficient
共同 coalescent law 为 ρ_s 经原 B linear O_B 与 Gaussian mean noise Γ/5。令 a(Ȳ)=Γ^-1/2 E_{ρ_s}[C_B V_a|Ȳ], s(Ȳ)=Γ^-1/2 E_{ρ_s}[C_B V_s|Ȳ]。V_a R-odd, V_s R-even，均对 ρ_s 真正无散。
群 sector pairs V⁺=(P+RΘP)/2,V⁻=ΘV⁺；W⁺=(P+RP)/2,W⁻=ΘW⁺。其 exact short-gap coefficients 可用上一轮 common-noise joint entropy chain rule 再增加一个 fair latent sign mark：σ=+ 选原 forward-vs-reverse coupling，σ=− 选 R 的相反（V）或同号（W）coupling；每个 mark 有相同 stationary initial law，joint Gaussian detector shift difference 的 L²极限成立。积分 mark 后 coalesced current 是 odd 或 even flux half-combination，common mean noise term仍因 true weighted divergence-free 消去。故对实际 stationary rectangle (j,p)
 **lim_(h→0) K_V(B,j,p;h)/h² =20 j² E||a(Ȳ)||²**, independent of p,
 **lim_(h→0) K_W(B,j,p;h)/h² =20 j² p² E||s(Ȳ)||²**.
这里 true conditional score 不需要 full path DQM，上一轮 joint-minus-conditional entropy proof适用。Actual B sector v 的非零已在 R3–6 证明；w_B 是否非零需独立检查。K_U 为静态 parity sector（any lag positive R3–6 已证）；不能将它直接等同 p scaling field。

## 2. 真总 B short coefficient 的 exact nonnegative decomposition
令 d_Y=E_{ρ_s}[d|Ȳ], actual homotopy marginal density relative to same coalescent even reference =1+p d_Y；projected actual current conditional =j(a+p s)/(1+p d_Y)（这里 a,s 已 whitened）。真 previous coefficient:
 lim I_B(j,p;h)/h²=20 j² E[(||a+p s||²)/(1+p d_Y)].
在 coalescent reference 下严格 R_B symmetry（third shell flip），d_Y odd, a anti-equivariant, s equivariant；Γ commute R_B. 取两 partner 的平均，代数 exact 得
 **lim I_B/h² =20 j² { E||a||² + p² E[||s−d_Y a||²/(1−p²d_Y²)] }**.
等价式以 E||s||² 作中心也成立。因分母 >0 (finite positive actual densities and detector), asymmetric correction nonnegative。真实 actual B 的 odd J-like coefficient 受严格保护，不会由于混合 sector 相消成0；这比仅 Gaussian closure sign 强。第二项是 conditional parity label arrow 的耦合（v−uw 的 short-time counterpart），不是简单把 s² 直接相加。
对于原 A：R 在 camera 上 identity, d_Y=0,a_A=0 exact，故
 **lim I_A(j,p;h)/h² =20 j²p² E||s_A(Ȳ)||²**.
Actual j=p=1。两相机同样五帧，factor20 相同，不存在任意改变预算/probe noise 的比较。

## 3. 对核心物理 exponent 的可验证 target（非 tautological p）
在每 R 的原实际固定 physical g,H，定义 observed odd current norm (A_R=||a_B||_{L²}), mixed A (S_R=||s_A||_{L²}), plus B 的 nonnegative correction. 若 uniform relative short macro lag expansion 成立、B correction ≤C A_R²、共同 lag/time normalization，则 I_A/I_B 同阶 S_R²/A_R²。这把原 desired θ 差的关键部分化为**真实 stationary projected current norms**，无需先从完整未知 path action 学一个任意混合指数。
但 **不能把 p_R 定义成 S_R/A_R 再宣称 p_R 是 energy RG dimension**；真正 physical claim 必须独立固定 Ising σ/E Wilson overlap, actual parity quotient 与 field calibration（CRITICAL_JP_CALIBRATED_MATCHING_GATE）。需证明 S_R/A_R 同该 independently matched p_R∼R^−(Δ_E−Δσ) 同阶，从实际 dynamics 和 coarse-grained observer 投影得来。B odd normalization A_R 还要确证对应真正 J eigenmode。 
本页完成 exact true finite-R coefficient/integral structure（无 Gaussian substitute、无新 trajectory），未证明 R-uniform expansion，未把 h=.004 当 h→0；actual Gate D still NOT PASS。
