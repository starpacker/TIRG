# 同预算、同允许驱动阶数下的壳层选择规则：从有限阶禁止到投影幅衰减

**范围：** TIRG M1 连续主动场；本页只给严格结构定理与 Gaussian 对照，不修改已冻结 A/B、不开确认集、不购新物理数据、不宣称 Gate D 或 θ>0。候选 E 是理论对照，不是新的确认相机。

## 1. 先分离驱动次数和真正的观测指数

同一物理临界路径 b=ξ，固定标准化相机/帧/噪声预算，以各自正反密度 p,q 构造 a=(p+q)/2 与 r=(p−q)/(p+q)。若 R 是时间反演并交换 p,q，则 r(Ry)=−r(y), a(Ry)=a(y)，故
`I_C=∫ a r log((1+r)/(1−r))`。
因此 `I_C≥2 E_a r²`；若 |r|≤r_*<1，`I_C≤2/(1−r_*²) E_a r²`; 无一致界时，高 r 尾部另作严格积分（不可由 L² 弱展开直接控制 KL）。

若 g_eff=b^(−ω)，第一个**允许**的非零方向差阶 m，实际 `J_C(b)=E_a r²/g_eff^(2m)`。在一致 KL–J 同阶条件下，若 J_C∼b^(−2δ_C)，则 θ_C=2mω+2δ_C。δ_C=0 时，θ 只是通常的 2mω。若两个相机的 m 不同，如可能的 A/B 情况，两个 θ 不相等并不意味着存在新指数。更强验收是冻结同 m 同预算的两个通道、证明各自 J_C 有不同的非零幂。有限 R 的 K_B 排零只能支持识别 m 的候选，不能提供 δ 或有限驱动的一致极限。

## 2. 同 m 的几何候选：不等边与三等长 Fourier 三元组

真实 B 可改用共轭符号写成中性 triad q1=(1,0,0), q2=(1,1,0), q3=(−2,−1,0)，|q|²=1,2,5。考虑独立理论候选 E: (1,1,0),(−1,0,1),(0,−1,−1)，和为0，三腿 |q|²=2；都用三复数读数、同样帧数和 matched SNR。两者均有奇数阶中性三元组，允许 g 的线性响应；E 的一阶导数是否非零仍待真实相互作用证明。

在平衡 Gaussian 参考下 λ_i=K_i+m_0，K_i=9|q_i|²。完整物理 active quadratic drift 与所选中性三元组的可见分量系数 c_i=(K_j+K_k−K_i)/2。Gaussian stationary gradient projection 在该三元组减去同一个系数 cbar=Σλ_i c_i/Σλ_i，故 solenoidal coefficient v_i=c_i−cbar，Σλ_i v_i=0。此结论可从 weighted divergence 的三次势解直接推出；二次项中的不可见模条件期望在非零 q 腿上为0，因为 Gaussian 模独立且平均的配对总荷为0。对任意相机历史，高模积分不会在一阶生成额外项：一阶路径 score 是 additive stochastic integral 加稳态端点，隐藏 Brownian integrals 条件均值为0；独立隐藏高模的 paired drift 仅可能到零腿；端点项的隐藏条件平均按同一荷选择。故在 Gaussian 参考点，观测一阶 score 就是可见 gradient/solenoidal 投影的 score（独立相机噪声继续按条件期望投影）。

E 的 c_i 相等，三腿 v_i≡0。因此 **Gaussian 参考下 E 的整条可见路径一阶方向 score 消失**，所有固定采样窗与独立噪声也为零。B 的 v_i 不全为0，且选 f=X_i 与 h=共轭(X_j X_k)（按相位约定使配对荷匹配），它们是 OU 本征函数，λ_f=λ_i、λ_h=λ_j+λ_k。Duhamel 公式的 first-order antisym difference = 2〈h,A_1 f〉·(e^(−λ_f t)−e^(−λ_h t))/(λ_h−λ_f)，等率时为 t e^(−λ_f t)。括号对 t>0 严格正；〈h,A_1 f〉与 v_i 同号，Gaussian Wick norm 为正。独立零均值 detector noises 在不同通道的这一三次 moment 中消失（非零增益仅带正归一化因子）。所以 B Gaussian 一阶可见且任意固定正帧距存在非零 witness，而 E Gaussian 一阶不可见。

这里并不是声称 E 的 m=1 确认。u≠0 时高模与可见模不独立，hidden memory 可能在 g¹ 恢复 E；若恢复幅在固定点有非零极限，则与 B 同为 2ω，不是新的指数。若其 coefficient 只能由另一 RG 无关算符产生，才有候选 δ_E>0。等壳只是选择性零点，而不是对 θ 的结论。

## 3. 实际相互作用模型的严格短时三元组选择定则

E 的三中性 Fourier 腿能通过截断保持的笛卡尔 signed-permutation 群实现全部 S3 置换（脚本穷举48个变换）。真实固定驱动稳态场 (periodic, isotropic cutoff, homogeneous parameters) 若保持这些空间对称性，设 L_+、L_- 为实际正反生成元，μ 为共同稳态，V=(L_+−L_-)/2 为反对称一阶导子（连续模型）。则对三腿线性复坐标 X_i，稳态与乘积法则成立：
`0=E_μ V(X1 X2 X3)=Σ_i E_μ [(V Xi) Xj Xk]`。
前三项通过 S3 相等，因此每一项严格为零。即 E 观测的**瞬时三次中性反对称响应**在任意有限 g、u 及任何保持该空间对称性的真实稳态下恒等于零。这比 Gaussian 参考计算更强，但只禁止瞬时项/特定三次 observable，不禁止完整历史、高阶观测、或非零间隔的记忆项。独立 matched noise 不改变三腿 raw moment。

实际 B 的三腿长度不同，S3 不存在；此前严格 static K_B 非零证明恰属于无这种壳层对称保护的三元组。E 与其同总测量通道数、不依赖调低噪声或删除物理驱动。因此下一阶段（尚未获准新增相机确认采样）有清晰理论问题：计算固定点上 E 的 finite lag 投影 score 是否由隐藏 mode propagation 产生、首个允许混合算符及其 RG 本征值；特别是检验是否仅 O(u* g) 而非 b^(−δ)g。若 u*≠0 且 O(u* g) 振幅非零，E 不提供新指数。若对称性继续消掉 leading fixed-point operator，才推进 δ_E 证明。

## 4. 不应得出的结论
- E Gaussian first-order zero != E interacting all-history zero，更不是两个实际非零 θ。
- 真实 B 的静态系数排零 != 有限驱动 KL 的统一渐近。
- 两个不同 m 的相机获得 θ 不同 != 新信息指数。
- 此分析只制定一个严格可证伪的机制筛查；若不能证明 δ_E>0，应明确排除该候选而非包装成 Nature 主结论。

复算：python same_budget_shell_null.py。exact rational masses/curl coefficients 与 cubic symmetry group 直接枚举。
