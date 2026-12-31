# E 解析准备 — M2 任意线性相机的精确短窗选择定则与同资源非高斯系数

这是原 roadmap Phase04 的独立理论准备，不正式启动 Phase04（Gate D 前提未通过）。原 M2 有真实 quartic interaction u>0、有限格点，全部坐标时间反演偶，驱动固定。没有新轨迹、确认集、或物理协议调整。继承原 Phase01 Gate B 校准的模型定义，推进 R127 的一般含噪短窗证明。

## 1. 精确无条件静态 Gibbs 与全历史盲道

dΦ=(-Γ∇H+g K∇H)dt+√(2ΓT_b)dW, K=J⊗B，J=[[0,-1],[1,0]]，B 对称固定，H 是 O(2) 对称四次格点 Hamiltonian。ρ∝exp(−H/T_b) 为真稳态，因为 div(K∇H)=tr(K Hess H)=0 且 ∇H·K∇H=0。稳态速度 j=g K∇H，固定驱动的真实逆过程 g→−g；反射 R:(φ1,φ2)→(φ1,−φ2) 保持 H 且 RKR=−K。故任意完整路径长度有 P_g^rev=R_*P_g。只读 φ1（任意全空间、时刻、历史、独立反射不变噪声），正逆边缘律完全相同，I=0。全态 EPR = g²/(ΓT_b) E||K∇H||²>0 当 g≠0 且 K≠0；反演 convention 不应偷换磁场协议。

## 2. 任意有限维线性相机的短时精确 Fisher 选择定则

取线性相机 C、每帧固定正定 Gaussian 读出噪声 Σ、n 个对称时间网格 ht_l，c_l=t_l−mean(t_l)。令 Y=CΦ+Z，Z∼N(0,Σ/n) 为零窗口平均读出，p(y) 是真实静态 convolution density，F_C=E_p[(∇log p)(∇log p)^T] 为其**静态位置 Fisher 矩阵**。实际 Gibbs quartic confinement 确保任意平方指数矩、drift 的多项式矩，故 R127 局部泰勒与 Jensen 公共密度下界的严格二阶 KL 定理在这种真相互作用有限格点直接成立：
    lim_{h↓0} I_C(h)/h² = 2 Σ_l c_l² E[ v(Y)^T Σ^−1 v(Y) ],
    v(Y)=E[C j(Φ)|Y].
关键是此 M2 真 Gibbs 分部精确消掉未知全部隐藏相互作用条件电流。对任意紧支平滑测试 f，
    E[v(Y) f(Y)] = g E[C K∇H f(CΦ+Z)]
                = gT_b C K C^T E[∇_y f(Y)]
                = −gT_b C K C^T E[f(Y)∇log p(Y)].
所以 v(y)=−gT_b Ω_C∇log p(y), Ω_C=C K C^T，得
    lim_{h↓0} I_C(h)/h²
      = 2 Σ_l c_l² g² T_b² tr(Σ^−1 Ω_C F_C Ω_C^T).       (1)
无 Gaussian latent 假设、无 harmonic approximation、无 weak-g 展开，完整非 Markov 电影已通过 R127 真多时密度短窗展开。矩阵 F_C 由真实静态非高斯读数确定。对方差正定的 Y，分部+Cauchy-Schwarz（矩阵 Schur 补）给 F_C≽Cov(Y)^−1，噪声条件 score 则给 F_C≼n Σ^−1。故在 g≠0 且网格非退化下 (1) **严格正 iff Ω_C≠0**：
    2Σ c_l² g² T_b² tr(Σ^−1 Ω_C Cov(Y)^−1 Ω_C^T)
      ≤ lim I/h²
      ≤ 2nΣ c_l² g² T_b² tr(Σ^−1 Ω_C Σ^−1 Ω_C^T).
这是原相互作用 M2 在任意线性相机上的短窗选择规则：不是“传感器多则一定可见”，而是观测行空间是否具有非零 K 反对称配对。Ω_C=0 只意味着 h² 项消失，除非另有全路径反射对称，不宣称全部更高阶时间箭头为零。

## 3. 真等资源的 forbidden/allowed sensor 对照

取任一真实空间单位向量 w，β_w=w^T B w≠0（不要求 w 为 B 本征方向），U=w·φ1，V=w·φ2。allowed camera:
    Y_1=U+Z_1, Y_2=λ V+Z_2.
forbidden 控制:
    Y_1=U+Z_1, Y_2=λ U+Z_2.
两者相同空间 footprint、相同通道数、同 gain、同正定对角噪声 Σ=diag(σ1²,σ2²)。因 O(2) 内部对称，Var U=Var V=s²，故每通道 SNR 完全相同；控制为重复 even channel 的独立噪声读出，不给 allowed 额外空间测量。forbidden 两独立读出可同时处理任意历史，仍严格零 KL。allowed 的 Ω_C=λβ_w J，(1) 化为
    A(λ):=lim_{h↓0} I_allowed(h,λ)/h²
       = 2Σ c_l²(gT_b λβ_w)²
          [F_{22}/σ1² + F_{11}/σ2²].                 (2)
在五帧网格 t=0,1,2,3,4，因 Σ c_l²=10，系数因子为20。由于真实等时 O(2) 使 Cov(U,V)=0，
    20(gT_bλβ_w)² [
     1/(σ1²(λ²s²+σ2²/5)) + 1/(σ2²(s²+σ1²/5))]
       ≤ A(λ) ≤ 200 (gT_bλβ_w)²/(σ1²σ2²).          (3)
每个 λ≠0 下均是严格正有限界，不需要知道任何真实轨道统计。且 A(λ)=Θ(λ²) 当 λ→0，常数取真实 s² 与原固定噪声参数。弱 λ 的阶由实验测量几何而非改变 H/g 得到。反射保持扰动（任意 O(2) 四次相互作用系数或保持 RKR=−K 的 B）仍精确保留盲道；非零 Ω_C 的短窗解禁不需要微调。

## 4. 样本检测和不可混用的限制

固定有限盒、每个 λ≠0、h↓0 下 R127 的共同密度 L² 展开还给 Hellinger h² 领先有限正系数，H/I→1/4（用 √p_h−√q_h 的一阶差，公共 Gaussian Jensen 密度下界）。因此独立同向重启的固定错误阈值 N_δ=Θ(h⁻²)；以先 h↓0、后 λ↓0 的迭代极限，领先样本成本因子为 Θ(λ⁻²)。未宣称 h,λ,R 三极限一致，未把短窗系数直接代入固定大帧距。

至此 E 的**理论**部分不只是群论盲道，还给任意线性相机的真正 interacting 完整 noisy window 领先系数、真实同资源 comparator 和量化 λ 恢复。在固定格点之外或原 Phase04 冻结网格上仍需数值匹配；当前仅旧 Gate B 16 项校准回执，无新 Phase04 确认。不能因这个独立数学结果跳过 D 或宣布 E 正式 PASS。