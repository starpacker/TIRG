# 固定主动驱动、原电影稀有权：真实时积分条件 entropy 可支付裁剪 high pair

继续 tirg_actual_movie_conditional_entropy_pair 与 d20da71。上一页剩余 active baseline 条件熵乘电影稀有权 W，不能直接把全场 Fisher 上界乘 h。这里通过**真实路径相对熵及正反时间漂移**给出时积分的严格 h 因子。不假定活性条件强凸、快速全场混合、白化增益小或 weak-drive 一致解析。仍保留裁剪 observable 与对应的实际临界余项，未完成 Gate D。

## 1. 原路径权及被动参考

工程坐标，实际连续 M1，原固定物理 g_phys 导致 g_R=O(g_phys R^-1/2)，原五帧时钟，有限工程窗 T=4h_fr=.016（以下任一固定 T 也成立）。P 为实际主动固定符号 stationary path law；P₀ 为**同一物理 Hamiltonian 的被动 stationary reference**，可逆，势 U，密度 μ∝exp(-U)。真实 active ρ。F=g_R β，b=b₀+F，b₀=−D_XU。

原白化读片 Y 用真实潜在路径及独立 detector noise 得到。任意电影权 W(Y)∈[0,1]，E_P W=h>0。令 Q 为按 W/h 倾斜的真实物理路径边际（积分 detector noise 后仍有 dQ/dP≤1/h）。D(Q||P)≤log1/h。设
    B=1+log(1+R)+log(1/h).
以下常数与 R,h、原物理 g_phys bounded envelope 一致；R 不能代替独立 ξ。

## 2. 被动相对路径熵的有权能量界

原实际径向/势尾（Agent3 6306f2e scale/bridge.md 所用）给 E_ρ exp(A/2)≤exp(CR³)，A≈R³+R∫φ⁴，φ=√R ψ。因此对所有 t∈[0,T]，任意上述真实路径权
    E_Q∫φ_t⁴ ≤ C[R²+R^-1 log(1/h)].
原 β=9Π|∇sp φ|²，正交投影 L² 范≤1，bandlimited derivative 用光滑 Fourier 延拓的 Bernstein ∥∇sp φ∥₄≤C R∥φ∥₄。故
    E_Q∫₀ᵀ |F(X_t)|²dt ≤ C_T g_phys² [R⁵+R² log(1/h)].     (1)
无低相机 SNR 或稀有路径独立假设。

还需 Q 初态相对 μ 的 entropy。用真实平稳 Fisher I_abs=E_ρ|D_X logρ|²≤E_ρ|b|²≤R^{O(1)}（stationary IBP 截断；裸 K,r 多项式、u_R=O(R)、∫φ⁶≤||φ||∞²∫φ⁴≤N_R Z∫φ⁴，实际径向固定阶矩）。这是 polynomial，未假定量级 R⁵。设 n=N_R=O(R³)≥3，标准 Euclidean Sobolev
    ||sqrtρ||_{2n/(n−2)}²≤C_n I_abs/4,
C_n 可取统一常数（经典 Sobolev 常数在 n≥3 有界；非最优或尖锐均可）。α=2/(n−2)，于是
    E_ρ ρ^α≤[C(1+I_abs)]^{n/(n−2)}.
对正部 logρ 用 Eρ exp(α log_+ρ)≤1+Eρρ^α，以 Q₀/ρ≤1/h 倾斜 Jensen 得
    E_Q log_+ρ(X₀) ≤ C n B.
另由 quartic 势吸收负 r_R=O(R²) 的全局径向二次，U≥||X||²−CR³，故 log Z_μ≤CR³+O(n)。Q₀ 初值 U 上端由 A 尾 ≤C(R³+log1/h)。最终
    D(Q₀||μ)≤log1/h+E_Q(logρ+U)+log Z_μ≤C R³ B.          (2)
这不是全局被动 LSI 假设，也不要求 ρ/μ 的均匀 density ratio。

按 finite-R Girsanov/Föllmer relative entropy，Q 相对于 P_active 的 forward adapted control energy ∫E_Q|u|²≤log1/h，其中 dX=(b+2u)dt+√2 dW_Q。相对于 P₀ 的漂移差 F+2u，(1)(2) 得
    **D(Q||P₀) ≤ C_T [g_phys² R⁵+R³ B+g_phys² R² B].**    (3)
若需要严谨化：对 W 和漂移先局部化，Q 的有限 entropy 给 Föllmer drift energy；被动有限盒非爆炸、真实 Q drift square-integrable，entropy 控制公式由逐停时 Girsanov 和下半连续延拓。Q 有望是非 Markov，以下只用 conditional one-time drift。

## 3. 真实时变 tilted marginal 对 μ 的 score

设 q_t 为 Q 的真实 cut 密度。因为 P₀ 可逆，D(Q^rev||P₀)=D(Q||P₀)。相对同一个被动参考的正反 adapted control U_f,U_b 的两侧总能量各 ≤D(Q||P₀)。取给定 X_t 的条件期望，正、反短时时漂移的条件均值之和为 2 D_X log q_t（恒定扩散系数2的 stationary reference 下的一般时反公式；可由正反小增量分部积分在弱测试上得出，不要求 Q Markov）。故
    D_X log(q_t/μ) = E_Q[U_f+U_b | X_t].
Jensen 与 (3) 导出
    **∫₀ᵀ E_Q |D_X log(q_t/μ)|² dt ≤ 4 D(Q||P₀).**       (4)
这一步把稀有权直接并入真实 score energy，不需对不可见 ρ 的 score 分量分别估计，也不从被动 Poincare 推 active conditional convexity。

## 4. 回到原电影 high pair 的有权条件均值

固定每个 cut 的数学 safe high/low 划分 L_t,H_t，μ_H|L 是同一被动参考真实条件 Gibbs（physical Hessian≥cV）。原实际 active 条件 ρ_H|L，真实读片后条件 ρ_H|L,Y；g_K(L)=E_{μ_H|L} C_K 为裁剪中心 pair 的被动参考（C_K 全局 high 梯度 Lipschitz≤C K³，参见 d20da71）。定
    e_t(L_t,Y)=E_P[C_K(X_t)|L_t,Y]−g_K(L_t).
条件 Gaussian 读片 entropy inequality（tirg_actual_movie_conditional_entropy_pair）给逐 cut
    E_P W |e_t|² ≤ (C K⁶/V)[h B_h+E_P W log(ρ_H|L/μ_H|L)],
其中 B_h=O(B) 若原白化 movie M 有有限 R 幂上端（先前 radial bound）。最后一项不是乘 h 的无条件 KL；它恰等于 h E_Q log(ρ_H|L/μ_H|L)。按各 cut 的 true tilted q_t disintegration，
    E_Q log(ρ_H|L/μ_H|L)
       = E_{q_{L,t}}[D(q_H|L||μ_H|L)−D(q_H|L||ρ_H|L)]
       ≤ E_{q_{L,t}} D(q_H|L||μ_H|L).
对该真实 tilted conditional 使用 **被动参考** LSI（不需 q 或 ρ 自身 LSI），乘物理/engineering 梯度转换 D_ψ=√R D_X：
    ∫ E_P W log(ρ_H|L/μ_H|L) dt
        ≤ C h (R/V) ∫ E_Q|D_X log(q_t/μ)|²dt
        ≤ C h R^-2 D(Q||P₀).
将 (3) 代入得到
    **∫₀ᵀ E_P W |e_t|² dt
       ≤ C_T K⁶ h [ g_phys² + R^-2 B + g_phys² R^-3 B + R^-3 B_h ].**    (5)
对 h 有有限 R 幂下端、固定物理驱动、K subpower 时，右侧是 h R^{o(1)}。给定真实 movie 稀有权 W（如方向 posterior²），裁剪高 pair 的读片条件均值偏差的**时积分**不再有体积放大，也没有将无条件 active Fisher 生硬乘 h。条件中心 g_K 仍有 actual low response；必须使用同一 reached tests 结合这一估计。原五帧 detector noise 只在 (1)–(5) 的 Q 和 entropy 定义中积分，没有额外测量。

不能把 (5) 当成逐时刻/曝光点同样的界：只有 ∫dt 的预算。也不能把 bare full current 或 true dressed high transfer 未裁剪部分当成 C_K。active H_A/(p_B²H_B) 的 directional lower/upper、真实 clipped complement、完整 KL 的其他 source、独立 ξ/z 仍是 Gate D 的必要条件。这里只严格处理 active 基底稀有权这一项。未新增物理数据、未开 confirmation 或 Phase04。

## 5. 两个使用的维数/时反细节

Sobolev 常数无需随维数增长：对紧支撑 u，取 v=|u|^{2(n−1)/(n−2)}。一维 fundamental theorem 沿每坐标积和 Loomis–Whitney/Hölder 给 ||v||_{n/(n−1)}≤∏_j||∂_j v||₁^{1/n}。再用 Cauchy，q=2(n−1)/(n−2)≤4，p=2n/(n−2)，得到 ||u||_p≤q∏||∂_j u||₂^{1/n}≤4||Du||₂，故可取 C_n≤16。对 sqrtρ 可由真实 Fisher 域及截断逼近。用 log_+ρ 的指数矩时 Eρ exp(α log_+ρ)≤1+Eρ ρ^α，负 log 尾不会破坏 (2) 的上界。

一般（非 Markov）Q 的 conditional forward/backward 漂移之和公式也可弱证明：对固定光滑紧支撑 φ 和每个坐标 i，把 E_Q[φ(X_t)(X_(t−ε)^i−X_t^i)] 写为负的 forward 小增量乘 φ(X_(t−ε))，再减去 φ(X_t)−φ(X_(t−ε)) 与同一增量的乘积。前者除 ε 趋向负的 conditioned forward 漂移配对，后者趋向 −2E_Q ∂_iφ（扩散 coefficient2 的 cross quadratic variation）。与正向增量相加即得 E_Q[φ(b_f+b_b)]=-2E_Q ∂_iφ，即 b_f+b_b=2D log q_t。有限 relative entropy 的 Föllmer drifts 可取平方时间积分，先停时、再在时间弱测试积分得到 a.e. t 的关系，不要求逐端点光滑。在 (4) 中两臂的 energy 均以同一真实 Q 或其精确逆序计价。
