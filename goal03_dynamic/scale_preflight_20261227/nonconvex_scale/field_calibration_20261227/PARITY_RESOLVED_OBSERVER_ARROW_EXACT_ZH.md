# 同一实际映画的三种可分辨奇偶 sector：无需改变相机预算的 J/p/mixed 判据
本页把前轮真实 finite-drive parity homotopy 与原 A/B 相机几何提升成**任何真实路径 law 的群投影恒等式**。原 B camera 的 R 操作只翻转第三 complex shell（k_x=2 偶，另外两 shell k_x odd 保持）；原 A 三 shell 均 k_x odd，所以 R 在 A movie 上为 identity。独立等方噪声保持该变换 equivariance。这允许同一 B movie 的数值重标记（不创造第二份测量）。本页是 actual path law/detector 的数学框架，未新采 physical trajectories，Gate D NOT PASS。

## 1. 真实 fullpath 四群 law 的 exact positive decomposition
令 R=spin sign×πx spatial translation，Θ=帧或完整路径时间反演，两 commute, involutions。P 为原 actual finite-drive stationary path law，在有限 R nondegenerate diffusion 下四 conjugate laws 等价（localized Girsanov）。定义正的 invariant base
 M=(P+RP+ΘP+RΘP)/4.
引入三 signed densities relative to M:
 u=d(P−RP+ΘP−RΘP)/(4dM)  (R-odd, Θ-even),
 v=d(P−RP−ΘP+RΘP)/(4dM)  (R-odd, Θ-odd),
 w=d(P+RP−ΘP−RΘP)/(4dM)  (R-even, Θ-odd).
故
 P=(1+u+v+w)M,
 RP=(1−u−v+w)M,
 ΘP=(1+u−v−w)M,
 RΘP=(1−u+v−w)M.
每一项都 positive，|u|,|v|,|w|<1. u 是 actual parity-time-even asymmetry sector (potential p-like but not automatically energy operator), v 是 odd irreversible sector (J-like), w 是 camera-A 可见 mixed arrow sector。该分解是线性群投影，**coarse-graining / detector pushforward 与群 equivariance commute**，即使 coarse path law 非 Markov。此性质比假设 effective generator 独立的 J,p 结构更基础。

## 2. 真实 log-character 的三色精确混合恒等式
相对于任意 R,Θ invariant reference Q，令四 log RN densities (ell_0,ell_R,ell_Θ,ell_{RΘ})。按同一 character 作平均得到 c (even-even), α (odd-even), β (odd-odd), γ (even-odd)，于是四 density 分别
 exp(c+α+β+γ), exp(c−α−β+γ), exp(c+α−β−γ), exp(c−α+β−γ).
由 cosh/sinh 展开，M/Q=e^c(coshα coshβ coshγ+sinhα sinhβ sinhγ)。从此严格获得
 **w=tanh[γ+atanh(tanhα tanhβ)]**,
 u=tanh[α+atanh(tanhβ tanhγ)],
 v=tanh[β+atanh(tanhα tanhγ)].
没有弱展开或假定 small global scores。( |atanh w|≤|γ|+|αβ| ) exact。对原 actual parity path likelihood（上一轮），α=D_U, β=A_o, γ=A_e，其内在 even-time-odd term γ 已有真 steady identity Vs=Psol(db1)，是 actual mixed physical source；不能误把它删掉成仅 readout 混合。
Pure odd current family RΘP=P ⇒ α=γ=0 ⇒ w=0 all orders，pure reversible family ΘP=P ⇒ β=γ=0 ⇒ w=0；这些 exact cancellations under any equivariant coarse-graining preserve，明确排除沿真正 symmetry axis 的 J²，而不假定 generic RG λ 就是此纯轴。

## 3. 原 A 与 B 的不同 projection：B 中两个箭头方向不能互相抵消掉总 KL
对任何 equivariant measurement kernel，使用 M_Y=pushforward M, u_Y=E_M[u|Y] 等。 
* 原 A 的 R_Y=identity，因此 u_A=v_A=0 exact。前后 density 相对 M_A 为1±w_A，所以
 **I_A=2 E_{M_A}[w_A atanh w_A]**.
* 原 B 的 R_B=flip third complex reading（all five frames），Θ_B=reverse frames。M_B 对两 involutions invariant。真实时间对称 movie measure S_B=(P_B+ΘP_B)/2=(1+u_B) M_B，signed half difference=(v_B+w_B)M_B。于是
 I_B=2 E_{M_B}[(v_B+w_B) atanh((v_B+w_B)/(1+u_B))].
由 x atanh x≥x²，且1+u_B≤2，
 I_B≥E_{M_B}(v_B+w_B)²=E_{M_B}[v_B²+w_B²]
（交叉项因 v_B R-odd,w_B R-even,M_B invariant 精确0）。**因此 R-odd B arrow 与 mixed even B arrow 在真实总 KL 的这一严格 lower bound 中不能因有号相加互相抵消**。这比从一个 arbitrary signed triad 猜测 B global amplitude 更强。所有公式按 finite positive densities，极端情况也可 monotone limit；Gaussian detector 自然相容。

## 4. 同一 B movie 可独立分离三个 sector 的 KL（不增加样本或更换物理观测）
定义三 pairs，只对同一 B law 作 algebraic mixtures:
 * U⁺=(P_B+ΘP_B)/2=(1+u_B)M_B, U⁻=R_B U⁺=(1−u_B)M_B.
 * V⁺=(P_B+R_BΘP_B)/2=(1+v_B)M_B, V⁻=R_B V⁺=(1−v_B)M_B.
 * W⁺=(P_B+R_B P_B)/2=(1+w_B)M_B, W⁻=Θ W⁺=(1−w_B)M_B.
每个 sector divergence K_U,K_V,K_W 分别 exact 2 E_M u atanh u,2 E_M v atanh v,2 E_M w atanh w。这是三种可复制的 population law functionals，而非把同一个 sample 四份当独立新记录。静态只可直接诊断 u 的部分；真实 whole movie dynamics 需要实际 signed estimator/数学积分，旧无序 snapshots 不足。 
研究上可分别检验 physical p 候选的 time-even parity sector、pure J-like time-odd parity sector、mixed even-arrow sector，并与 A w_A 比较。注意 u_B 未必就是 Ising energy readout Wilson coefficient；需要 actual critical normalization、校准 Schur complement、竞争 operator 排除。不同 sectors 的 exact KL 并不自动相等于特定 exponent，但比单一 aggregate EPR 更可证伪。

## 5. 统一尺度与相机选择的严格充分条件
若在真实 R→∞ normalized five-frame law 上，B 的 odd irreversible v_B 具有 Ω(J_R) 有界 witness，且完整 B χ²上界 O(J_R²)，同时 A 的 projected w_A 有 Ω(J_R p_R) 有界 witness 和 full χ² O(J_R²p_R²)，则 Pinsker/positive detector kernel 与 §3 给 I_B=Θ(J_R²),I_A=Θ(J_R²p_R²)。若 relative physical spin-energy Wilson coefficient p_R∼R^−(Δ_E−Δσ)，即可推出目标 θ 差。 
本页严格建立了 group sectors、exact nonlinearity、measurement selection 和 B 非抵消 lower；真正 uniform actual projection/current matching 仍未证明。原 frozen .004、实际真实有限drive KL以及 critical指数均不以此页面冒充 PASS。无需购买额外物理数据来建立这些 identities；如未来获授权实际 movies，可用同一观测预算按上述预注册 sector tests 实证验证。
