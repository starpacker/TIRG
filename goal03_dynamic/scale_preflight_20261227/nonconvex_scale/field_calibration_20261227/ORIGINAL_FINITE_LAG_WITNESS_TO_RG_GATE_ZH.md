# 原固定帧距物理通道到跨尺度 KL：缺失的饱和度证书
2026-12-28。保持原连续稳态 H=0 的物理律、原三复模、相同五帧和噪声。不添实验、不修改 Gate D。这个界把正在付价的 R3 局部有号投影、完整 movie 的方向后验、RG 标度三件事区分开。

## 1. 精确的有限帧距见证分解
对任一真实相机，P/Q 为 forward/reverse 电影律，M=(P+Q)/2，s=(P−Q)/(P+Q) 为方向后验。倒序使 s 变号，M 不变。任何倒序奇、具有有限二矩的真实固定帧距见证 O 满足 E_M O=0，令 W=O/(E_M O²)^(1/2)；a=E_P W=E_M(sW)。则
  s=aW+e, E_M(eW)=0, E_M s²=a²+E_M e².
这里 e 是电影后验的正交 residual，不是 latent current 的 residual。由倒序恒等式及 z atanh(z)≥z²，
  I_C=2 E_M[s atanh s] ≥2 a².
见证解释 posterior L² 的比例是 a²/E_M s²；若已付 I_C^U，则下端 2a_L²/I_C^U。多个不独立见证须先正交投影（Gram），不能相加已分别报出的比率。

## 2. 一个不要求全场 action 小量的充分上界
原实际 full-path sign mixture 给 Z=atanh(s_latent) 和 s=E[tanh Z|Y]。设 c(Y)=E[|Z||Y]；已证 |atanh s|≤c，且 |atanh s|/|s|≤1+|atanh s|。故
  I_C ≤2 E_M[(1+c)s²]
      ≤2 ( |a| sqrt(E_M[(1+c)W²]) + sqrt(E_M[(1+c)e²]) )².
这是投影见证与尾部的联合费用，不将潜在路径全场绝对响应冒充可见信息。若在真实跨 R 家族上 E[(1+c)W²]≤C0 且 E[(1+c)e²]≤C1 a² 且常数与 R 无关，则
  2 a² ≤ I_C ≤ 2(sqrt C0+sqrt C1)² a².
这个充分条件确保标准化见证能代表真实 full movie KL 的标度，不需要 h→0 或 Gaussian dynamics。也可用多见证 span 的同一加权 residual。

## 3. 原 A 的隐藏三角与 B 同尺度见证
固定 h，原 A high leg c 的真 latent 中央差 m_h。定义 Q=X_e X_b，W_c=X_a barX_b²，M_p=Re E[W_c Q], G=E|Q|²，ell_h=Re E[conj Q m_h,c]，C=2 M_p ell_h/G。完整 real signed T_A=2Re E[W_c m_h,c]。R3 原条件证书 T_A∈[9.17269834e−6,1.51213720e−5]；实际 C 下端≥3.08832081457e−6（完整有号配对≥20.423549%）。C>T_A/2 即 C>|T_A−C|（因 T_A>0），这一目标是单个物理通道的**有号投影主导**，不是 KL 份额。当前严格 C_L 未超 T_U/2=7.5606859827e−6。

独立静态归一重叠 p_w=|M_p|/(||W_c||_2 ||Q||_2)，真实 B 旋转 high-leg 有号信号 ell_h/||Q||_2。由代数，
  |C|/||W_c||_2 =2 p_w |ell_h|/||Q||_2.
这是独立静态矩，不从 A/B KL 比值定义 p。原 detector noise 并非增强信息；实际观测标准化还需真实 W 与 Q 噪声矩、中央差方差及 B 全方向见证之间的统一上下端。若这些比率在同 kξ、时间尺度、SNR 下有与 R 无关的正有限界，且物理 p_w 的 leading RG amplitude 由独立能量型 matching 证明，若此通道主导且 §2 两相机后验残差都已付款，则 I_A/I_B 同阶 p_w²。只有再独立证明 p_w~ξ^{-(Δ_E−Δ_σ)} 才推出 θ_A−θ_B=2(Δ_E−Δ_σ)。不能仅凭 R3 单盒相除得该结论，也不能把数学 bare p 当 renormalized observable amplitude。

## 4. 当前可量化缺口
原协作者同物理 R3 条件上下界（μnat）：
 A [0.00289803,45.446646]，B [51.464739,141.382280]。各自证书下端/上端仅约 0.00006377 / 0.363996。A 的不确定性比 B 大得多；D5 中帧 c 区域有效 KL 下端 4.12197e−11 nat、C3 只有极小解析延拓。当前 targeted 7959 signed band 先攻 C_L>T_U/2，D3 还必须付 signed gated propagation，完整 movie 后验饱和度是独立要求。独立共轭场 R3 512 次开发积分仅降方差工程通过，与原 H=0 不混用。
这一页不是新 gate；它解释为什么不能将 20.42% 当 Gate D，和为何应避免无限追逐单个局部比例。原冻结 Gate D 还要求跨至少五个独立 ξ、独立 z/θ、检测成本和 UV 排除。无任何新物理数据或确认。
