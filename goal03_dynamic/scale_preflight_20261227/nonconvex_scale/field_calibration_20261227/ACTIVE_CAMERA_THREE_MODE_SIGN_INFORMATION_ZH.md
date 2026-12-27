# 固定驱动 A/B 的三模 sign-interaction 信息：精确 KL 链式分解和有界中性协方差判据

延续 A 的全阶 sign-mixture 公式 c5f51986、原 phase closure 分析。本次给出一个**真正可比较的物理检测组织**：已知 drive-sign 和隐藏 drive-sign 的时间箭头差恰等于 sign posterior divergence。该贡献对 A 及 A/B 所有双模子相机严格为零，对 B 只可能由三模闭合产生。该结果不是新物理弱驱动或临界指数验收。

## 1. A/B 的子相机几何及精确 sign 对称性

任意两个不同的原 frozen camera 代表 k_i,k_j 在 xy 平面线性独立（A/B 各三对皆成立）。存在物理连续平移使两相位同时移 π（解两个实线性方程，取 modulo 2π）；与全局场符号反转组合，逐点固定这两个模式在任意时刻的实际 camera signal。真实 ±g 对照下 H 若存在同时翻号，其余物理参数不变。故**所有单模和双模的任意长电影**满足 p_+=p_-、q_+=q_-，无需小 g 或小噪声。

A 三个模式的实际闭合向量 (1,2,1) 系数和为4偶数，也有同一平移翻转全部三个；B 为(-1,1,1)，系数和为1奇数，不存在同时翻转全部三个的平移。此前实际相机 phase quotient R（每个模式的共同相位剔除、保留所有内在时序 shape）+闭合相位 χ 的分拆中，global sign 在 R 上恒等，在 χ_A 上为恒等、在 χ_B 上移 π。因此 B 的 drive-sign 差只可能通过三模闭合 χ 和它与 shape 的耦合出现；独立旋转每模的 phase twirl 保留任意一/二模边缘，却严格移除这项 sign 信息。

另外，A/B 三个单模边缘相同（真实立方格各对应 wavevector orbit）。共享 pair (1,2) 完全相同，pair (2,3) 由交换 x,y 精确映射相同（同 shell 冻结噪声）；pair (1,3) 的角度不同。因此三模 KL 总差可以拆成 pair13 的差加真正三模 inclusion-exclusion 项的差；后者未必非负，不可把总差都默认给闭合。下面的 sign 信息则严格只属于三模。

## 2. 真正 sign posterior 的 KL 增益

令物理对照 S∈{+,-} equiprobable，P(S,Y)=.5 p_S(Y) 为真实 forward movie joint，Q(S,Y)=.5 q_S(Y) 为真实 reverse movie joint。符号 S 是证明中的对照标签，不是在真实实验新增观测或新轨迹。q_S 是各自真实 p_S 的时间倒放，不是对面驱动。

因为 global sign 是 observation 上的可逆变换，I_+=D(p_+||q_+)=D(p_-||q_-)=I_−。精确链式法则：
  I_+ = D(P||Q)
      = D(p_m||q_m) + E_{p_m} D(P(S|Y)||Q(S|Y)),  p_m=(p_++p_-)/2.
定义 sign 增益 J_sign=第二项非负。于是
- A 全三模及任意双模：P(S|Y)=Q(S|Y)=Uniform，J_sign=0 精确，不随 g、h、n 变。
- B 三模：J_sign 可能为正；只在闭合 φ dependence 中产生。Phase twirl 后 S 在给定 direction 下均不可见，J_sign=0。故 B 的该增益是在真实已知 drive 下的三模 odd-sign time-arrow contribution。
- I_B−I_A=(I_even,B−I_even,A)+J_sign,B。I_even 表示 driven sign mix 的真实 forward/reverse KL；不能假设前两个相等，也不能从 J_sign,B>0 单独推出 I_B>I_A。

如果 J_sign,B 的正下界与 I_even,B−I_even,A 的负偏差有可定价差，则给出新的有限尺度排序判据；若 J_sign,B 和 I_even,A/B 各自具有经独立认证的尺度律，则可识别 A/B 指数关系。未执行该跨尺度箭头实验。

## 3. 有界后验 D×S 的中性协方差判据（直接检测）

令 D∈{+,-} 为时间方向，D,S 独立 equiprobable，Y 的 mixture law 为实际四种路径的平均。定义 bounded posterior
  m_D=E[D|Y], m_S=E[S|Y], m_DS=E[DS|Y],
  c(Y)=m_DS−m_D m_S.
条件 joint law
  Pr(D=d,S=s|Y)=(1+d m_D+s m_S+ds m_DS)/4。
product posterior 与之仅差 (ds/4)c(Y)。因此
  TV(p_{DS|Y},p_{D|Y}p_{S|Y})=|c(Y)|/2.
Pinsker 和 chi² upper 得
  .5 E c² ≤ I(D;S|Y) ≤ E[c²/((1−m_D²)(1−m_S²))]
（m_D 或 m_S=±1 边界用极限；上界分母必须保留，低阶矩不能自动控制尾）。
由链式法则
  I(D;Y|S)−I(D;Y)=I(D;S|Y).
这可以看作 known-sign detector 与 sign-hidden detector 的 JS 增益，与上面的 KL 增益不同但都非负。它提供一个**bounded 真正中性条件协方差**可测指标，c 有界；相比无界 latent path score，不必用极端密度尾才能定义此指标。A 及任意≤2模观察 m_S=m_DS=c=0 精确。B 上 c 是反射偶、sign/global closure-π 变换下奇、时间倒放下奇的三模 interaction；既可与真实 conditional Fisher 方向配对，也可使用实际 bounded movie test 的前述熵耗散时间谱界。

例如固定 bounded B closure witness W(Y)，E[W c]=E[W DS]−E[W m_D m_S]；对 ||W||∞≤1，第二项≤sqrt(E m_D² E m_S²)，故若前项独立盲验非零且超过该混合偏差，就有显式 c² 下界。不能将 W 与 DS 相关直接冒充 conditional covariance（乘积项必须扣除）。本式不新增样本、也不从弱响应系数直接宣布 fixed-drive sign 增益数值。

## 4. 与 θ 和整体判据的区别

该分解给 B 的 odd drive / triple closure 一个非微扰 information quantity，恰好与 A 的偶 sign mixture 关系相配。还需证明 c² 或 J_sign 的实际物理尺度指数，以及共同 even contribution 的增长上界；普通动态 z 必须独立测。不能只因为 A 的 J_sign 精确为零就断言 A 总时箭头消失或与 B 不同指数。附合成四点符号/倒序对合核验 JSON，链式 KL 误差 2.22e−16、条件 MI 在 covariance 双侧以内；非真实 TIRG 数值。Gate D/确认/Phase04 未开启，无新物理轨迹。
