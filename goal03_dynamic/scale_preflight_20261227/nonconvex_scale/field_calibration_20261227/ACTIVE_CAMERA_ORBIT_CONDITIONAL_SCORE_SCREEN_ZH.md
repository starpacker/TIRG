# 真实相机平移轨道的条件隐藏 score 精确消去与六维 Fisher 分解

衔接 fae1624 尚未关闭的真实 gauge current×conditional hidden-density-score。不能仅凭总动量筛选它，因为两个隐藏波数可合成零总动量。这里利用**实际 cut 低模 x 与隐藏 z 对共同平移的协变性**，而不是仅使用空间平均。证明真实 low-cut score 沿二维平移轨道可直接用 Gaussian camera score 估计，隐藏 stationary score 与 full-state arm score 的相应分量精确合并；在静态低模 b²/D 点位最终得到严格一致界的条件下，正则化轨道方向给出负幂 L² 配对。未采集任何新物理数据。

## 1. 实际 cut 的平移恒等式

冻结两台相机均为三组复 Fourier 模式（六个实坐标），整数波向量 q_a 在 xy 平面，物理波数为 3q_a/κ (κ=R/3)。采用无量纲 box angle θ∈T²；分别记 X=(x,z) 上的李代数生成元 Ω_Lj,Ω_Hj。实际驻态ρ与真实 L_±均平移协变，条件隐藏密度 k(z|x) 满足
\[
k(U_H(\theta)z\mid U_L(\theta)x)=k(z|x).
\]
因 U 保体积，微分：
\[
(\Omega_{Lj}x)\cdot t(x,z)=-(\Omega_{Hj}z)\cdot\nabla_z\log k(z|x),\qquad t=\nabla_x\log k.
\]
对实际 full-state arm likelihood f_ε(y|x,z)，沿隐藏 z 积分分部（Ω_Hz 无散度）给
\[
(\Omega_{Lj}x)\cdot E[t|x,y,\epsilon]
=E[(\Omega_{Hj}z)\cdot\nabla_z\log f_\epsilon|x,y,\epsilon].
\]
这是 exact，conditional density t 的对应轨道方向与隐藏 full-state arm score 正好相等。与低模 full-state score \ell_L=\nabla_x\log f_ε 相加：
\[
(\Omega_{Lj}x)\cdot s_\epsilon
=E[(\Omega_j X)\cdot\nabla_X\log f_\epsilon|x,y,\epsilon],
\quad s_\epsilon=\nabla_x\log\bar f_\epsilon.
\]

冻结相机白化增益与模式相位旋转交换，每一真实 noisy frame Y_l=Z_l+G_l，G_l 独立标准 Gaussian。旋转真实输入会旋转整个潜在 signal movie，所以上式右端可直接对 Gaussian observation kernel 微分，得到
\[
\boxed{\Theta_{\epsilon,j}:=(\Omega_{Lj}x)\cdot s_\epsilon
=E[\sum_l(\Omega_{Yj}Z_l)\cdot G_l\mid x,Y,\epsilon].}
\]
这也可直接由 \bar f_\epsilon(Y|U_Lx)=\bar f_\epsilon(U_Y^{-1}Y|x) 证明，故不依赖求解 hidden gradient 或 stationary Hessian。真实 balanced arm 的 even/odd projections 每一项仍成立：\Theta_e 或 \Theta_o 仅需在 conditional expectation 中乘 1 或 Sgn。噪声旋转补偿只是积分恒等式，不添加真实观测。

因 matched SNR 给实际白化 signal 二阶矩一致有界，固定五帧下
\[
E_{\pi m}|\Theta_{\epsilon/e/o}|²
\le E|\sum_l \Omega_Y Z_l\cdot G_l|²\le C.
\]
任意固定 p≥2，条件 Gaussian 矩与 Jensen：
\[
\|\Theta\|_p\le C_p(\sum_l\|\Omega_Y Z_l\|_p²)^{1/2}.
\]
即使不假设白化高阶矩一致，实际物理固定阶场矩有界，冻结 C_wh=O(κ^1/2)，所以 \|\Theta\|_p=O(κ^1/2) 足够用于下面的负幂。若将来严格证明白化高阶矩一致，\Theta 的所有固定 p 可直接 O(1)。

## 2. 真实 12D gauge 的正则化轨道分项

记 W 为低模白化矩阵，ξ=W x，白化 covector s_ξ=W^{-T}s_x，白化 gauge drift A'_ξ=W A'_x。物理 dot product 不变。T(ξ)=[Ω_L1 ξ,Ω_L2 ξ] 为真实 6×2 平移轨道切向矩阵。T^T s_ξ=\Theta。任意 η>0，定义收缩矩阵

\[
P_\eta=T(T^TT+\eta I)^{-1}T^T,\qquad
\|T(T^TT+\eta I)^{-1}\|_{op}\le(2\sqrt\eta)^{-1}.
\]
在真正的辅助 cut 左右独立 arm 联合测度 ν=π(x)m_Lm_R 中，以下界逐点成立，无需矩阵方向与读数独立：

\[
|(P_\eta A'_{\xi,L})\cdot s_{\xi,R}|
\le \frac{\|A'_{\xi,L}\|\,|\Theta_R|}{2\sqrt\eta}.
\]
这覆盖协作方 Eq.8/13 的 actual gauge 四项中每个正则化轨道分量，依赖变量均为真实 x、真实两 arm 后验。不把 conditional second moments 当独立常数：Holder 在真实 joint ν 上应用，其边缘正是各 arm 物理 law。

若独立静态判据最终严格得到每个低方向 E b_i²=O(D)（当前**未验证**），已有 E v_i²=O(D)；固定阶 v_i 未归一化矩 O(1)、D\ell_i 矩 O(√D)。因此
\[
\|A'_\xi\|_2=O(κ^{-1}),\quad
\|A'_\xi\|_{20}=O(κ^{1/2}),\quad
\|\Theta\|_2=O(1),\quad
\|\Theta\|_{20}=O(κ^{1/2}).
\]
特别是在 ν 下，正则化轨道配对 L¹≤C κ⁻¹ η⁻1/2。L² 可仍只使用 static current 二阶假设与已证明的未归一化固定高阶矩：
\[
\|A'_\xi\|_{5/2}\le\|A'_\xi\|_2^{7/9}\|A'_\xi\|_{20}^{2/9}=O(κ^{-2/3}),
\]
\[
\|\Theta\|_{10}\le\|\Theta\|_2^{1/9}\|\Theta\|_{20}^{8/9}=O(κ^{4/9}).
\]
因为 1/(5/2)+1/10=1/2，
\[
\boxed{\|(P_\eta A'_{\xi,L})\cdot s_{\xi,R}\|_{L²(\nu)}
\le Cκ^{-2/9}\eta^{-1/2}.}
\]
选择 η=κ^-2/9，得到 **O(κ^-1/9)** 的真实正则化轨道配对界（条件于 static low drift criterion）。此处包括原先未控制的 current×conditional hidden score **与 current×full arm score 合并后的轨道分量**，不再需要分别估计 t 和 ℓ。若只考虑 gauge 的 D\ell 项，不需要静态漂移假设，其白化每个固定 p 均 O(κ^-1)，因而选同一 η 也有严格衰减。

必须保留不在 P_η 内的残差。若把 η→0，则 x 轨道秩退化的稀有区域需要实际 small-ball 证据；正则化不能被冒充为整个二维轨道已经控制。以上是每个真实 cut 的归一化/瞬时 paired norm；协作方 Eq.13 的时间积分、signed odd cancellation 和 overlap 仍需定价，**不直接得 θ>0**。

## 3. 原 A/B 结构：未覆盖方向从六维降到四维的明确几何

将每对实白化模式 ξ_a=(r_a cosθ_a,r_a sinθ_a)，则
\[
T^T T=\sum_{a=1}^3 r_a² q_a q_a^T,\qquad
\lambda_{\min}\ge c\,\min(r_1²,r_2²)
\]
因为 A/B 共同的 q1=(1,0), q2=(-1,-1) 独立，c=(3−√5)/2。真实 nondegenerate 轨道为二维。其余角方向的切向向量为 n_a/r_a（正交于 r_a q_a），n 是 primitive integer closure：
- A，q3=(1,2)：n=(1,2,1)，ψ_A=θ1+2θ2+θ3，最小相位闭合 degree4。
- B，q3=(2,1)：n=(-1,1,1)，ψ_B=−θ1+θ2+θ3，最小相位闭合 degree3。

故**在非退化 cut，尚待真正控制的不是任意六维 hidden conditional score，而是三个径向方向与一个唯一相对闭合相位**；当有零半径需使用正则化或 actual 小球证据。纯径向联合 circulation 不能由单模式一维边缘的零流推出。相位 degree 差不是独立 θ 证明。

直接 A/B real geometry 的 200 个确定性条件 Gaussian / orbit 代数测试：实际 covariance 跨帧相关、相位旋转协变，posterior Gaussian angular score 与解析条件 score 最大误差 1.11e−15；正则化矩阵 Holder 点态界无正违例；真实 closure 方向正交误差5.55e−16。另附原始解析核验。不是真实新轨迹。

## 4. 下一条对剩余 radial/relative-phase 的条件信息接口

对 normalization \tilde t=√D t_e，E[\tilde t|x]=0，固定 p>2 矩有界。真实 arm conditional mutual information I_cond=I(Z_hidden;Y|x)。截断 |\tilde t|≤M，Pinsker 对每个 (x,Y) 条件分布和原 k(z|x) 比较，Jensen 支付尾部，得到
\[
\|E[\tilde t|x,Y]\|² \le C(M² I_{\rm cond}+M^{2-p}E|\tilde t|^p).
\]
最优 M 给 O(I_cond^{1−2/p})。可以在更细分层 hidden Z_H 给定 (x,Z_L) 时同样使用。对任意合法 actual latent path coupling starting (x,z),(x,z') 从真实独立 k(z|x)，Gaussian mixture KL convexity：
\[
I(Z;Y|x)\le E_{x,z,z'}D(P(Y|x,z)\|P(Y|x,z'))
\le \tfrac12 E\sum_j\|C_{wh}(X_j-X_j')\|².
\]
这是真实 hidden-to-camera **方向敏感的路径差上界**，无需 full density 尾部。下一步针对 remaining radial/closure 选择合法真实 coupled dynamics，并证明谱抑制；不能假设 active reverse 或跨尺度高模具有尚未证明的 contraction。静态 R3–R5 诊断仍待用户明确批准，不启动、不更改参数、不看 R6。Gate D 未通过。
