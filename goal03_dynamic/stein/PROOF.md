# 用正定的二次协方差消去比较力的全部非常数项

固定原三维有限盒的连续主动稳态 $\mu$，$L=\Delta+B\cdot\nabla$，$B(X)=-(I+K)X-\Pi X^3/6+.02\Pi|\nabla X|^2$。这里构造一个仅供积分估计的高斯边缘演化。新构造可对所有所需矩使用同一耦合。物理噪声、驱动、帧距和相机不变。

## 一　双负散度与平方和

取 $\gamma=N(b e_0,Q^{-1})$，$b=.824,\ Q=K+mI,\ m=2.974$。$Z\sim\gamma,\ x=Z-b e_0$。记 $q_i=K_i+m$，$K_i=9|i|^2$，$i\in S=\{i:K_i\le81\}$。实场以共轭 Fourier 坐标写，实内积计正负两腿。$\delta_\gamma$ 按实坐标定义为 $Qx$ 内乘减散度。目标为
$$
 I+M(x)\succeq .29067 I,\qquad
 \delta_\gamma^2 M=-\delta_\gamma [B(Z)+Qx-R] ,\quad R=E_\gamma B(Z).
 \tag{1}
$$
第一项须对所有 x 成立。$R$ 只有均匀分量，数值小于 .00141911，但不能去掉。比较高斯漂移差的线性 Wick 系数 $e_1=m-1-(b^2+\operatorname{tr}Q^{-1})/2$。

对实试向量 p 定义
$$
 r_{ij}=\frac{2}{q_i^2+q_j^2},\quad c_{ij}=q_i r_{ij},\quad
 h_k=\sum_{i+j=k}c_{ij} p_i x_j,\qquad \ell_k=m/6+K_k/8.
$$
$h$ 保留双球的全部合成动量。取 $M=M_0+M_1+M_2$，$M_0=-e_1Q^{-1}$，其余矩阵由二次型极化。冒号只作用于显式 x，
$$
 \langle p,M_2 p\rangle=\sum_{k\ne0}\ell_k :|h_k|^2:
 +\ell_0\sum_{i,j\in S}r_{ij}|p_i|^2:|x_j|^2: .
$$
这里将零总动量的平方换成对角和。代入 $p=Qx$ 后，由 $(q_i c_{ij}+q_j c_{ji})/2=1$，未缩并四次式仍为
$$
 \sum_k\ell_k|(x^2)_k|^2=\tfrac16\langle Qx,x^3\rangle .
$$
等式用到 $\langle Kx,x^3\rangle=3\int x^2|\nabla x|^2$。对 x、p 的所有腿同时 Wick 排序就给双负散度，因为 $\delta_\gamma$ 是高斯升阶算子。这个改写留下逐对分配的正项，供主动驱动使用。

对球内 $i+j=k$，下式每个三腿和遍历 $(i,j,-k)$，重复也计数。取 [form.py](form.py) 中固定的有理壳参数 $H_a,w_a$，$w_a>0,H_0=bm/2$。取
$$
 d_{ij}=\left[.01\sum_a q_a\left(\sum_s K_s-2K_a\right)-\sum_a H_a\right]
 \frac{q_k/w_k}{\sum_a q_a^2/w_a},\qquad C_k=b/2-H_k/q_k,
$$
$$
 \langle p,M_1 p\rangle=\mathrm{Re}\sum_{i+j=k\in S}
 \overline p_k\, c_{ij} p_i x_j(C_k-d_{ij}).
$$
代入 $p=Qx$ 后按三腿轮换平均，$\sum q_k d_{ij}$ 抵去对应的 H，恰给原二次漂移取负后的升阶核。$M_0$ 给线性漂移对应的负升阶项。这样没有引入五次力。计算只信赖最终代入的有理参数，调参时曾按壳平均，复核全局正定性则分别检查最外壳的两种立方轨道。

将 $M_2$ 的 Wick 常数记为正对角阵 D。对 $\ell_k |h_k|^2$ 与 $C_k$ 项完成平方，另将 $d_{ij}$ 项逐对用 $\ell_0 r_{ij}$ 的平方完成，损失分别为
$$
 \frac{C_k^2}{4\ell_k}\quad(k\ne0),\qquad
 \frac1{4\ell_0}\sum_{i+j=k} q_i^2 r_{ij} d_{ij}^2 .
$$
加上 $D_{kk}+e_1/q_k$，逐模式上端 .709324084。程序穷举 7009 个有序三元组。[独立程序](../stein_cv/REVIEW.md)还逐类验证 599011 个有序四元组和符号，实正交方向的固定场测试另列为数值复核。

## 二　保持边缘的联合生成元

令 $A=(I+M)^{1/2},\ N=A-I$。考虑联合随机微分方程，以同一 123 维标准 Brownian 运动驱动
$$
 dX=B(X)\,dt+\sqrt2\,dW_t,\qquad
 dZ=(B(Z)-R)\,dt+\sqrt2 A(Z)\,dW_t .
$$
这里只需要存在性，未生成轨迹。式 (1) 等价于第二个边缘的稳态方程，因对任意紧支撑光滑 f 有
$$
 E_\gamma[(B-R)\cdot\nabla f+(I+M):\nabla^2 f]
 =E_\gamma[f(\delta_\gamma(B+Qx-R)+\delta_\gamma^2 M)]=0.
$$
也可沿[保持边缘的短时流](../../goal03r14/THEORY.md)直接构造共同弱耦合，避免假定形式稳态必然不失质量。用矩阵 A 代替原流中的 $I+N$，比较端平均漂移 $-\delta_\gamma(I+M)$。再沿向量场 $B-R+\delta_\gamma(I+M)$ 流动时间 $\tau$，由 (1) 其高斯散度为零，合计漂移即 $B-R$。两次辅助流都保持各自高斯边缘。具体地，局部存活域上由 Jacobian 恒等式，时刻 t 尚存活质量的像由原高斯支配。有限时间内沿存活路径的期望总路长至多为时间乘速度的一阶高斯矩，因而几乎处处不会在有限时间逃向无穷。反向相同，得保测性。A 有一致谱隙，各阶导数由微分 $A^2=I+M$ 的 Sylvester 方程和多项式增长归纳控制。二阶 Taylor 的积分余项在各有限范数下成立。用[共同耦合分离论证](../zero_static/PROOF.md)得到两边缘为 $\mu,\gamma$ 的同一耦合，对所有所需多项式的联合生成元期望为零。可再平均立方群。

这也是联合随机方程的一个平稳耦合存在的直接途径。为看清联合方程的构造，取辅助保测步骤的比较边缘转移核迭代，初值为 $\gamma$。单步增量在 $L^p$ 为 $O(\sqrt\tau)$，条件均值在 $L^p$ 为 $O(\tau)$。按鞅差与可预测部分分开，四阶矩给网格时段长 l 的增量四矩为 $O(l^2)$，线性插值同样成立。故有连续路径子列极限。对紧支撑光滑函数的条件 Taylor 在 $L^1$ 累计余项为 $o(1)$，极限解对应鞅问题。局部 Lipschitz 和二次 Lyapunov 函数排除爆炸，因为扩散迹至多二次且原三次力提供负四次项，故比较边缘从 $\gamma$ 出发保持 $\gamma$。同步联合过程是 Feller 的，从任意耦合出发两边缘固定，因此时间平均紧，弱极限给联合不变律。后文只用上段的静态恒等式。

令 $W=X-Z,s=\|W\|,T=\langle W,KW\rangle$。与[旧位移](../zero_static/PROOF.md)相比，$\mathscr L(s^p/p)$ 中的力误差只剩常数 R，代价变为 $\|N\|_{\rm HS}^2$ 和 $(p-2)\|NW\|^2/s^2$。[完整耗散证明](../stein_diss/PROOF.md)在比较高斯梯度尾上积分，给 [transfer.json](transfer.json) 的 7 阶径向与梯度矩。这里只需知道两个噪声范数的高斯上端。**新旧耦合的位移成本不能在同一混合矩中逐项取小。**

## 三　矩阵噪声

记 $g_i=\sqrt{q_i}x_i$。用 $F_j$ 表示 M 的第 j 阶有序对称 Wick 核，按照白化 g 展开。对矩阵位置 $(a,b)$，高斯腿总动量为 $a-b$。线性核按 $(a,b)$ 和 $(b,a)$ 取对称平均。二次核以腿 $(i,-j)$ 遍历 $i-j=a-b$，由 $h_{b+i}$ 与 $h_{b-j}$ 两项的极化平均及 $a=b$ 时的对角项得到。[程序](noise.py)将每个实系数向零取整至 $10^{-9}$。三个阶分别有 123、7009、599011 个有序槽，误差核 HS 范至多为对应槽数开方乘网格单位。以下先估取整矩阵 $\widetilde M$，最后用三角不等式加回误差。

若 Hilbert 空间值 Wick 多项式各阶有序核的 HS 范为 $a_j$，其偶阶 p 范矩上端为
$E(\sum_j a_j{\rm He}_j(G))^p$，G 为实标准正态。展开内积和 Wick 配对图后，相邻两个顶点间的共享边一次收缩，HS 次乘性逐图给出对应一维系数的乘积。对非负标量多项式的整数次幂可直接用相同证明，不要求幂为偶数。对 $\|\widetilde M\|_{\rm HS}^2$，每个总动量块先做整数 Gram 矩阵再按缩并腿数归类。对称化后，若某个无序标签的总系数为 c、重数 $m_i$，它对 d 阶有序核平方的贡献为 $c^2\prod_i m_i!/d!$。矩阵整数乘积均小于 $123\cdot10^{16}$，其余无界整数。全部 26733 个非零标签由[热算子复核](../stein_noise_review/REVIEW.md)独立重建。

对算子范，取 $\|\widetilde M\|_{\rm op}^2\le\|\widetilde M^2\|_{\rm HS}$。令 $z_{jb}$ 为 $F_j$ 在固定矩阵列 b 的全部平方和，$u_{jl}^2=\sum_b z_{jb}z_{lb}$。不缩并高斯腿时自由指标决定内部列，故核 HS 范至多 $u_{jl}$。定义矩阵 $X_h$，行 $(a,i)$ 及列 $(b,j)$ 满足 $a-i=b-j=h$，元素为 $F_2(a,b;i,-j)$。$v_h(b)=F_1(h,b;h-b)$，h 不在球内时为零。单缩并由 $X_h v_h$ 和 $X_h X_h^\top$ 给出。于是各阶核 HS 范的上端依次为
$$
 \|z_0+z_1+2z_2\|_2,\quad
 2u_{01}+4\sqrt{\sum_h\|X_hv_h\|^2},\quad
 2u_{02}+u_{11}+4\sqrt{\sum_h\|X_hX_h^\top\|_{\rm HS}^2},
 \quad 2u_{12},\quad u_{22}.
$$
[square.py](square.py) 以四的倍数 p 取 $p/2$ 矩，并给其他偶数 p 作对数凸插值。所有根均以整数幂核验。

## 四　按谱符号控制平方根

每一特征值满足 $|N_\lambda|=|\lambda|/(1+\sqrt{1+\lambda})\le|\lambda|/1.539$。这是[第一种上包](noise.json)。对 M 正谱，用 $\sqrt{1+t}-1$。其 p 次幂作为 $t^p$ 的函数为凹函数，故若 M 的算子 p 范上端为 m，正谱对应上端为 $\sqrt{1+m}-1$。

对负谱，写 $M\succeq M_1-D$，$D\succeq0$ 为前述 Wick 常数，$\|D\|_{\rm op}\le.034$。按极小极大原理比较有序特征值。令 $V_1=E M_1^2$，$s_*=\|V_1\|_{\rm op}$，$t_*=\mathrm{tr}(V_1^2)$。对 $k\ge2$，
$$
 E\mathrm{tr}(M_1^{2k})\le(2k-1)!!\,s_*^{k-2}t_* .
$$
写 $M_1=\sum g_i A_i$（实正交坐标）。高斯分部后每项为 $E\,\mathrm{tr}(A_i M_1^j A_i M_1^{2k-2-j})$，在 $M_1$ 本征基下用加权算术几何平均，和至多为 $(2k-1)E\mathrm{tr}(V_1 M_1^{2k-2})$。在 $k=2$ 得 $3t_*$，之后用谱上端递推。程序将正负两侧 p 次幂相加。

HS 范另由 $M=2N+N^2$ 得
$$
 \|N\|_{\rm HS}\le\tfrac12\|M\|_{\rm HS}
 +\frac{(\|M_1\|_{S_4}+\|D\|_{S_4})^2}{2(1.539)^2},
$$
其中 $S_4$ 表示奇异值四范，只对负谱需要余项。利用
$\|M_1\|_{S_4}^{2p}\le123^{p/2-1}\mathrm{tr}(M_1^{2p})$，[signed.py](signed.py) 计算上端。[独立重算](../stein_square_review/audit.py)复核了 39 组轨道、全部阶次和三个迹常数。比较矩阵可取整用于计算高斯范数，但谱正定性只用于未取整的 M。
