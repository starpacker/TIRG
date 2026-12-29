# 原五帧的闭合相位只需支付一个条件二元符号

固定物理驱动的一个真实稳态臂，零外场，原仪器 $h_{\rm fr}=.004$，连续扩散。下文的反射、插值和条件化全部是同一个分布上的数学运算，不向相机添加观测。接续 Agent3 的 kl/tail.md、scale/bridge.md 和协作目录 tirg_actual_orbit_closure_harmonic、tirg_actual_orbit_phase_current_increment。

本节给三条结论。

1. 对每个原始三腿相机，只要**无闭合约束**的独立相位配准尾已支付，完整 KL 与方向后验二矩能否同幂，只差一个闭合符号的条件对数几率尾。这个条件在上述前提下既必要又充分。只用原有噪声五帧。原来的静态闭合相角乘振幅费用可能很大，这里完全去掉了它。
2. 对中帧锚，这一符号的费用等价于**同一正向物理臂、给定同一中帧**时，剩余读数与其镜像输入引出的条件预测差能量。两套预测都用原五帧。配准尾则可用同一真实读片后的径向运动和加权角流增量估计，不需要分带、角度解绕、跨零尾或额外控制极端振幅。
3. [物理时间版本](history.md) 用真实低历史的漂移回归直接给出另一条充分上界，漂移能量不带相机白化增益。只在剩余配准上使用原仪器精度。

## 1. 一个保持体积的对合

写 $Y=X+N$ 为整片实白化读数，$N$ 是 30 维标准高斯，$X$ 是无噪信号。复记号中每条腿两实分量等噪声。$R$ 为时间反序，$K$ 为逐复腿共轭。读数密度为 $p$，$q(y)=p(Ry)=p(KRy)$。这里用到原空间反演对称性，并不把空间反演当作时间反序。空间平移的相位像为
$$
 \mathcal G=\{\alpha\in(\mathbb R/2\pi)^3:\ n\cdot\alpha=0\bmod 2\pi\},\qquad
 n_A=(1,-2,1),\quad n_B=(1,1,-1)
$$
（$a,b,c$ 与 $e,b,c$ 的次序）。共同两腿的相位像是整个二维环面。$p$ 在 $\mathcal G$ 下不变。

以下有两种可选相位，均按腿 $k$ 定义。记 $m=2$，
$$
 u_k^{\rm mid}(y)=\frac{y_{k,m}^2}{|y_{k,m}|^2},\qquad
 u_k^{\rm opt}(y)=
 \frac{\sum_{j=0}^4 y_{k,j}y_{k,4-j}}
      {|\sum_{j=0}^4 y_{k,j}y_{k,4-j}|}.
$$
分母为零发生在 Lebesgue 零测集。选任一版本，令
$$
 (\mathcal C y)_{k,j}=\overline{u_k(y)}y_{k,j},\qquad
 D(y)=|\mathcal C y-KRy|.
$$
最优化版本的 $D^2$ 正好是 $j=4$ 共轭反射的逐腿独立最小平方距离。中帧锚版本稍松。两者的 $\mathcal C$ 都是**对合且保持 Lebesgue 测度**。事实上，每条腿的时间形状按中帧相位 $\theta_k$ 去相后固定，$u_k=e^{2i\theta_k}u_k^{\rm shape}$，故对 $\theta_k$ 的作用是反射加固定平移。在每个形状纤维上保 Haar，极坐标径向 Jacobian 不变。$\mathcal C$ 还把 $\mathcal G$ 轨道映到轨道，且 $\mathcal C(\alpha y)=\alpha^{-1}\mathcal C y$。

给定去相形状，仅有一个平移不变量相位 $\psi=n\cdot\theta$。$\mathcal C$ 将其反射为
$\psi'=-\psi-\arg\prod (u_k^{\rm shape})^{n_k}$。
给定形状及无序对 $\{\psi,\psi'\}$，令 $\pi(y)$ 表示当前分支在这两个候选中的后验概率。连续高斯读出保证固定点可略去。把对合前后的积分换元即得
$$
 \pi(y)=\frac{p(y)}{p(y)+p(\mathcal C y)},\qquad
 A(y)=\log\frac{\pi(y)}{1-\pi(y)} .
$$
这是闭合相位的一个二元分支。中帧锚时即 $\operatorname{sgn}\sin\psi$，条件信息包括 $\cos\psi$ 和所有去相形状。共同两腿无需该符号，$A=0$。尤其不能把大场的任意非零 $\psi$ 当作大费用。若两个分支等概率，整项严格为零。

## 2. 稀有尾的双向估计

用原记号 $L=\log(p/q)$，$w=\tanh(L/2)$，$H=E_p w^2$，$I=D(p\Vert q)$。$0<r\le1$ 表示稀有质量，与物理帧距无关。
$$
 T_r(U)=\sup_{0\le a\le1,\ E_pa=r}E_p[aU],\quad
 M=E|X|^2,\qquad B_r=\log(1/r)+\frac d2\log\frac{e(M+d)}{dr}.
$$
对非负变量定义 $[V]_r=\sqrt{T_r(V^2)}$，这是加权二范的上确界，满足三角不等式。设
$S(y)=-\log(p(y)/(2\pi)^{-d/2})$，则 $T_r(S)\le r B_r$。证明在 $ap/r$ 下，$-\log p$ 的期望至多该倾斜律的微分熵加 $\log(1/r)$，再用二矩上界 $(M+d)/r$。

关键是 $\sqrt S$ 的 Lipschitz 常数至多 $1/\sqrt2$。因为
$S(y)=\inf_\eta\{D(\eta\Vert P_X)+E_\eta|y-X|^2/2\}$
由指数倾斜立即得到，逐候选开根后用二范三角。于是
$$
 \left|\sqrt{T_r(L_+)}-\sqrt{T_r(A_+)}\right|
 \le \sqrt{T_r(D^2)/2}+2\sqrt{r B_r}.                           \tag{1}
$$
这里用 $L=S(KRy)-S(y)$，$A=S(\mathcal C y)-S(y)$，并用
$|\sqrt{(v-u)_+}-\sqrt v|\le\sqrt u$。
权重可依整片读数变化，未将有噪读数选出的相位错误地当作无噪路径的保边际耦合。

对任意 $r$，
$$
 T_r(L_+)\le I+r/e,\qquad I\le 2H+T_H(L_+).
$$
第一式来自 $I=E_p[1_{L>0}(1-e^{-L})L]$。第二式来自反序配对后
$0\le I-E_p[w^2L]\le2H$。因此 $H>0$ 时
$$
 \boxed{\left|\sqrt I-\sqrt{T_H(A_+)}\right|
 \le \sqrt{2H}+\sqrt{T_H(D^2)/2}+2\sqrt{H B_H}.}               \tag{2}
$$
若 $H=0$，直接有 $I=0$。设独立尺度 $s\to\infty$，$M\le s^{O(1)}$，目标 $r\in[s^{-O(1)},1]$，$T_r(D^2)\le r s^{o(1)}$。则
$$
 I\le r s^{o(1)}
 \quad\Longleftrightarrow\quad
 H\le r s^{o(1)}\quad\text{且}\quad T_r(A_+)\le r s^{o(1)} .    \tag{3}
$$
用到 $I\ge2H$ 及 $T_H(U)\le\max(1,H/r)T_r(U)$。若 $T_H(A_+)$ 支配 (2) 右侧平方，则 $I/T_H(A_+)\to1$。式 (3) 只需高分位的符号饱和代价，并不要求对所有分支取统一概率下界。

最优化版本的 $D$ 是两个向量在逐腿相位商空间的距离，故 $|D(y)-D(x)|\le 2|y-x|$。由高斯尾，最优化版本在有噪与无噪读数上的稀有二范只差 $O_d(\sqrt{r\log(e/r)})$。中帧锚在小振幅处没有该全局 Lipschitz 性，下一节直接在真实有噪数据上处理。


## 3. 中帧锚的闭合符号恰由一条镜像预测差支付

后文固定 $u=u^{\rm mid}$。先给定原相机的中帧 $y_m$，其余四帧记作 $y_{\rm out}$。令
$Jz=u\bar z$，$J$ 对各帧相同。$J$ 对给定的中帧是常正交对合，$Jy_m=y_m$。由空间反演对称，
$$
 A(y)=\log\frac{p(y_{\rm out}\mid y_m)}
                 {p(Jy_{\rm out}\mid y_m)} .
$$
两项均来自**同一驱动、同一播放、同一中帧**。即便瞬时闭合相位强锁定，只要这两套时序预测相同，也不支付它的静态锁定费用。

用读出强度 $\lambda\in[0,1]$ 表示原检测器的充分统计量。设 $V=X_{\rm out}$，在给定中帧之后取
$$
 U_\lambda=\lambda V+B_\lambda,\quad
 m_\lambda(y_m,b)=
 \frac{E[V e^{b\cdot V-\lambda |V|^2/2}\mid y_m]}
 {E[e^{b\cdot V-\lambda |V|^2/2}\mid y_m]} .
$$
$B$ 为四帧读出维数的独立标准布朗运动。$U_1$ 恰为 $Y_{\rm out}$，给定它时其余 $\lambda$ 只是一条独立布朗桥。故下述对象可用原读数与数学桥变量计算，无额外采样精度。记
$$
 \Delta_\lambda=m_\lambda(y_m,U_\lambda)-J m_\lambda(y_m,J U_\lambda),
 \qquad K_{\rm cl}=\tfrac12\int_0^1|\Delta_\lambda|^2d\lambda .
$$
记 $\mathcal B$ 为正向读出创新布朗运动，则
$$
 A=K_{\rm cl}+\int_0^1\Delta_\lambda\cdot d\mathcal B_\lambda .
$$
证明：给定 $V$，相对于无漂移读出的路径似然为 $\exp(b\cdot V-\lambda |V|^2/2)$，其中 $b=U_\lambda$。两臂的边际似然分别取给定 $y_m$ 的均值和把 $b$ 替换成 $Jb$ 后的均值。二者对数的梯度分别为上式两项，且似然满足反向热方程。在真读出路径上应用 Itô 公式，漂移 $m_\lambda(y_m,U_\lambda)$ 的贡献与两个平方范数合并成 $|\Delta_\lambda|^2/2$。固定盒有各阶矩，亦可先局部化再用两套正的终端似然给出等价路径律。

任意 $0<\epsilon<1$，非负指数局部鞅给
$\Pr(|A-K_{\rm cl}|>\epsilon K_{\rm cl}+t)\le2e^{-\epsilon t}$。
积分稀有尾后
$$
 \boxed{\left|T_r(A_+)-T_r(K_{\rm cl})\right|
 \le\epsilon T_r(K_{\rm cl})+\frac r\epsilon(1+\log(2/r)).}     \tag{4}
$$
$T_r$ 取在包含独立数学桥的联合律上，作用于端点变量时数值不变。故在中帧配准费用满足 (3) 的前提下，$K_{\rm cl}$ 可以双向替代闭合对数几率。

**只对原五帧作确定性积分也完全等价。** 令 $D_\lambda(b)=m_\lambda(y_m,b)-Jm_\lambda(y_m,Jb)$，取端点函数
$$
 \overline K_{\rm cl}(y)=\tfrac12\int_0^1
 E_{g\sim N(0,I)}|D_\lambda(\lambda y_{\rm out}
                    +\sqrt{\lambda(1-\lambda)}g)|^2\,d\lambda .
$$
这就是 $E[K_{\rm cl}\mid Y=y]$。两侧指数界
$E e^{\pm\epsilon(A-K_{\rm cl})-\epsilon^2 K_{\rm cl}}\le1$
在条件 Jensen 后依然成立，只需把 $K_{\rm cl}$ 全部替换成 $\overline K_{\rm cl}$。因此式 (4) 的双向结论原封不动适用于这个只依赖原读数的量。条件 Jensen 先对固定 $Y$ 使用，有限盒中 $K_{\rm cl}$ 有条件有限均值。具体地，给定 $y_m$ 后两套指数倾斜都具有有界二阶指数矩输入（固定盒四次尾）。在 $0\le\lambda\le1$，对数分配函数沿 $b$ 的梯度在每个固定 $y_m$ 下至多按 $1+|b|$ 增长，由二次上界、Jensen 线性下界和凸性取长 $1+|b|$ 的割线即得。布朗桥给出所需条件矩。

此处**从未要求原相位速度或静态闭合角本身小**。

一个严格测试情形为任意随机静止三腿场，五帧信号完全相同且满足原空间对称。$I=0$。不论其振幅及闭合相位如何，对每腿
$|Y_t-u\bar Y_{4-t}|\le |N_t-N_m|+|N_{4-t}-N_m|$。
只要 $M$ 多项式增长，(1)、(4) 便给出 $T_r(K_{\rm cl})=O(r B_r)$，即使固定选择共轭分支时的静态闭合罚可达幂次。这是检验公式的例子，没有把静止律作为实际临界律。

## 4. 中帧配准的真实后验角流

采用 Agent3 scale/bridge.md 的正向物理桥 $Q_y$，时刻边际 $\sigma_t$、正向及逆向消息梯度 $u_t^{+},a_t$，全态真实稳态概率流速 $v=b-\nabla\log\rho$。记白化腿映射为 $D_k$。时间从 $0$ 到 $4h_{\rm fr}$，下文 $m_*=2h_{\rm fr}$。定义
$$
 z_k(t)=E_{Q_y}D_k X^{\rm field}_t,\qquad
 j_k(t)=D_k E_{\sigma_t}(v+u_t^{+}-a_t).
$$
连续性方程 $\partial_t\sigma_t=-\operatorname{div}(\sigma_t(v+u_t^{+}-a_t))$ 给出 $z'_k=j_k$。可先以截断坐标测试，再用固定盒矩及桥的能量等式去截断。曝光点上边际连续，分段绝对连续足够。这里的角流是**条件均值曲线**的角流，不将全态角速比值与条件化交换。

省略腿下标。在镜像两侧 $t_\pm=m_*\pm s$，记
$$
 r_\pm=|z(t_\pm)|,\quad
 b_\pm=\Re(\bar z j)(t_\pm)/r_\pm,\quad
 \omega_\pm=\Im(\bar z j)(t_\pm)/r_\pm^2 ,
$$
为零时两项均取零。绝对连续函数的导数在其零值集合上几乎处处为零。于是可定义无奇点费用
$$
 C_k(y)=\int_0^{2h_{\rm fr}}\left(
 |b_+|+|b_-|+
 \min(r_+,r_-)|\omega_+-\omega_-|
 \right)ds .
$$
最后一项逐点至多 $|j(t_+)|+|j(t_-)|$，且共同角速度精确消去。更紧的有号投影费用为
$$
 d(s)=z(t_+)-u_k(y)\overline{z(t_-)},\quad
 F(s)=j(t_+)+u_k(y)\overline{j(t_-)},\qquad
 C_k^\perp(y)=\int_0^{2h_{\rm fr}}\inf_{\alpha\in\mathbb R}|F(s)-i\alpha d(s)|\,ds .
$$
确实 $d'=F$，$|\partial_s|d||\le\inf_\alpha |F-i\alpha d|$，包含 $d=0$ 的几乎处处解释。取 $\alpha$ 为两侧半径较大者的 $\omega$，即得 $C_k^\perp\le C_k$。此处角速度随 $y,s$ 选择完全合法，作用于确定性绝对连续函数，无需把非适应系数放入随机积分。

令 $\widehat N=E[N\mid Y]$，则每个曝光点 $z_k(t_j)=Y_{k,j}-\widehat N_{k,j}$。因此 $|d(0)|\le2|\widehat N_{k,m}|$，每个 $\tau=h_{\rm fr},2h_{\rm fr}$ 处的 $|d(\tau)|$ 至多 $2|\widehat N_{k,m}|+C_k^\perp$。两镜像对及两侧合并，
$$
 D_{\rm mid}(Y)\le6|\widehat N|+2\left(\sum_k(C_k^\perp)^2\right)^{1/2}.
$$
由 Jensen，$E\exp(|\widehat N|^2/4)\le 2^{d/2}$。故
$$
 \boxed{T_r(D_{\rm mid}^2)\le
 288r\{\log(1/r)+\tfrac d2\log2\}+8\sum_k T_r((C_k^\perp)^2).}    \tag{5}
$$
式 (5) 移除分带事件、越界费用及裸 $\sqrt{h_{\rm fr}}\|D_C\|$ 这一独立损失。$D_k$ 仍在真实有号 $j_k$ 内，不能把 $D_k E_{\sigma_t}(u_t^+-a_t)$ 删除或拆成各自的均方误差后宣称已付。联合控制的对象现在是**同一原始读片条件下的径向流和两侧角流增量**。无论路径是否经过零点，上式都成立。

## 5. 到验收还差什么

取 $r=H_B$ 或 $r=p_B^2 H_B$，须先独立证明它有有限幂下界。若 $H_C=r\,s^{o(1)}$ 且已证明 $\sum_k T_r((C_k^\perp)^2)\le r s^{o(1)}$，则由 (3)–(5)
$$
 I_C=r\,s^{o(1)}\quad\Longleftrightarrow\quad
 T_r(K_{\rm cl})\le r s^{o(1)} .
$$
仅有两个共同模时不需要 $K_{\rm cl}$。该双向命题把静态闭合相位费用换成真实预测中镜像对称性破缺的稀有尾，也可用上面的端点函数替换积分能量。没有证明实际临界臂的 $C_k^\perp$ 或 $K_{\rm cl}$ 已达标。尤其五帧平均二矩有限不能推出稀有质量下的同阶。这些结果不授权用 $R$ 替代 $\xi$、重开 Phase 03 或宣布 Gate D 通过。

[逻辑反例](obstruction.md) 展示这些条件的独立性。固定时钟、同信噪、平移反演及光滑椭圆扩散，即使与小的真实条件角流增量同时成立，也无法单独排除闭合分支饱和。它仅作逻辑检验，未改变 M1 的研究对象。

同目录运行 `python3 -B check.py` 复核两个模式关系的对合、Jacobian、权重、镜像预测差的 Itô 漂移、角流不等式和反例的匀速极限。只需 NumPy。该脚本是代数交叉检查，不是 M1 数据证书。
