# 按原过程的累计预测值分层，去掉整体积分时钟上界

原 M1、零外场、物理尖球、固定驱动。沿 $\chi=V{\rm Var}(q)\to\infty$ 的候选序列，取
$$
 s^2={\rm Var}(q),\quad Y=(q-Eq)/s,\quad
 \phi=\frac{(-L)^{-1}Y}{\chi}-b_R,\quad
 v=s\partial\phi=\frac{\partial(-L)^{-1}q_{\rm centered}}{\chi}.
$$
$b_R$ 为任意常数。$\phi$ 是从完整当前场出发，对未来标准化零模条件期望的真实有号时间积分除以 $\chi$，再平移。只在每个固定盒先取积分极限。

**定理。** 若对某个 $\alpha>2/3$ 有 $\sup_R E|\phi|^\alpha<\infty$，沿任一子列再取子列使 $(Y,\phi)$ 依分布收敛至 $(Y_*,\phi_*)$。令 $\pi$ 为 $\phi_*$ 的律，定义
$$
 h(t)=E[Y_*\,1_{\phi_*>t}],\quad \lambda(dt)=h(t)dt,\qquad
 \mathcal H=\left(\int\sqrt{d\pi\,d\lambda}\right)^2 .
$$
根号积分用任意共同支配测度计算。$\lambda$ 是非负、局部有限测度，允许总质量无穷。若 $r=\lim R_F/\chi,\ a_0=\lim R_a/\chi$，则
$$
 \boxed{\quad r^2\le\mathcal H,\qquad a_0 r\ge c r^2-\omega\mathcal H .\quad} \tag{1}
$$
两响应归一化后均有界，可同时取收敛子列。$c,\omega$ 取[两次平移证明](../joint_flow/CENTERED_ZH.md)各行，$c=\omega B_*+.0105$。例如 $\beta=.234,.15625$ 的 $c/\omega$ 分别严格超过 $4.16,8.36$。若 $r\ne0$ 且 $a_0=0$，则 $\mathcal H/r^2$ 至少达到相应门槛。真实条件电流已包含在 $R_F/\chi=1-EJ_\psi/s^2$ 中，$R_a$ 包含跨模反馈。这里允许层间响应异号。

可在完全不估计 $\lambda$、不估计梯度的情况下使用
$$
 \boxed{\quad
 \mathcal H\le 3(E|\phi_*|^{2/3})^{3/2},\qquad
 \mathcal H\le 1.62\,E|\phi_*| .
 \quad}                                                       \tag{2}
$$
若 $\liminf R_F/\chi\ge1$ 而 $R_a=o(\chi)$，两质量点的 $\liminf E|\phi|$ 分别必须超过 2.56 和 5.16。此检验允许 $\lim T_q/\chi=+\infty$，不假设原稳态的极限为高斯，亦无需所有分层满足同一符号。归一化外场响应和原预测值的实际界仍待核实。

## 1. 预测值上的精确能量与慢变化

固定盒有 $\chi L\phi=-Y,\ \chi D\|\partial\phi\|^2=\|v\|^2$。用导数为光滑紧支撑函数 F 的原函数作稳态检验，得到
$$
 E[F'(\phi)\|v\|^2]=E[Y F(\phi)],\qquad
 E[1_{\phi\in dt}\|v\|^2]=h_R(t)dt,\quad h_R(t)=E[Y1_{\phi>t}] . \tag{3}
$$
第一式还适用于有界 F 且导数光滑紧支撑，因 F 的原函数至多线性增长，固定盒可截断或用平稳 Itô 公式。第二式取 $F(x)=\int_{-\infty}^x g(t)dt$ 即得。于是 $0\le h_R\le 1/2$ 几乎处处，上界用 $E Y_+\le1/2$。在 $\pi$ 连续点由 Y 的一致可积性得到 $h_R\to h$，故每个有界区间 I 上 $\int_I h_R\to\lambda(I)$。

可把 $\alpha$ 降至 $(2/3,1)$ 内。用 (3) 对 $w(t)=1+|t|^\alpha$ 得
$$
 E[\|v\|^2/w(\phi)]
 = E\left[Y\int_0^\phi w(t)^{-1}dt\right]\le C ,
$$
因为原函数绝对值至多 $|\phi|^{1-\alpha}/(1-\alpha)$，且 $2(1-\alpha)\le\alpha$。此式本身只保证一阶界。为获得更高一致矩，另取 $1-\alpha/2<\gamma<\alpha$，改用 $1+|t|^\gamma$。同样有界，Hölder 给
$$
 \sup_R E\|v\|^p<\infty,\qquad 1<p<2\alpha/(\alpha+\gamma).
$$
这些积分可先截断到有界区间再作单调收敛。于是 $F(v)=\int v,\ \langle A,v\rangle$ 均有某个一致的高于一阶的矩，$A=P|\nabla X|^2$ 的状态矩见[截断证明](TRUNCATED_ZH.md)。

对每个光滑紧支撑函数 g，由 (3) 和 Itô，固定时间 T 有
$$
 E|g(\phi_T)-g(\phi_0)|\le
 \frac{T}{\chi}(\|g'\|_\infty+\tfrac12\|g''\|_1)
 +\sqrt{T/\chi}\,\|g'\|_2 .
$$
故所有以 $\pi$ 连续点为端点的有界区间都是慢格，先作光滑逼近再用稳态性控制两端误差。此结论不需要假定 Y 自己是慢变量。


## 2. 不同层按不同倍数缩放，保留同一个有号界

取有限个互不相交的有界慢区间 $I_i$，令 $p_i=\pi(I_i)>0$。再取子列使每个格上的两线性响应均收敛。记
$$
 r_I=\lim_R E[1_{\phi\in\cup I_i} F(v)],\qquad
 a_I=\lim_R E[1_{\phi\in\cup I_i}\langle A,v\rangle].
$$
关键步骤是**先混合起点与缩放过的向量，再对混合后的同一组矩做一次联合估计**。只逐层使用乘积不等式可能失去异号信息。

任选正数 $w_i$，和为 1。以概率 $w_i$ 选取标签 i，从 $\mu(\cdot\mid\phi\in I_i)$ 出发，随后完全用原轨道。在该标签上改用向量 $v_i=p_i v/w_i$。这是一个证明用的混合期望，标签不作用于漂移。以此混合测度逐行应用[截断证明](TRUNCATED_ZH.md)，得到
$$
 a_I r_I\ge c r_I^2-\omega\sum_i (p_i^2/w_i)n_i,\qquad
 n_i=\lim_{J\to\infty}\lim_R E[\min(\|v\|^2,J)\mid\phi\in I_i]
      \le \lambda(I_i)/p_i .                              \tag{4}
$$
为澄清为什么 (4) 使用相同常数，标签数固定，所有比例在取体积极限前固定。截断式 (2) 及零模方程在每个标签上成立，源项只多一个固定倍数，趋零。各标签用自己的末态密度分部与 Fisher 迹。随后在标签、状态、时间和空间联合期望中使用平方配方。终端得分可依赖标签，所有得分的线性恒等式和加权迹先相加，壳上界是同一组 $z,Q,G$ 的仿射式。径向及零模平衡也线性相加。$Q-z^2$、Fisher 单点检验及静态二次包络均在混合后计算。末端归一化对应 $r_I$。若 $r_I=0$，(4) 自动成立。由于每个格的概率有正下界，各项统一可积性与截断极限同该文。最后一个上界直接由 (3) 给出，必要时对有限个格再取联合弱极限。

优化 $w_i$，用平方和配方或 Cauchy，得到
$$
 r_I^2\le \left(\sum_i\sqrt{p_i\lambda(I_i)}\right)^2,\qquad
 a_I r_I\ge c r_I^2-\omega\left(\sum_i\sqrt{p_i\lambda(I_i)}\right)^2 .
$$
第一式是同样混合下的普通 Cauchy。权重最优值与 $\sqrt{p_i\lambda(I_i)}$ 成比例，零权重用极限。$\pi$ 零质量的格由一致可积性可略去。

在任意固定有界区间内沿连续点嵌套细分。对有限测度 $\pi+\lambda$，两个 Radon–Nikodym 密度在分区下的条件平均在一范数收敛，其平方根在二范数收敛。故和式收敛至该区间上的根号积分。再扩大区间，两线性响应由一致可积和紧性恢复全局值，根号积分用单调收敛，得 (1)。特别是 $\pi$ 的原子部分不能单独贡献发散的响应。

## 3. 显式界与可核验量

对任意正权 w，由 Cauchy 及 $E Y_*^2\le1,\ E Y_*=0$，
$$
 \mathcal H\le E[w(\phi_*)]\int h(t)/w(t)\,dt
 =E[w(\phi_*)] E\left[Y_*\int_0^{\phi_*}dt/w(t)\right].
$$
先在紧区截断，用正负半轴分别积分，右侧按可积性取极限。取 $w(t)=\epsilon+|t|^{2/3}$，原函数绝对值不超过 $3|t|^{1/3}$，再让 $\epsilon\downarrow0$ 得 (2) 第一式。若 $K=E|\phi_*|$ 有限且为正，取 $w(t)=K+|t|$。原函数绝对值为 $\log(1+|t|/K)$。对 $x\ge0$，
$$
 \log^2(1+x)\le .81^2 x .
$$
令 $t=\log(1+x)$，最大比值出现在 $(2-t)e^t=2$ 的唯一正根，此根大于 1.59，最大值 $t(2-t)<.81^2$。故第二式成立。$K=0$ 时第一式已给零。

每个固定盒同样有上述根号积分上界，取 $w=1$ 还得到 $\mathcal H_R\le E\|v\|^2=T_q/\chi$。层级界可严格改进它。例如令 $\phi$ 绝大多数时候接近一个常数，极小概率下有远尾，普通能量和一阶响应的标度就可能不同。证明中没有用任何假设将这些尾部强制剔除。式 (1) 用极限律而非固定盒的 $\mathcal H_R$，两者未交换极限。严格常数和分区示例见 [check_levels.py](check_levels.py)。本篇仅用解析和确定性算术，没有新积分或确认集访问。

