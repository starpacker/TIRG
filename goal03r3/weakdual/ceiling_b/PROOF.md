# 三腿电影的固定两矩能解释多少时间方向信息

原离散启动窗口 B 的三腿有序试探有正的方向信号，但它在自身均方根中的占比小于 .01101。即使精确给出该试探的前两矩，单凭这两个矩、反演反号及截幅，分布无关的相对熵下界也不可能超过 .000242103 nat。这个上限只约束这一类下界。完整三腿电影、非线性读出和其他统计量仍可能解释更多信息。

沿 [原四条边](../../bridge/reverse.md)，O 是有噪声的四边反对称实统计量的平均，末端一次截幅 $O_m=\operatorname{clip}(O,\pm .48)$。真实核 K 用 $h=.001,g=.02$，被动 Gibbs 启动，时刻 48、52、56、60、64。记 $\mu=E_K O_m$，$M=E_K O_m^2$。本页用与主证书相反的方向控制二者。[反向均值检验](#5-反向试探均值)是额外的事后诊断，独立于是否采用主报告的下端。

## 1. 保留门的条件方差

沿 [原被动桥](../../orthogonal/PROOF.md) 记 $P$ 为带拒绝的被动核，$x$ 为本边起场，$z$ 为经过 $l=0,\ldots,3$ 步的场。以 i,j,k 标记一组闭合的有向三腿，$c_i$ 取原系数的绝对值，三者同时取反不影响平方。$a_i,b_i=a_j a_k$ 为原桥系数，定义
$$
Y_l=\Re\sum_i c_i\left[a_i^{4-l}x_jx_k z_i-b_i^{4-l} x_i z_jz_k\right].
$$
$Y_0=0$ 由原系数恒等式成立，$Y_4$ 是无读出噪声的单边值。将十二个等价三角的值各除 $\sqrt{12}$ 后组成向量。下文的平方指这个向量的二范平方，即各三角平方的平均。

给定过往，完整被动高斯提议下 $Y_{l+1}$ 减去任意条件中心可写成偶部 U 加线性奇部 L。把同一标准创新 $\eta$ 与 $-\eta$ 配对，接受概率为 $p_+,p_->0$。拒绝项对平方的贡献非负。偶部可自由取最小，故
$$
\frac{p_+\|U+L\|^2+p_-\|U-L\|^2}{2}
 \ge \frac{2p_+p_-}{p_++p_-}\|L\|^2=(1-\lambda)\|L\|^2.
$$
取中心为真实被动条件均值。这样没有将拒绝原子的偏置当作高斯中心。置 $a=1/p_+-1,\ b=1/p_--1$，则
$$
\lambda^2=\frac{(a+b)^2}{(2+a+b)^2}
 \le \sum_{v=a,b}\frac{v^2}{(1+v)(2+v)}
 \le \tfrac12\sum_{\pm}(1-p_\pm)\log(1/p_\pm).
$$
第一式用 Cauchy，两个分母之和比 $(2+a+b)^2$ 小 $a+b+2ab$。第二式用 $\log(1+v)\ge2v/(2+v)$。被动平衡给 $E\lambda^2\le\kappa=.008767$，因为右边的平均值恰是 [167 交换相对熵](../../../research167/proof.md)。因此创新方差的下端为
$$
V_l=\left(E\|L\|^2-\sqrt{\kappa E\|L\|^4}\right)_+ .                 \tag{1}
$$

## 2. 线性项与十二个三角的协方差

以 $F_j=|x_j|^2$，$q_j$ 为裸精度。按 [readout](../../orthogonal/readout/PROOF.md) 的 $w=E_\pi\int x^2$，$\mu_j=E_\pi F_j\ge m_j=1/(q_j+w/2)$。将 Gibbs 按 $F_j/\mu_j$ 倾斜，记期望为 $E_j$，[单腿分部](../../orthogonal/powerloss/JUMP.md) 给
$$
E_j\int x^2\le w+\sqrt{A_{j,0}/(q_j m_j)}=:b_j^* .
$$
对另一完整复平面 k 的两个实坐标分部，$E_j x^T P_k G=2$，$E_j G^T P_k G=2q_k+E_j\int x^2$。所以
$$
U=E_\pi F_jF_k\ge m_j/(q_k+b_j^*/2).
$$
可与交换 j,k 的版本取大。

下述上端、残差与 [原读出第 3 节](../../orthogonal/readout/PROOF.md) 完全相同。记 $\alpha_i$ 为 [倾斜立方分解](../../orthogonal/capacity/PROOF.md) 的系数，即 $z_i-hG_i(z)=\alpha_i z_i-h C'_i(z)$。本步令
$$
A=c_i a_i^{3-l},\quad b=c_j b_j^{3-l},\quad d=c_k b_k^{3-l},
\quad B=b\alpha_k,\quad C=d\alpha_j.
$$
线性系数的主项是 $T_i=-A x_jx_k+B x_j z_k+C x_k z_j$。给定过往，单腿线性贡献的方差是 $h$ 乘实际系数的模方，取实部的半因子已包括。由直接展开和被动自伴性，
$$
\begin{aligned}
E|T_i|^2 &\ge [A^2+B^2+C^2+2BC b_i^l-2A(Ba_k^l+Ca_j^l)]U\\
&\quad -(B^2+C^2)e_l-2BC h\,\mathrm{geom}(b_i,l)\sqrt{U_{\rm hi}}\,\mathrm{anti}(i)
 -2A(B r_{jk}+C r_{kj}) .
\end{aligned}
$$
其中 $\mathrm{geom}(a,l)=\sum_{s<l}a^s$。交叉正项用 $x_j\bar x_k$ 的滞后自相关，故用 [dirichlet.anti](../../orthogonal/readout/dirichlet.py)。方括号逐次检验为正，采用上文的 U 下端。取平方根再扣 $h(b\|x_j\|_4\|C'_k\|_4+d\|x_k\|_4\|C'_j\|_4)$ 后平方得 $m_i^-$。

令 $R_{ti}$ 为三角 t 上实际第 i 腿系数的模方，未除以 12。记
$$
B_i^+\ge\|12^{-1}\sum_t R_{ti}\|_2,\qquad S_i^+\ge\|R_{ti}\|_2.
$$
前者用 [原端点的两个极化上端](../../orthogonal/readout/noise.py)，后者用同一代数在单条三角上重算。具体地，对主项写 $\tau=B+C-A$，同刻和异刻乘积平方的二范上端分别为 U′ 和 V′，$|x_j(z_k-x_k)|^2$ 及其互换的二范上端为 W 和 G。取下面两式的较小者。
$$
A(-\tau)_+ U'+(B+C)\tau_+ V'+A(BW+CG),\quad
(|\tau|\sqrt{U'}+B\sqrt W+C\sqrt G)^2.
$$
单三角上 $U'=2/(q_jq_k)$ 来自[静态联合幂次](../../increment/CHARGE.md)，$V'=\sqrt{24}/(q_jq_k)$ 来自 Hölder。$l=0$ 时两者可相同。用 [容量证明第 4 节](../../orthogonal/capacity/PROOF.md) 的正反向创新和移项式，
$$
\sqrt W=\frac{2}{1+\alpha_k}
 \left[\sqrt{hl/2}\frac{\sqrt2+24^{1/4}}{\sqrt{q_j}}
       +h\|x_j\|_8\|C'_k\|_8\right]
$$
给出可用上端，$l=0$ 则取零。正向标准复创新与起场独立，逆向项只用八范 Hölder。两种上端都在开方后加立方误差，四范改用八范，最后平方。

对 $L/\sqrt h$ 的条件协方差矩阵 M′，高斯公式给 $E[\|L\|^4\mid x,z]/h^2=(\operatorname{tr} M')^2+2\operatorname{tr}(M'^2)$。每个三角在三壳各有一腿，共享腿数分别为 3、1、0 个其他三角，任意两个不同三角最多共享一腿。因此
$$
E(\operatorname{tr}M')^2\le B_*^2,\qquad
E\operatorname{tr}(M'^2)\le
 \min\left(B_*^2,\frac{(\sum_i S_i^+)^2+3(S_0^+)^2+(S_1^+)^2}{12}\right),
 \quad B_*=\sum_i B_i^+ .
$$
第二个界的非对角项由共享腿上两个系数的内积平方控制。最后 $E\|L\|^2\ge h\sum m_i^-$。以上即 [retained.py](retained.py) 的 (1) 输入。

## 3. 反向递推和跨边

沿 [reversible_edge.drifts](../../orthogonal/reversible_edge.py)，$D_l$ 上包 $\|E[Y_{l+1}\mid \mathcal F_l]-Y_l\|_2$。条件均值和创新正交，反三角给
$$
u_0=0,\qquad u_{l+1}^2=(u_l-D_l)_+^2+V_l,\qquad
\|Y_4\|_2\ge u_4 .
$$
记反对称单边值为 $H(x,z)$，$b(x)=E[H(x,X_4)\mid X_0=x]$。因 $Y_0=0$，条件平均并逐项相加得 $\|b\|_2\le\sum_lD_l$。可逆性给相隔 r 条边的交叉项 $-\langle b,P^{4(r-1)}b\rangle$，每项下端 $-\|b\|_2^2$。所以无噪声四边平均的轨道平方 U₀ 满足
$$
E_0 U_0\ge u_4^2/4-\tfrac34(\sum_l D_l)^2>1.7023895\cdot10^{-6}.
$$
0 代表被动平衡参考，[原全窗四矩](../../orthogonal/capacity/PROOF.md) 给 $\|U_0\|_{2,0}\le\ell=1.80443\cdot10^{-5}$。

## 4. 在相机截幅后转回真实电影

噪声为原相机独立圆复高斯。用 [原校准](../../../out/steady/anchor.npz) 的功率方差，取
$$
10^{-6}(747,438,223)=\nu^-<\nu<\nu^+=10^{-6}(748,439,224).
$$
每个噪声坐标在每个单项式中至多出现一次。按独立性，给定隐场后不同噪声标签集合的贡献正交。未截平方的条件均值至少为 U₀ 加两张外帧单个噪声的条件方差下端 U₁。U₁ 采用 $\nu^-$，每个外帧上乘 $1/32$。用第 2 节同一极化公式，令 $l=4$，$A,B,C=c_i,c_j,c_k$，无立方修正，按端点交换求和，得
$$
E_0 U_1\ge\sum_i \nu_i^- m_i^-/16,\qquad
\|U_1\|_{2,0}\le\sum_i \nu_i^- B_i^+/16 .
$$

由 $y^2-\min(y^2,m^2)\le y^4/(4m^2)$，条件截幅损失用有噪声统计量的条件四矩除 $4m^2$ 上包，记为 T。单三角无噪声四范至多 $(12\ell^2)^{1/4}$，因为对十二个非负平方平均后再平方，保留同一三角的自乘项即可。所有线性噪声条件和是实高斯。记
$$
t_i=\frac{4^{1/4}c_i+24^{1/4}(c_j+c_k)}{\sqrt{q_jq_k}} .
$$
这是单个外帧系数的四范上端，内部帧至多 $2t_i$，同一帧只作为一次噪声。故线性噪声四范上端为 $3^{1/4}\sqrt{14\sum\nu_i^+t_i^2/32}$。两个或三个噪声的单项式取实部，其四矩是模方平方矩的 $3/8$，由独立圆相位得出。因每条腿的四矩至多对应标称二矩上端平方的两倍，这两部分合计四范至多
$$
2\sum_i c_i\cdot 3^{1/4}
 \left(\sum_i\sqrt{\nu_j^+\nu_k^+/q_i}+\sqrt{\prod_i\nu_i^+}\right).
$$
三项四范相加后取四次幂，得 $E_0 T<2.60814\cdot10^{-8}$。

令 W 为 [同一 H 的偶权](../../orthogonal/ceiling/PROOF.md)，该文第 2 节给出 $(k,s)$ 满足 $\|(k-W)_+\|_2\le s$。先用 $W\wedge k$ 给非负的条件截幅二矩作下包，再代入 $U_0+U_1-T$。这样只需 T 的一阶矩，
$$
M\ge k E_0(U_0+U_1-T)-s(\ell+\|U_1\|_{2,0})-m^2\,3.26155\cdot10^{-8}.
$$
末项是 [H 到 K 的同前缀耦合](../../adjoint/power_tv.md)。对原被动钟表所有切点同时择优，制备误差用 [时间分段事件](../../timeblock/PROOF.md) 的 prep 偶奇两项，得到 $M>1.23410397\cdot10^{-6}$。这部分没有新的抽样事件。

## 5. 反向试探均值

沿 [weighted 的有符号单场积分](../../weighted/THEORY.md)，未归一的带负号统计量为 X。试探基值为 $.0026-E X/Z$。与 [A 的事后同伴](../../orthogonal/ceiling/PROOF.md) 一样，只对原唯一的 $\lambda=.8$ 和 1.2 截位增加负号检验。设 $V=\min(-X,1.2)$，$N=2^{18}$。沿原理想独立行假设，由 $1-\lambda V>0$ 和 Markov，
$$
E V\le [18-\sum\log(1-\lambda V_i)]/(N\lambda)
$$
的新增单侧失败预算为 $e^{-18}$。不把这次事后检验视为新观测或事前预注册。

对 [原 32 块](../../weighted/mean.npz)，无判门保护命中。另要求原计算行 y 的 $|y-X|\le2\cdot10^{-9}+10^{-7}|y|$，且每块 avg、ms 对相应计算行均值与平方均值的绝对误差各至多 $10^{-10}$。这比原先单侧保护多要求一个方向，未形式验证。按原精确浮点极值取共同误差 $\delta$ 和最大绝对值 L，则观察行上 $\lambda(L+\delta)<.04$。可用
$$
\log(1+x)\ge x-x^2/1.92\qquad (|x|\le .04)
$$
作为下端，直接积分 $1/(1+x)$ 即得。样本均值用 avg 平均减 $\delta+10^{-10}$，平方均值用 ms 平均加 $2L\delta+\delta^2+10^{-10}$。总体尾仍付 $8\cdot1.722529\cdot10^{-7}$，因为 [单副本尾](../../bridge_tail/theory.md) 用的是绝对值。得 $-E X<2.751898\cdot10^{-6}$。用 $Z\ge1.273945$ 得试探上端 $.002602160139$。

[时间分段桥](../../timeblock/bridge.py) 从原 trial 扣到 stop 的各项都是绝对误差，含逆鞅、异时乘积和停权转移。用 $trial-stop$ 恢复这一价格，再加 [真实核与剪裁](../../lower_fix/PROOF.md) 的 $1.0784479449\cdot10^{-6}$，合计除 250 得 $\mu<1.222226799355\cdot10^{-5}$。主端点已给 $\mu>0$。

## 6. 诊断含义和复算

以 $z=\mu/\sqrt M$，原线性试探给 $2z^2\le .000242092786680$。按 [A 的二点论证](../../orthogonal/ceiling/PROOF.md)，正倒序互换统计量取值 $\pm\sqrt M$，正放概率为 $(1\pm z)/2$，可达 $z\log[(1+z)/(1-z)]\le .000242102555543$。因 $M\le .48^2$ 满足值域，这一例子限制只知道两矩的普遍下界。真实电影的 KL 无此上限。沿用示例上端 .0103871893 时，B 单独的最佳可能对数宽度仍至少 3.75896。这个示例并非验收阈值。

在仓库根目录复算，[输出](reverse_b.txt) 默认取 [prepared](../../prepared.txt) 最后一行的 prep 和 bridge 字段，亦可依次传入制备偶、奇、trial、stop 四个有理数。

    python -X utf8 -B goal03r3/weakdual/ceiling_b/check.py
    python -X utf8 -B goal03r3/weakdual/ceiling_b/reverse_b.py

[程序](reverse_b.py) 的 quote 返回均值上端、二矩下端和线性试探上限，pair 返回上述二点值的上端。保留原步长和原 Gibbs 启动，不从有限窗推断平稳值或临界指数。
