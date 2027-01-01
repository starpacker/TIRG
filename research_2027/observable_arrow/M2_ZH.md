# 一台完全可逆的相机，用一个随机时钟读出耗散

**物理结论。** 对原旋转相互作用场 M2，只看第一分量。相机在任何体积、任何记录长度上判别正反播放的最优等先验错误率都是 $1/2$。但只要选定一个已知速率的独立泊松采样时钟，单条平稳轨迹上**相邻两帧乘积的均值**就足以辨识耗散密度。对任意固定速率、固定参数范围，给定响应曲线时，达到固定置信度、绝对误差 $\epsilon$ 的帧数上界是 $O(\epsilon^{-2})$，常数与体积和归一空间行无关。单站点有匹配下界。下文单独计入标定误差和代价。

## 1. 约定与观测

沿用 [R144 的真实格点模型](https://github.com/starpacker/TIRG/blob/9d95687a538293ae51cdd1ea1bcab27d576c8dd6/final_20261231/ROUND_144_M2_VOLUME_UNIFORM_SELECTION/REPORT.md) 和 [R146 的单通道推断问题](https://github.com/starpacker/TIRG/blob/9d95687a538293ae51cdd1ea1bcab27d576c8dd6/final_20261231/ROUND_146_REVERSIBLE_CAMERA_DENSITY_COST/REPORT.md)。在 $d$ 维周期格点上，每边至少三点，共 $N$ 站。取
$$
 H=\frac{\kappa}2\sum_{\langle ij\rangle}|\phi_i-\phi_j|^2+
   \sum_i\left(\frac r2|\phi_i|^2+\frac u4|\phi_i|^4\right),\qquad
 d\phi=(-\Gamma I+gJ)\nabla H\,dt+\sqrt{2\Gamma T}\,dW .
$$
$J(x,y)=(-y,x)$ 逐站作用，$r,u,\Gamma,T>0,\ \kappa\ge0$，包括 $u,\kappa>0$ 的耦合非高斯情形。先设这些物理参数已知，$|g|\le g_{\max}<\infty$ 未知。两分量反演均为偶，外驱动固定。令 $x=g^2$，平稳律 $\mu\propto e^{-H/T}$ 与 $g$ 无关，概率流速度为 $gJ\nabla H$，故每站熵产生率
$$
 s_N=k_N x,\qquad k_N=\frac{E_\mu\operatorname{tr}\nabla^2 H}{\Gamma N},
 \qquad 2r/\Gamma\le k_N\le k_*=\frac{2(r+2d\kappa)+8uT/r}{\Gamma}.
$$
上式用 Gibbs 分部和强凸性给出的各分量方差上界 $T/r$。这一定义依赖选定的物理反演，若赋予第二分量不同的时间反演宇称须重新讨论。

任意实单位空间行 $w$，设 $U=w\cdot\phi_1,\ V=w\cdot\phi_2$，相机输出 $Y_j=U(\phi_{t_j})+Z_j$。$Z_j$ 独立同分布、独立于场和时钟，为中心高斯噪声，方差 $\sigma^2>0$。相邻间隔独立服从 $\mathrm{Exp}(\alpha)$，$\alpha>0$ 任意固定，不随精度或体积变化。记录可从时刻 0 开始。反射第二分量将生成元变为 Gibbs 伴随，保持 $U$ 不变。把间隔顺序一起反演，或直接不记录间隔，则整个观测律严格可逆，方向 KL 为零。噪声方差不进入下述相邻帧期望，只进入精度保证。

## 2. 任何指数时钟都给单值反演

写 $L_g=-D+gA$，$D=-L_0$ 正自伴，$A=J\nabla H\cdot\nabla$。记 $B=\alpha+D$，$z=B^{-1/2}U$，$K=B^{-1/2}A B^{-1/2}$ 按二次型理解。Gibbs 分部给
$$
 \langle f,A h\rangle=T E_\mu\langle J\nabla f,\nabla h\rangle,\qquad
 \langle f,D f\rangle=\Gamma T E_\mu|\nabla f|^2.
$$
故 $K^*=-K,\ \|K\|\le1/\Gamma$。对相邻帧协方差有精确的偶函数表达式
$$
 R_\alpha(x)=E[Y_0Y_1]
  =\alpha\langle U,(\alpha-L_g)^{-1}U\rangle
  =\alpha\langle z,(I+xK^*K)^{-1}z\rangle .                         \tag{1}
$$
第一步由时间积分。中间用弱逆 $B^{-1/2}(I-gK)^{-1}B^{-1/2}$，最后在同一实向量上取对称部分。为核对弱逆，平稳半群给的预解算子解在 $L^2(\mu)$，通过光滑紧支测试满足分布方程，在每个有限盒由局部椭圆正则性可在紧集内分部。以解乘光滑截断平方作测试，反对称项只剩截断梯度项，代价由解的二范数及 Young 不等式控制。令截断半径增大得全局有限梯度能量。强制正性的弱式唯一确定解，故与上式一致。对称预解算子和反对称扰动的代数是已知的，可参阅 [Duncan、Lelièvre 与 Pavliotis，2016](https://doi.org/10.1007/s10955-016-1491-2)。这里需另证真实相机在所有体积上不会落入零灵敏度子空间。

记 $K_w=E_\mu H_{UU}\le K_*=r+4d\kappa+4uT/r$。由于 $A V=D U/\Gamma$，
$$
 |\langle B^{1/2} V,Kz\rangle|
   =\frac1\Gamma\langle U,DB^{-1}U\rangle
   \ge\frac1\Gamma\frac{\langle U,DU\rangle^2}{\langle U,DBU\rangle}
   =\frac{T}{\alpha+\Gamma K_w}.
$$
最后一步来自 $\langle U,DU\rangle=\Gamma T$ 及 $\|DU\|^2=\Gamma^2 T K_w$。另一方面 $\|B^{1/2} V\|^2\le T(\alpha/r+\Gamma)$。对 (1) 关于 $x$ 求导，包括 $x=0$ 的右导数，即得
$$
 \boxed{\quad m_\alpha=
 \frac{\alpha T}{(\alpha+\Gamma K_*)^2(\alpha/r+\Gamma)
                    (1+g_{\max}^2/\Gamma^2)^2}
 \le -R_\alpha'(x)\le M_\alpha=\frac{T}{r\Gamma^2} .\quad}            \tag{2}
$$
上界用 $\alpha\|z\|^2\le T/r$。两端都与 $N,w$ 无关。所有正采样速率下同一标量严格辨识 $x$ 及 $s_N$，无法辨识 $g$ 的符号。$m_\alpha$ 在时钟过快或过慢时可能很小，不保证任何采样速率都经济。

## 3. 单条相关记录与标定成本

令 $P$ 为观测时刻间的真实隐状态转移。由强凸性和漂移中反对称项不贡献范数耗散，连续时间中心化二范数收缩系数至多 $e^{-\Gamma r t}$。对时钟平均得
$\|P\|_{L^2_0(\mu)}\le\rho=\alpha/(\alpha+\Gamma r)<1$。
令 $v=T/r+\sigma^2$，$A_j=Y_j Y_{j+1}$。强凸 Gibbs 集中与独立噪声给 $E Y_j^4\le16v^2$，故 $E A_j^2\le16v^2$。滞后 1 的积共享一帧，以 Cauchy 控制。滞后 $k\ge2$ 时，分别给定左边末帧与右边首帧的隐状态，对两端条件化再用 $P^{k-1}$，得
$$
 |\operatorname{Cov}(A_0,A_k)|\le16 v^2\rho^{k-1},\qquad
 E(\widehat R-R_\alpha)^2\le\frac{16 v^2}{n}
       \left(1+\frac{2}{1-\rho}\right),\qquad
 \widehat R=n^{-1}\sum_{j=0}^{n-1} A_j .
$$
这需要一条平稳记录的 $n+1$ 帧，预期物理时长 $n/\alpha$。没有把相邻积当作独立电影。

若响应曲线精确可用，把 $\widehat R$ 截到响应区间再反演，则
$$
 \Pr\{|\widehat s-s_N|>\epsilon\}
 \le\frac{16 v^2 k_*^2}{n m_\alpha^2\epsilon^2}
                 \left(1+\frac2{1-\rho}\right).
$$
若曲线用表格近似，设表格在 $[0,g_{\max}^2]$ 内的最大就近距离为 $\delta$，每个节点响应误差至多 $b$。选近似响应最接近 $\widehat R$ 的节点 $\widehat x$，并使用误差至多 $b_k$ 的 $\widehat k_N$，则
$$
 |\widehat k_N\widehat x-s_N|
 \le g_{\max}^2 b_k+
      \frac{k_*}{m_\alpha}\big(2|\widehat R-R_\alpha(x)|+2b+M_\alpha\delta\big).       \tag{3}
$$
这是由三角不等式和节点最优性得到，近似表格无需单调。

原模型知道方程并不意味着已经知道整条曲线。式 (3) 可用确定性数值误差、单独基准实验或带误差控制的物理模拟填入。如果能在已知驱动下独立取得平稳基准记录，在 $O(\epsilon^{-1})$ 个均匀节点分别把 $b$ 压到 $O(\epsilon)$，用上面的方差界给每批 $O(\epsilon^{-2})$ 帧，再取 $O(\log(1/(\epsilon\gamma)))$ 个独立批次的中位数，可用总共 $O(\epsilon^{-3}\log(1/(\epsilon\gamma)))$ 个标定帧保证所有节点同时成立，失败概率至多 $\gamma$。具体地先让每批失败率至多 $1/4$，再用独立有界变量的 Hoeffding 界和节点并集界。$k_N$ 也可在任意已知驱动下由一个站点第一分量的二矩给出，因
$k_N=[2(r+2d\kappa)+8u E\phi_{i,1}^2]/\Gamma$，测量时扣除已知噪声方差。此方案另需局部读数或相应静态标定。以上只是一个可行标定预算，未计独立平稳制备、离散化或数值求解成本。$O(\epsilon^{-2})$ 指标适用于已标定后的未知样品。

## 4. 对单站相机，精度幂次无法改进

设 $g_{\max}>0$，$w$ 只读固定站点，噪声 $\sigma>0$。对任意外生采样日程，包括给出全部采样时刻或等候任意长时间，在这类被动观测上达到误差 $\epsilon$、失败概率至多 $1/4$ 的最坏情形帧数至少 $c\epsilon^{-2}$。允许知道响应曲线。

取固定 $0<g_0<\min(g_{\max},\Gamma/4)$，$g_1=g_0+\Delta g$ 仍在此范围。两场共用同一平稳初态及热浴。对 $H$ 的任一站点局部 Hessian $M$，最大特征值至多最小值的三倍，故
$|\langle d,JM d\rangle|\le3\langle d,M d\rangle$。边耦合的 Hessian 与 $J$ 可交换，无反对称二次型贡献。因此 $b_{g_1}$ 以至少 $\Gamma r/4$ 的速率单侧收缩。令两场之差为 $d_t$，取内积得
$$
 \tfrac12\frac{d}{dt} E\|d_t\|^2
 \le-\frac{\Gamma r}{4}E\|d_t\|^2+
  |\Delta g| (E\|d_t\|^2)^{1/2}
                    (E_\mu\|\nabla H\|^2)^{1/2} .
$$
由 $E_\mu\|\nabla H\|^2=\Gamma T N k_N$，从零差出发有
$E\|d_t\|^2\le C N(\Delta g)^2$ 对所有 $t$ 成立。同步耦合平移不变，指定站点的误差二矩至多 $C(\Delta g)^2$。先条件于整对路径与采样时间，对两列高斯读数取 KL 再用数据处理，$n$ 帧的观测 KL 至多 $Cn(\Delta g)^2/(2\sigma^2)$。选 $\Delta g=c_1\epsilon$ 使两耗散密度之差超过 $2\epsilon$。若两边的估计均达到目标，由最近点检验，两观测律 TV 至少 $1/2$，Pinsker 即给结论。这个下界没有对任意离域行作推广，也不含依赖已观测数据的自适应采样。

## 5. 与等间隔时钟的差别

作为可解参照，取 **OU 极限** $u=\kappa=0$。单点第一分量协方差为
$$
 C(t)=\frac{T}{r}e^{-\Gamma r |t|}\cos(grt).
$$
等间隔 $h$ 时，若参数范围允许，$g$ 与 $g+2\pi/(rh)$ 给出相同完整高斯电影，耗散却可不同。指数等待下
$$
 R_\alpha(x)=\frac{\alpha T}{r}
        \frac{\alpha+\Gamma r}{(\alpha+\Gamma r)^2+xr^2}
$$
没有这种混叠。这里只用 OU 参照说明时间协议的物理区别。没有声称耦合四次模型在任意固定帧距下也一定混叠。泊松时钟允许任意短的等待，真实硬件若有死时间，原分布和 (1) 都须重新检验。

[核验脚本](check_m2.py) 用有理矩阵检查非交换预解算子、OU 公式与单站界的代数。没有积分相互作用场轨迹。
