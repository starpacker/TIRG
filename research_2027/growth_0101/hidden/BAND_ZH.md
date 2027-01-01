# 同时压掉很慢和很快的零模谱

取 [LINEAR_ZH.md](LINEAR_ZH.md) 的原模型和单零模设置。
对 $\beta=.15625,.234$，记 $\sigma_V$ 为真实零模中心化时间谱乘 $V$，
即 $V\operatorname{Cov}(q_t,q_0)=\int e^{it\omega}\,d\sigma_V(\omega)$。
其质量为 $\chi$。

**定理。** 存在有限个固定实光滑核 $g_j\in C_c^\infty((0,T))$，
$\int g_j=0$，只依赖模型常数，使得
$$
 \boxed{\quad H+\Delta_{\{0\}}
    \le C\left(1+\sum_j V E_\mu\left|\int g_j(t)q_tdt\right|^2\right)
    \le C_N\left(1+\int\frac{\omega^2}{(1+\omega^2)^N}
                      d\sigma_V(\omega)\right) .\quad}             \tag{1}
$$
第二个上界对任意固定整数 $N\ge1$ 成立。核不随 $N$ 或体积改变。
因此在任何 $\chi\to\infty$ 的序列上，只要每个远离零且有界的固定频带
占谱的比例都趋于零，即有 $P_{\{0\}}^{\rm snap}/\chi\to1$，
$\Delta_{\{0\}}/\chi\to0$。允许谱同时向两端逃逸。
特别地若 $\liminf H/\chi>0$，就有某一固定物理频带
$0<\omega_1\le |\omega|\le\omega_2<\infty$ 必定承载严格正比例的谱质量。

## 1. 将全部短时差替换为固定平滑观测

沿用[有限时间割线证明](LINEAR_ZH.md)的任意确定初态固定准备段，
末态为 $X=q+Y$。固定 $K$ 充分大，只需处理 $|q|\le K$ 上差值
$0<\delta\le2K$。以下 $E$ 是准备段上的期望。
对每个 $t$ 写
$$
 A_t(X)=P_t q(X),\qquad
 L_t(\delta)=\frac{E[A_t(X+\delta)-A_t(X)]}\delta .
$$
在 $[0,1]$ 上，$E A_t(X)$ 与 $L_t(\delta)$ 都是一致 Lipschitz 的时间函数。
前者由 [LINEAR_ZH.md 式 (3)](LINEAR_ZH.md) 及零模方程得到。
后者对平移线段上的 $\theta\delta$ 使用式 (4)，
$E|\dot r_s|\le C$ 来自真流的一阶界及统一四矩，沿 $0\le\theta\le1$
积分即可。对应任意固定更长的时间段也成立，常数可依赖 $T$。
这里关键是**先除以任意小的差值**之后仍有统一时间模。

设 $b=.01$ 在 $.234$，$b=.398$ 在 $.15625$。
对 $E q\ge b$，按 [LINEAR_ZH.md 第 4、5 节](LINEAR_ZH.md)
及[第一点一阶余量](DECODER_ZH.md)，有固定有限个正时刻 $t_j$ 和固定
$c_0>0$，使下列两项至少一项在某个 $j$ 不小于 $c_0$，
$$
       |E A_{t_j}(X)-E q|,\qquad |L_{t_j}(\delta)-1| .               \tag{2}
$$
核对首项的常数不含 $\delta$。它只用于 $|E b_q|>\eta$ 的情形，
由固定短时差得到固定正下界。其余情形全部使用归一化割线。

在 $t_j$ 的小邻域放质量为 1 的非负光滑核 $w_j$，
在 $(0,\epsilon)$ 内放同样质量的 $w_0$。
定义 $g_j=w_j-w_0$。由时间模，选支撑足够小，
(2) 在把两时刻差改为 $g_j$ 加权积分后仍有至少 $c_0/2$ 的余量。
写 $B_j(z)=\int g_j(t)P_t q(z)dt$。如果 (2) 的第一种情形成立，
$|E B_j(X)|$ 直接有常数下界。如果是第二种，
$|E B_j(X+\delta)-E B_j(X)|\ge c_0\delta/2$。
两种情形均有
$$
             |E B_j(X)|+|E B_j(X+\delta)|\ge c_1\delta .             \tag{3}
$$

对 $E q<b$，取固定充分大 $T$。
由[正偏置下界](https://github.com/starpacker/TIRG/blob/06673cf582914e4674a14a7e2ea4f3b54862b884/final_20261231/ANALYTIC_ASSIST/fixed_bias/BIAS_ZH.md)，
从该末态出发的未来 $T$ 窗平均期望在两点分别大于 $.04,.47$，
故与 $E q$ 相差固定正数。在 $(0,T)$ 内取质量 1 的非负光滑核
$w_*$ 充分接近 $\mathbf1_{[0,T]}/T$（一范数），
$\sup_{0\le t\le T}E|A_t(X)|\le C_T$ 由准备后的统一矩界给出。
于是再加 $g_*=w_*-w_0$，(3) 也覆盖 $E q<b$。
全程无需在真实轨迹的固定起点施加原子权。

## 2. 转到条件独立双样本

$F_*(z)=\max_j|B_j(z)|$ 在空间二范数上一致 Lipschitz，因为核的时间支撑
固定且真流的一阶界统一。按 (3) 与准备热浴浓缩，固定 $\delta$ 时
$$
 \Pr_\mu\{F_*(X)+F_*(X+\delta)<c_1\delta/2\}
          \le C e^{-c V\delta^2}.
$$
这里已混合了确定的准备初态。完全按 [LINEAR_ZH.md 第 5 节](LINEAR_ZH.md)
以几何网格处理差值，并排序两份共享 $Y$ 的条件独立样本，
得 $H\le C(1+V E_\mu F_*^2)$。此处已覆盖全部负均值初态，
不用另加未经平滑的时间位移。超出 $|q|\le K$ 的部分仍用势能尾。

条件 Jensen 给 $E_\mu B_j(X)^2\le E_\mu|\int g_j q_tdt|^2$。
各 $g_j$ 零积分且光滑紧支，因此 $\sum_j|\widehat g_j(\omega)|^2$
在原点至多二阶，在无穷远可按任意固定次幂上界。
由时间谱公式和原方向增量界得 (1)。
取 $N=2$ 时权重同时在零与无穷远消失，固定频带的结论随即成立。
式 (1) 没有给该物理频带的谱质量本身加上体积无关界。
