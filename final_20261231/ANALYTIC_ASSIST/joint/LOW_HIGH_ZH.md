# R123 的跨尺度平方下界提高两个盒长幂，且无需低壳四阶标度

固定原 M1、$F=0$、$a=.18\sqrt3$、$0\le\beta\le .234$、真实尖球及真稳态。承接[主线 R123](https://github.com/starpacker/TIRG/blob/dc16bb27c38591e22785bbc40f33c9b9be7c212a/final_20261231/ROUND_123_LOW_HIGH_CURRENT/REPORT_ZH.md)的最低非零壳 L、高块 H 和 $Z=P_L X,\ Q_L=\|Z\|^2,\ q_L=E Q_L$。用 $S=\partial\log\mu$ 表示得分，$D=1/V=R^{-3}$。

**定理。** 存在一致正常数，使所有充分大的盒满足
$$
 \boxed{\qquad E\|j_H\|^2\ \ge\ c a^2 R^{-2} q_L
                    \ \ge\ c' a^2 R^{-5} .\qquad}             \tag{1}
$$
若另有 $R\asymp\xi,\ q_L\asymp \xi^{-(d-2+\eta)}$，则第一项给 $c a^2\xi^{-(d+\eta)}$，乘每关联时空单元 $\xi^{d+z}$ 得 $c a^2 \xi^{z-\eta}$。这里无需 $E Q_L^2=O(q_L^2)$。与 R123 一样，这是由最低壳耦合见证的高模电流平方下界，未剥离常规背景，不能当成奇异 EPR 指数或主动响应符号。

## 1. 对易子本身含一个小波数

直接取 $B=[P_H M_Z P_H,K_H]$，$Y_H=-B S_H$。其中 $M_Z$ 表示乘 Z。按 R123 的同一反对称分部，
$$
 E\langle Y_H,j_H\rangle=a N_H w_R q_L,\qquad
 w_R=\frac1{N_H}\sum_{p,p-k\in H}(|p|^2-|p-k|^2)^2,\quad |k|=1/R .
$$
固定盒允许用未截断的 Z，因为全部所需矩存在，也可在 R123 的式 (1) 先让 M 趋于无穷。直接看每个复 Fourier 移位，每条边有
$||p|^2-|p-k|^2|\le2/R$，而截断移位的算子范数不超过 1。故
$$
 \|B\|_{\rm op}\le (2/R)\sum_{k\in L}|Z_k|
                   \le (2\sqrt6/R)\sqrt{Q_L}.                 \tag{2}
$$
此处没有以整个 K 的谱宽替代沿短边的差。$R^2 w_R\to4/5$，因为归一化求和趋于单位球上 $4p_1^2$ 的平均。漏掉的固定个低模式与厚度 $1/R$ 的边界条带占比趋零。**仅用 (2) 且保留 R123 的截断 f 与四阶假设，就已提高两个盒长幂。** 以下去掉该假设。

## 2. 无需低壳峰度的加权得分

对时间长为 1 的原稳态路径，取[末端平移](../fixed_bias/BIAS_ZH.md)的线性控制，定义向量鞅
$$
 M_t=\int_0^t H_s\,dW_s,\qquad
 H_s=\sqrt{D/2}\,(I-s\,Db(X_s))^T .
$$
有 $-D S(X_1)=E[M_1\mid X_1]$。逐基平方和给
$\|H_s\|_{\rm HS}^2\le C(1+Q(X_s)),\ Q=\int X^4$，因 $DN$ 有界及 P 二范数收缩。令 $T=\int_0^1\|H_s\|_{\rm HS}^2 ds$。由[四次势指数矩](../fixed_test/STEIN_CLOCK_ZH.md)和时间 Jensen，对某个固定 $T_0$ 有 $\Pr(T>T_0)\le e^{-cV}$，T 的任意固定阶矩一致有界。

更关键的是对任意固定有限 $p\ge2$，
$$
 \big\|\|H_s\|_{\rm op}\big\|_{L^p(\mu)}
 \le C_p V^{-1/2}(1+R^{13/12})\le C_p V^{-5/36}.
$$
确实，尖球[内缩不等式](../fixed_local/DILATION_ZH.md)式 (1) 与原漂移各固定阶状态矩给 $\|\|X\|_\infty^2\|_{L^p}\le C_p R^{13/12}$，同[零模对易估计](../joint_flux/CURRENT_POWER_ZH.md)式 (5)。再用带限 Bernstein 得 $\|Db\|_{\rm op}\le C(1+\|X\|_\infty^2)$。

由 Itô，
$$
 \|M_1\|^2-T=2\int_0^1\langle H_s^T M_s,dW_s\rangle .
$$
右端的 $L^p$ 范数至多 $C_p V^{-5/36}$。这是因为鞅矩不等式先由 T 控制 $\sup_s\|M_s\|$ 的 $2p$ 阶矩，再对右侧一维鞅用同一不等式、时间 Jensen 和 Hölder。常数与维数无关。故对任意固定 L 次幂，$\Pr(\|M_1\|^2>T_0+1)=O_L(V^{-L})$，只须取 $p>36L/5$。这个尾界只在固定大阈值处使用。

每个单位实 Fourier 坐标有 $E S_i^2\le C V$，由同一末端平移逐坐标二矩得到。用 $E X_i S_i=-1$ 得 $q_L\ge c/V$。于是先按终态取 Jensen，再在异常事件上用 Cauchy 和 $\|M_1\|,Q_L$ 的固定阶矩，
$$
 D^2 E[Q_L\|S_H\|^2]
 \le E[Q_L(X_1)\|M_1\|^2]\le (T_0+1)q_L+O(V^{-2})\le C q_L .
$$
由 (2) 得 $E\|Y_H\|^2\le C R^{-2}V^2 q_L$。代入真实配对的 Cauchy 下界，使用 $N_H\asymp V,\ w_R\asymp R^{-2}$，即证 (1)。

这里的高低耦合正号与零模静态有号差是不同配对。没有使用新动力学积分、无序样本重排或确认集。
