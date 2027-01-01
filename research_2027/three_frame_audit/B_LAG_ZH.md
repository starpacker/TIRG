# B 组固定帧距的单站和双站证书

取[原参数](../fixed_axis/axis.js) $(m,\kappa,u,D,|b|)=(0.8,0.45,0.4,0.85,0.7)$，独立测量噪声标准差 0.4。对每个 $N\ge9$ 的一维周期环，在真实平稳 M2 上取 $h=0.75$。以下都是**新检验**，取 $f=\operatorname{clip}_{[-8,8]}$，不改写历史截幅 2 的结果。设 $Y_{i,s}=x_i(s)+\eta_{i,s}$。分别定义两侧特征 $A_i^\pm$。

|读数|$A_i^\pm$|$-E[A_i^- A_i^+]$ 下界 $\delta$|匹配一项时 $\sigma_h$ 下界|匹配全场时 $\sigma_h/N$ 下界|
|---|---|---:|---:|---:|
|单站三帧|$f(Y_{i,\pm h})-0.085 f(Y_{i,0})$|0.0015|0.000053090955|$3.205588\times10^{-9}$|
|双站两帧|$f((Y_{i,\pm h}-Y_{i+2,\pm h})/\sqrt{2})$|0.0011|0.000045833333|$1.184602\times10^{-9}$|

最后两列针对全偶、平稳、齐次、无记忆读出的任意隐 Markov 候选，要求相应的观测联合律精确相符，收费为每单位时间的隐采样 KL。双站两帧仅用 $-h,h$，仍要求存在共同半步转移 $P_h$。未假设候选的站点独立。取负号前的单站乘积期望是预测系数的二次式，其最小值是原诊断在截幅 8 时的相反数。允许优化预测系数只会提高总体裕量。

## 1. 逐空间模传播，再重新组合

记 $\theta=2\pi k/N,\ X=\cos\theta$，横线表示对 $k=0,\ldots,N-1$ 平均。用正交归一的实正弦、余弦模，常数和存在时的交错模单列。对场及势梯度取同一实模，记为 $z,p$，把内部坐标视为复数。令 $\langle v,w\rangle=E(\bar v w)/2$，$x=\langle z,z\rangle$。分部积分给
$$
 \langle z,p\rangle=1,\quad
 J_{\rm true}=\langle p,p\rangle=1.7-0.9X+1.6 U\le J=1.7-0.9X+1.6(0.45868),\quad
 x\ge1/J_{\rm true}\ge1/J.
$$
用[静态分数证书](B_STATIC_ZH.md) $U=\overline x\le0.45868,\ C_1=\overline{X x}\ge0.091,\ C_2=\overline{(2X^2-1)x}\ge0.018$。单站异时实部相关是各模 $\operatorname{Re}\mathcal C_t$ 的平均，$\mathcal C_t=\langle z,P_tz\rangle$。双站差的相关用权重 $W=1-\cos(2\theta)=2(1-X^2)$。这是求矩阵的归一化迹，没有将动力学解耦。

令 $d=2.45-0.9X$，$\lambda=-D+\mathrm i |b|$，$r=p-dz$。仿照[固定帧距证明第 2 节](FINITE_LAG_ZH.md)，保留非零初值 $\langle z,r\rangle=1-dx$，得到
$$
 \mathcal C_t=e^{\lambda t d}[x+\lambda t(1-dx)]
 +\lambda^2\int_0^t s e^{\lambda s d}\langle r,P_{t-s}r\rangle ds .
$$
理由是 $(\partial_t-\lambda d)\mathcal C_t=\lambda\langle z,P_t r\rangle$，再用伴随把 $(\partial_t-\lambda d)$ 作用到第二个相关。因 $r$ 居中，$L^2$ 收缩以 $mD$ 为指数，故
$$
 |\operatorname{Re}\mathcal C_t-R_t-S_t x|
 \le H_t(J-2d+d^2 x),
$$
$$
 R_t=\operatorname{Re}(\lambda t e^{\lambda t d}),\quad
 S_t=\operatorname{Re}((1-\lambda t d)e^{\lambda t d}),\quad
 H_t=(D^2+b^2)e^{-mDt} t^2\int_0^1 s e^{-Dt(d-m)s}ds .
$$

单站取 $v=0.085$、$W=1$，双站取 $v=0$、$W=2(1-X^2)$。统一写
$$
 R=R_{2h}-2vR_h,\quad S=S_{2h}-2vS_h,\quad H=H_{2h}+2vH_h.
$$
注意余项相加。对两个检验，未截幅的期望乘积均不超过
$$
 \overline{W\big[R+Sx+H(J-2d+d^2 x)\big]}+v^2(U+0.16).
$$
最后一项使用同一个中心读数，必须包括中心噪声。

## 2. 用次数小于环长的多项式包住所有模式

取 $M(X)=0.847-0.06X$ 或 $0.845$，依次对应单站、双站。用[程序中的两个八次多项式](b_lag.py) $p(X)$，分数算术在整个 $[-1,1]$ 核实
$$
 S+Hd^2 \le M,\qquad
 Jp\ge W[RJ+S+H(J-d)^2-M].
$$
第二个式子中的 $H$ 系数非负，故两式均可上取 $H$。第一个式子使剩余的 $x$ 系数非正，插入 $x\ge1/J$ 给
$$
 W[R+Sx+H(J-2d+d^2x)]\le WMx+p .
$$
于是单站第一项取平均至多 $0.847(0.45868)-0.06(0.091)$，双站至多 $0.845(0.45868-0.018)$。而 $N\ge9$ 保证八次多项式的平均恰好等于常数 Fourier 分量，即奇次幂的平均为零，偶次幂 $X^{2j}$ 的平均为 $\binom{2j}j/4^j$。

核验细节如下。对 $\operatorname{Re}w\le0,\ |w|\le6$，$e^w$ 的 40 阶 Taylor 余量至多 $6^{41}/41!$，由积分余项即得。此处 $w=\lambda td$，两个时刻的 $R,S$ 组合误差各小于 $10^{-10}$。对 $H$ 中两处负实指数分别用 24 阶偶次上界，积分按幂显式完成。把待证非负的多项式写成 $X=2y-1$ 下的幂基 $\sum a_k y^k$，转为 $n$ 次 Bernstein 系数
$$
 b_i=\sum_{k=0}^i a_k\binom{i}{k}/\binom{n}{k}.
$$
系数全正即可，因为 Bernstein 基在 $[0,1]$ 非负且和为一。两项检验各有两个不等式，四次验证都无需细分。多项式的选择曾借助浮点拟合，证书验证不使用浮点数或拟合网格。

未截幅的两行期望乘积依次至多 $-0.001607061,-0.001203331$。两种归一化读数各自的次高斯代理均可取 $g=1/m+0.16$，因其空间行向量长度为 1。沿用[截幅误差界](FINITE_LAG_ZH.md)，每项异时乘积的差至多 $2g(1+g)e^{-8^2/(4g)}/8$。单站有系数 $1+2v$，同一时刻平方项只会减小。两个总误差分别至多 $0.000011728,0.000010024$。由此得到表中裕量。

## 3. 不重复计算站点间共享的耗散

单项用[条件均值熵界](LOCAL_ZH.md)和特征幅度 $B=8(1+v)$ 得 $\sigma_h\ge2\delta/(hB^2)$。全场只用一次相对熵。令 $F=-N^{-1}\sum_i A_i^- A_i^+$。记它对三帧向量各自的欧氏 Lipschitz 常数为 $L_i$，单站测试可取 $8(1+v)(1,2v,1)/\sqrt N$，双站测试可取 $8\sqrt 2(1,0,1)/\sqrt N$，后者用差分矩阵算子范数至多 $\sqrt2$。

因 $b^2\le3D^2$，[欧氏收缩](LOCAL_ZH.md)给同步耦合因子 $\alpha=e^{-mDh}$。先平均独立读出噪声，次高斯代理代价为 $0.16\sum L_i^2$。对真实链，已知当前隐态时，时间 $h$ 后的 1-Lipschitz 函数有代理 $(1-\alpha^2)/m$，由半群梯度鞅得到。依次从第三帧向前消去随机性，两个转移的有效常数为 $L_2$ 和 $L_1+\alpha L_2$，初始 Gibbs 分布的常数为 $L_0+\alpha L_1+\alpha^2L_2$，初始 1-Lipschitz 代理为 $1/m$。由迭代条件期望相加得到
$$
 V/N\ \ge\ m^{-1}\sum_{i,j=0}^2 \alpha^{|i-j|}L_iL_j+0.16\sum_i L_i^2
$$
是 $F$ 可用的次高斯代理。右端放宽至 $\alpha=1$，可分别取 $V=467.932735458,680.96$。

与[原证明](../fixed_axis/THREE_FRAMES_ZH.md)相同，把候选过去核改写为未来核，所得可见律 $Q$ 下 $E_QF\le0$ 且 $D(Q\Vert P)\le h\sigma_h$，其中 $P$ 是精确匹配的真律。对 $-F$ 做熵变分得 $h\sigma_h\ge N\delta^2/(2V)$。这里只把集中用于真律。若两端测试使用了两个相距两站的读数，平移后各项有重叠也无妨。

## 复算

在此目录依次运行 `python3 b_static.py`、`python3 b_lag.py`。预期输出见[静态](b_static.txt)及[动态](b_lag.txt)。后者使用前者验证的三个分数界，并导入同目录的 `finite_lag.py`、`clip2.py`。
