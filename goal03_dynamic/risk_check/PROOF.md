# 独立复核与奇数盒检测定理的最优统一范围

同一个平稳相机若确有非零奇观测量，一阶和二阶矩之比就能控制独立盒的最优方向判错率。以下结论不提供该物理矩，不假设同一轨迹上切出的盒彼此独立，也不把检测保证换算成 KL 指数。

## 命题及范围

设 $\Theta$ 是可测对合，$Q=\Theta_\#P$，$M=(P+Q)/2$。记 $x=d(P-Q)/(2dM)$，$z=|x|$，$m=E_M z^2$。对奇观测量 $O\circ\Theta=-O$，若 $0<E_P O^2<\infty$，则
$$
 m\ \ge\ m_0=\frac{(E_P O)^2}{E_P O^2}.
$$
这是因为 $E_P O=E_M(xO)$，$E_P O^2=E_M O^2$。也允许 $m_0$ 是任意已证实的较小非负下端。

对等先验下区分 $P^{\otimes N}$ 和 $Q^{\otimes N}$ 的最小判错概率 $R_N$，有
$$
 R_N\le\tfrac12(1-m_0)^N,\qquad
 N\ge1\text{ 为奇数},\qquad
 \alpha=\frac{Nm_0}{1-m_0}\le\alpha_* .
$$
这里 $\alpha_*$ 是 $e^\alpha\operatorname{erfc}\sqrt{\alpha/2}=1$ 的唯一正根，约为 $1.53639711358165965$。它是对所有奇数 N 同时成立的最大常数。原定理要求 $\alpha\le1$，包含在证明内。特定 N 可以有更宽的成立范围。

若 $m_0=0$，直接随机猜测即可。若 $m_0=1$，两律互异支撑，判错率为零，无需定义 $\alpha$。其余情形可在每盒独立地以概率 $1-m_0/m$ 擦除到同一个固定符号。此核令新二阶矩恰为 $m_0$，且最优错误不会下降。这是比较实验的论证，无需观察者知道真实 m。下文对经过该核的两律继续使用原记号，故 $m=m_0$。

## Cauchy 变换和单幅值约化

在 $M$ 下 $x$ 对称。写 $s$ 为独立的标准 Cauchy 变量，其特征函数为 $e^{-|t|}$。在 $z<1$ 上 $1\pm x=\sqrt{1-z^2}\exp(\pm\operatorname{atanh}x)$。从产品密度逐点取较小值，得
$$
 2R_N=E_s\lambda(s)^N,\qquad
 \lambda(s)=E_M\left[\sqrt{1-z^2}\cos(s\operatorname{atanh}z)\right].
$$
若任一盒 $z=1$，较小值为零，所以该处核直接取零。复指数的模不超过一，交换积分合法。因子分解使用盒间独立，取实核使用对称性。

令 $a=1-m$，$d\beta=z^2dM/m$，$r=\sqrt{1-z^2}$，$h_z=(1-r\cos(s\operatorname{atanh}z))/z^2$。偏置后 $z=0$ 无质量，$z=1$ 取 $h_1=1$。有 $\lambda=1-mE_\beta h_z$，且 $h_z$ 非负、可积。对正 $\lambda$ 用 $\log(\lambda/a)\le\lambda/a-1$。非正 $\lambda$ 由 N 为奇数也符合以下上包。再用指数函数的凸性得到
$$
 \lambda^N \le a^N e^{\alpha(1-E_\beta h_z)}
 \le a^N E_\beta e^{\alpha(1-h_z)} .
$$
对 $0<z<1$ 置 $\rho=e^{-\operatorname{atanh}z}$。角 $\varphi=s\operatorname{atanh}z\bmod 2\pi$ 的整阶 Fourier 系数为 $\rho^{|k|}$。因此它与
$$
 e^{i\varphi}=\frac{e^{i\theta}+\rho}{1+\rho e^{i\theta}},\qquad \theta\ \text{均匀于 }[0,2\pi)
$$
同分布。后式对 $k\ge0$ 取幂并取单位圆平均，只留下常数 $\rho^k$。因 $r=2\rho/(1+\rho^2)$，有 $1-r\cos\varphi=z^2/(1+r\cos\theta)$。由此仅需证明
$$
 A(r)=E_\theta\exp\left[-\frac{\alpha}{1+r\cos\theta}\right]\le e^{-\alpha},\qquad 0\le r\le1 .
$$
在 $r=1$ 的零分母上按连续性取零，$z=1$ 对应 $r=0$。

对于原范围 $0<\alpha\le1$，函数 $g(u)=e^{-\alpha/u}$ 在 $[\alpha/2,\infty)$ 凹，在 $[0,\alpha/2]$ 凸。故其在 1 处的切线先覆盖凹段，而在凸段两端都不低于函数，其中左端靠 $1-\alpha\ge0$。切线覆盖全域，取期望即得。此步不能直接延用至 $\alpha>1$。

## 两个端点给出精确范围

对 $0<r<1$ 微分，再用上面的角变换换元。这里用
$$
 \cos\theta=\frac{\cos\varphi-r}{1-r\cos\varphi},\qquad
 d\theta=\frac{\sqrt{1-r^2}}{1-r\cos\varphi}\,d\varphi .
$$
设 $u=\alpha r/(1-r^2)$，$I_j(u)$ 是 $e^{u\cos\varphi}\cos(j\varphi)$ 关于**均匀**角 $\varphi$ 的平均。则
$$
 A'(r)=\frac{\alpha e^{-\alpha/(1-r^2)}}{(1-r^2)^{3/2}}[I_1(u)-rI_0(u)].
$$
对 $\sin\varphi\,e^{u\cos\varphi}$ 的导数取圆平均，得 $I'_1=I_0-I_1/u$。所以 $R=I_1/I_0$ 满足 $R'=1-R/u-R^2$。写 $D(r)=R(u(r))-r$，则
$$
 D'+u'(1/u+R+r)D=\frac{\alpha-2+\alpha r^2}{1-r^2}.
$$
当 $0<\alpha<2$ 时，按 $R(u)=u/2+O(u^3)$，D 起初为负。右端至多由负转正一次，乘正积分因子可知 D 也至多由负转正一次。可从任意充分小的正 r 开始乘积分因子，以避开零点。因此连续的 A 只需比较两端。

$A(0)=e^{-\alpha}$。在 $r=1$ 时由 $t=\tan(\theta/2)$，
$$
 A(1)=\int_{\mathbb R}\frac{e^{-\alpha(1+t^2)/2}}{\pi(1+t^2)}\,dt
 =\operatorname{erfc}\sqrt{\alpha/2}.
$$
最后一步可对正 $\alpha$ 求导并匹配 $\alpha=0$ 极限。函数 $e^\alpha A(1)$ 是 $\exp[\alpha(1-t^2)/2]$ 的 Cauchy 平均，故在 $[0,\infty)$ 严格凸。它在零处等于一。下文给出唯一正交点在 $(1,2)$ 的有理证书。这便证明 $0<\alpha\le\alpha_*$ 时两端均满足上包。

## 取等及不能扩大的原因

令每盒以概率 m 完全揭示方向，否则报告擦除。取 $O=+1,-1,0$ 分别对应两个揭示符号和擦除，得 $m=m_0$，仅全擦除会判错，故取等。相反，若 $M(0<z<1)>0$，则 $\lambda(0)>1-m$，连续性保证指数上包在正 Cauchy 测度上严格，因此不取等。

对任何固定 $\alpha>\alpha_*$，沿奇数 N 取 $z=\sqrt{\alpha/(N+\alpha)}$，每盒只输出符号。两方向下正号概率为 $(1\pm z)/2$，$O$ 取报告符号。此时 $m=m_0=z^2$。最优规则为多数表决。归一化和中各项有界，方差和为 $N(1-z^2)\to\infty$，故由中心极限定理，
$$
 R_N\longrightarrow\Phi(-\sqrt{\alpha})
 =\tfrac12\operatorname{erfc}\sqrt{\alpha/2}
 >\tfrac12e^{-\alpha}
 =\lim_N\tfrac12(1-m_0)^N.
$$
于是对每个更大的固定 $\alpha$ 都存在有限奇数 N 反例。独立的精确反例是 $N=25,z=1/4,\alpha=5/3$，超过上包 $0.000138$ 以上。证明没有把奇数 N 的加强移用于偶数 N。比如 $N=2,m=2/5,z=\sqrt m$，$\alpha=4/3$，判错率 $(1-\sqrt m)/2>(1-m)^2/2$。

## 精确复算

从仓库根运行

~~~text
python -B -X utf8 goal03_dynamic/risk_check/check.py
~~~

对照 [checked.json](checked.json)。程序只用 Python 标准库任意精度整数及有理数。由 Machin 公式 $\pi=16\arctan(1/5)-4\arctan(1/239)$，用相邻交错部分和给出两侧界。整数平方根和交错级数再包住
$$
 H(\alpha)=1-\sqrt{2\alpha/\pi}
 \sum_{k=0}^{\infty}\frac{(-\alpha/2)^k}{k!(2k+1)}-e^{-\alpha}.
$$
当 $1<\alpha<2$，各级数在所用截点之后逐项递减。结果为
$$
 1.536397113581659650205760897553
 <\alpha_*<
 1.536397113581659650205760897554 .
$$

另取 M 在 $z=0,3/5,4/5,1$ 上的质量为 $1/20$ 的整数倍，穷举 $N=1,3,5,7,9$。角的两个非零有限频率为 $\log2,\log3$。对每个计数向量，将直接判错重叠量和 Cauchy 特征函数的有理数展开分别计算并比对。满足定理范围的 1845 个实例全部通过，其中 689 个有 $\alpha>1$，32 个取等且均为纯揭示与擦除的混合。上述实例和反例都是抽象概率律的确定性计算，无物理样本或模拟轨迹。
