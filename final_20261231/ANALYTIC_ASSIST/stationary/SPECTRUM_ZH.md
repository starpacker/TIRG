# 真正需要发散的是非零模的哪一项

[单快照等价](SNAPSHOT_ZH.md)式 (3) 无条件地把大盒问题化成单个有号非零模力的涨落。以下给出一个**量值与频谱**版本。在指定的连续临界情形，连可比常数也可以消去。只保留真实的三至六阶非高斯贡献，且能分辨任意随盒长移动的频带。本文不假设原模型一定满足这些临界前提。

保持原模型与该篇记号。$q$ 为零模，$s^2=\operatorname{Var} q,\ \chi=Vs^2,\ \psi=X-q,\ A=\int\psi^2$。选[前文](SNAPSHOT_ZH.md)任一实根 $c$，所以 $B_c$ 等于下式减去它的真均值，
$$
 \sum_{p\ne0}(a|p|^2-c/6)\psi_p\psi_{-p}
      -\frac1{18}\!\sum_{\substack{p+j+n=0\\p,j,n\ne0}}\!\psi_p\psi_j\psi_n .
$$
所有输入频率都在原球内。记 $M_B$ 为 $B_c$ 的平稳时间谱测度，使总质量等于方差。$M_q$ 取中心化零模的谱。$M_{\rm G}$ 用真实 $\psi$ 的**全部时空两点函数**作高斯配对得到，即用同协方差中心 Gaussian 过程代入上式、减其自身的均值、只作代数比较。定义
$$
 \rho=(EA+c^2)/6-\beta,\qquad
 \mathfrak S(d\omega)=\frac{M_B(d\omega)-M_{\rm G}(d\omega)}
                             {\rho^2+\omega^2}.
$$
$\mathfrak S$ 一般为有号测度。它只由原非零模产生。展开中心化协方差后，全部二阶配对都被扣掉，余项均至少含一组三至六阶的联合累积量。并不要求每一项都为六阶连通项。

## 1. 双向判定与量值

若沿某序列
$$
 \chi\to\infty,\quad s\to0,\quad
 (q-Eq)^2/s^2\ \text{一致可积},\quad
 \operatorname{Var}A\to0,\qquad
 \sum_{p\ne0}(E|\psi_p|^2)^2=o(s^2),                               \tag{1}
$$
则 $\rho$ 统一离开零，且
$$
 \boxed{\qquad
 \frac{\|M_q-\mathfrak S\|_{\rm TV}}{s^2}\longrightarrow0,\qquad
                  \frac{V\mathfrak S(\mathbb R)}{\chi}\longrightarrow1 .
 \qquad}                                                           \tag{2}
$$
这里 TV 取总变差范数。没有假定零模慢化或某种时钟。任意变化的频带乃至时滞的绝对归一化误差都趋零，负部总质量为 $o(s^2)$。特别地，若有慢化，整个奇异窄峰必须由有号非高斯贡献重现，而不能只由时间对称的等时配对判定。

反向不需要 (1) 中的分布或谱形前提。对任意 $\rho\ge c_0>0$，有
$$
          V\mathfrak S(\mathbb R)\le C_{c_0}(1+\chi).
$$
这是因为 $M_{\rm G}\ge0$，且 $(\rho^2+\omega^2)^{-1}\le C_{c_0}(1+\omega^2)^{-1}$，直接用[单快照证明第 2 节](SNAPSHOT_ZH.md)的双边过程 $J$ 即得。故若原非零模的这一有号加权总量乘 $V$ 实际趋于正无穷，就已经证明原零模发散。

## 2. 每个频率保留同一个真实滤波器

写 $x=q-c$，$\lambda=A/6-\beta+(q^2+qc+c^2)/18$。真方程是
$$
 dx=(-\rho x+B_c+(\rho-\lambda)x)\,dt+\sqrt{2D}\,dW_0 .
$$
由[锚点估计](SNAPSHOT_ZH.md)和 (1)，$\lambda-\rho\to0$ 于二范数，$E\lambda\ge\delta>0$，且 $E\lambda(q-c)=0$。故 $|Eq-c|\le s\sqrt{\operatorname{Var}\lambda}/\delta=o(s)$。又有
$$
 \|(\rho-\lambda)x\|_{L^2}=o(s).
$$
证明时在固定大场阈值以下用 $x^2/s^2$ 一致可积、$\lambda-\rho$ 有界且趋零于概率。其余用原四次势的指数尾与 $s^2\gg D$。

取 $Y_t=\int_0^\infty e^{-\rho v} B_c(\psi_{t-v})dv$。对上式在双边平稳过程中作 Duhamel 展开，用三角不等式及确定核 Itô 等距，
$$
 \|(q_t-Eq)-Y_t\|_2
 \le |Eq-c|+\rho^{-1}\|(\rho-\lambda)x\|_2+\sqrt{D/\rho}=o(s).
$$
没有把 $Y$ 与原零模 Brownian 噪声当作独立。任意联合平稳的标量 $U,V'$ 满足
$$
 \|M_U-M_{V'}\|_{\rm TV}\le
       \|U-V'\|_2(\|U\|_2+\|V'\|_2).
$$
可对任意有限频带分割用交叉谱的矩阵正性及 Cauchy，再对分割取上确界。这就给出 (2) 中替换 $M_q$ 为 $M_B/(\rho^2+\omega^2)$ 的误差。由[混合累积量式 (4)](../new_normal/MIXED_ZH.md)，$M_{\rm G}(\mathbb R)\le C\sum_{p\ne0}(E|\psi_p|^2)^2=o(s^2)$，于是 (2) 成立。

## 3. 慢化时只需一段固定长度的记录

若另有对每个固定 $t$ 的均方慢化 $E|q_t-q_0|^2=o(s^2)$，则对任何固定 $h>0$，
$$
 \left\|\frac1{h\rho}\int_0^h B_c(\psi_t)\,dt-(q_0-Eq)\right\|_2=o(s).
$$
直接积分真实方程即可，端点用慢化，噪声为 $O(\sqrt{D/h})$，其余用第 2 节。因此把真实区间平均力以及配准高斯过程的平均力记作 $\bar B,\bar B^{\rm G}$，有
$$
 \frac{V}{\rho^2}\big(\operatorname{Var}\bar B-
             \operatorname{Var}\bar B^{\rm G}\big)=(1+o(1))\chi .
$$
若不愿假设 (1)，仍有[无条件短窗判定](SNAPSHOT_ZH.md)，其中保留完整力而不作高斯扣除。这里未从原动力学推出 $\mathfrak S$ 的增长率，也不把有号量的形式恒等式当作存在证明。
