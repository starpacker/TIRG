# 所有非零 Fourier 模的无条件有限盒界

沿用[前篇](ALL_SHELL_ZH.md)的模型和记号。利用同一频率的所有相位方程，可以同时删除前篇的归一化不塌缩及发散序列假设。

**定理。** 对充分大盒、任一非零保留波数及任一实相位方向 $e=\sqrt2\cos(k\cdot y-\theta)$，有
$$
 \boxed{\qquad
 V\operatorname{Var}_\mu\langle e,X\rangle
       \le C\big(1+V\operatorname{Var}_\mu B_e\big),
 \qquad
 B_e=-\int eY^3/18+a\int e|\nabla Y|^2,\quad
 Y=X-e\langle e,X\rangle .\qquad}                                     \tag{1}
$$
常数对整个质量区间、所有盒长及波数统一。零模已有[割线定理](SECANT_ZH.md)的相应结论。这里不要求慢化、连续极限、谱形状、方差趋零或高阶归一化矩界。$B_e$ 完全不含指定实坐标，仍包含其正交的同频率坐标。

## 1. 同一场上各相位漂移的精确代数

设 $z=(u,v)$ 是实余弦、正弦坐标对，$b_z$ 是实际全场漂移在该对上的投影，$n_\theta=(\cos\theta,\sin\theta)$。由前篇逐态展开，
$$
 n_\theta\cdot b_z=B_{e_\theta}-d_{e_\theta} n_\theta\cdot z,\qquad
 d_*=\fint_\theta d_{e_\theta}
    =9|k|^2-\beta+(Z+A_{-k})/12,\qquad A_{-k}=Z-|z|^2 .
$$
此时不对任何轨道或状态取平均。令 $R=b_z+d_*z$。有逐态确定性界
$$
 |R|^2\le6\fint_\theta |B_{e_\theta}|^2 .                             \tag{2}
$$
为证此式，在当前固定状态把角度原点转到 $z=(\rho,0)$，若 $z=0$ 可任选。写 $h(\theta)=d_{e_\theta}-d_*$。按前篇的 $d_e$ 展开，$h$ 只含 $\pm2,\pm4$ 次谐波。具体地，$e_\theta^2$ 及主动项至多二次，$u_\theta\int e_\theta^3 X$ 至多四次，$\int e_\theta^4=3/2$ 为常量。于是
$$
 B_{e_\theta}=n_\theta\cdot R+\rho\cos\theta\,h(\theta).
$$
以 $B_j$ 表示此角函数在次数 $j$ 的复系数，同理定义 $h_j$。依次有
$$
 B_5=\rho h_4/2,\quad B_3=\rho(h_2+h_4)/2,\quad
 B_1=(R_1-iR_2)/2+\rho h_2/2 .
$$
因此 $|R|^2=4|B_1-B_3+B_5|^2$，用 Cauchy 和实函数 Parseval 即得 (2)。虽然取角度原点依赖于状态，但 (2) 两侧都不依赖角度原点，故平移不变性给
$$
 E_\mu |R|^2\le 6 E_\mu |B_e|^2=6\operatorname{Var}_\mu B_e .
$$
最后等式用平移半个相位，$B_e$ 变号而原稳态不变。

## 2. 正权控制完整坐标对

由前篇 (2)，对任意完整初态、充分大盒及充分长固定 $T$ 有
$$
 E_x\fint_0^T (Z+A_{-k})dt>12\beta+.68 .
$$
照[割线定理](SECANT_ZH.md)第 3 节，取
$$
 H_k(x)=1/4+\int_0^T E_x\exp\!\left(-2\int_0^t d_*(X_r)dr\right)dt .
$$
所需路径平方根范数现在是零至全频率权在 1 和 2 之间的加权二范数，故相同的真实共同度量给一致 $C_T/\sqrt V$ 的 Cameron–Martin Lipschitz 界。于是在固定充分大 $T$ 后取大盒，$E_x e^{-2\int_0^T d_*}\le1/2$，因为坏事件概率至多 $e^{-c_T V}$，且 $d_*\ge-\beta$。对 $d_*$ 求初态导数的估计同样逐项适用，$9|k|^2$ 的额外常量不增加该估计。由此
$$
 1/4\le H_k\le C,\qquad
 \|\partial H_k\|\le C,\qquad
 (\mathcal L-2d_*)H_k\le-1/3 .
$$

实际坐标对满足
$$
 dz=(-d_*z+R)dt+\sqrt{2D}\,dW_z
$$
且 $W_z$ 为二维标准 Brownian 运动。对 $H_k|z|^2$ 用原稳态生成元，得到
$$
 0\le-\tfrac13 E|z|^2+2E[H_k z\cdot R]+4D E H_k
                 +4D E[z\cdot\partial_z H_k].
$$
最后两项绝对值至多 $C D$，因为 $E|z|^2\le E Z\le C$。由 Young 不等式和 (2)，有 $E|z|^2\le C E|B_e|^2+C D$。又 $E|z|^2=2\operatorname{Var}\langle e,X\rangle$，证毕。

这项有限盒结果把任何实 Fourier 模的发散都归到完全去掉该坐标后仍存在的非线性力涨落。它未把各坐标去掉后的力当成相互独立的新输入，因而仍须判定全场能否共同维持这些力的发散。

