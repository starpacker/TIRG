# 两个真实场共用热噪声时，割线平均质量在全窗严格为正

在原三维 M1，保持固定物理驱动和零外场。对两个场 $X,Y$ 置
$$
 A=(X+Y)/2,\quad B=(X-Y)/2,\quad
 W=\int_0^1 [Y+\theta(X-Y)]^2 d\theta=A^2+B^2/3 .
$$
这正是三次力对两解之差的割线系数乘 6。在单场中，真稳态的 $E\int X^2>6\beta+1.04$ 已有证明。该下界直接用于两个边缘只能给 $E\int W>(6\beta+1.04)/3$，在深负质量不足以决定净符号。这里利用**同一批热噪声**对两个非线性转移作联合分部积分。

**定理**　两个初态任意，可以相关，两个过程可用同一份 Brownian 驱动，也可用[沿割线反射](../new_hypo/LOCAL_ESCAPE_ZH.md)的两份驱动。对全部充分大的 $T,R$，在 $0\le\beta=-\tau\le.234$，
$$
 \Pr\left\{\frac1T\int_0^T\int W\,dy\,dt\le6\beta+.04\right\}
 \le e^{-cVT},\qquad c>0.                                            \tag{1}
$$
因此在平均意义下也有严格正余量。这里 $dy$ 为空间平均，$V=R^3$。这限定了两条可相距很远的真实轨道。全场差分仍会选择空间位置，故还须处理 $W$ 与割线轮廓之间的相关。

## 1. 在同噪长窗求联合矩

先对相同驱动、任意混合初态，在 $[1,H_0]$ 取时间、概率、空间平均并令 $H_0,R\to\infty$。固定任一质量收敛的子列，以括号表示再取子列后的极限。置
$$
 z_A=\langle A^2\rangle,\quad p=\langle B^2\rangle,\quad z=z_A+p,\quad
 r=z-6\beta,\quad H=\langle A^2B^2\rangle,\quad
 j=\langle|\nabla B|^2\rangle,\quad G_A=\langle|\nabla A|^2\rangle .
$$
等权混合 $X,Y$ 的边缘，应用[占有界 (3)](OCCUPATION_ZH.md)中的原初值长窗证明。若 $Q=\langle(X^4+Y^4)/2\rangle$，则
$$
 1.04\le r\le12,\quad Q-z^2\le12.5+3.5(r-1.04),\qquad G_A+j\le.5.
$$
$z<12$ 也由该文 virial 中 $z^2\le18(4\pi/3)+18\beta z$ 得出。$B$ 没有直接噪声。将其方程与 $B$ 配对，用空间分部及两端点的二阶矩界，
$$
 9j+H/6+\langle B^4\rangle/18
 =\beta p+a\langle(B^2-p)KA\rangle
 \le\beta p+a\sqrt{(\langle B^4\rangle-p^2)G_A}.
$$
先对 $\langle B^4\rangle-p^2$、再对 $p$ 配方，故
$$
 0\le j\le J(H)=(.234^2+a^2/2)/2-H/54,\qquad 0\le H\le2.8.        \tag{2}
$$

## 2. 共同噪声的两种得分

沿用[终端平移](../fixed_bias/BIAS_ZH.md)第 2 节。对实规范基 $e_i$，$Ke_i=k e_i$，这里 $k$ 是物理波数的平方。在每个终点前取固定长 $L$，每壳选 $\omega>0$，$\theta(t)=\sinh(\omega t)/\sinh(\omega L)$。定义
$$
 Z_i^X=\sqrt{V/2}\int_0^L (\theta'e_i-\theta\,Db(X_t)e_i)\cdot d\mathcal W_t
$$
及 $Z_i^Y$，两者用同一份 $\mathcal W$，按末窗平移时间下标。置 $Z_i^\pm=(Z_i^X\pm Z_i^Y)/2$。分别对相应边缘作终态平移，
$$
 E[A_i Z_i^+ +B_i Z_i^-]=1.
$$
没有对另一个边缘的方向求导。若把两个得分当成独立，差中的 $\theta'$ 项不会消失，下面的结论也不会随之成立。

先令盒长和时间窗趋于无穷，再送 $L\to\infty$。固定 $L$ 时只取首单位及末窗之后的终点。时间平移和截边误差由时刻 1 之后的统一四矩控制。按完整频率壳求和，$E[(Z_i^\pm)^2]/V$ 分别由下列函数上包，意义是以非负有界径向壳权求和再过 Riemann 极限，
$$
\begin{aligned}
 I_+(k)&=\frac{(\omega+9k+r/6)^2+(Q-4H-z^2)/36+4a^2 kG_A/3}{4\omega},\\
 I_-(k)&=\frac{H/9+4a^2 k j/3}{4\omega}.
\end{aligned}
$$
确实，去掉整体正交投影仅增加 Itô 平方和。和方向的乘子是 $(A^2+B^2)/6$，差方向是 $AB/3$，主动项分别含 $\nabla A,\nabla B$。注意 $\langle (A^2+B^2)^2\rangle=Q-4H$。每壳 $\sum e_i\nabla e_i=0$，$\sum \nabla e_i\otimes\nabla e_i$ 为壳数乘 $k I/3$。再用 $\int\theta'\theta=1/2,\ \int\theta^2\to1/(2\omega),\ \int\theta'^2\to\omega/2$ 即得。两个方向的费用现在不同。

取 $\ell=1.4$ 和分壳非负常数 $d$，在原点固定邻域取 $d=0$。对 $(A_i,\sqrt{\ell k} B_i)$ 配方，以 $(d/V)(Z_i^+,Z_i^-/\sqrt{\ell k})$ 为试探。常数模直接丢掉。用 (2) 及 $G_A\le.5$ 得
$$
 z_A\ge \int_0^1 4\pi x^2\left[2d-\frac{d^2}{4\omega}
 \left\{(\omega+9x^2+r/6)^2+\frac{12.5+3.5(r-1.04)-4H}{36}
 +\frac{2a^2 x^2}3+\frac{H}{9\ell x^2}+\frac{4a^2 J(H)}{3\ell}\right\}\right]dx
 -\ell J(H).                                                        \tag{3}
$$
全程只在真实同噪两解上求边缘导数，不假设联合稳态或双场平衡密度。

## 3. 四个端点的有理证书

[核验脚本](check_pair.py)在 $x$ 上取 192 个等宽壳，略去首壳。其余各壳按脚本 shell_test 的有理数取 $\omega,d$。在 $r=1.04,H=1.4$ 的中点表达式上选取测试参数，此选择不限制实际矩。将 (3) 的右侧记作 $L(r,H)$。每壳乘 $x^2$ 后均为至多六次多项式，积分逐壳向下舍入。$L$ 关于 $r$ 凹，关于 $H$ 仿射。[脚本](check_pair.py)核验 $\{1.04,12\}\times\{0,2.8\}$ 四个角，给出
$$
 \langle W\rangle-6\beta
 =\tfrac23(z_A+r/2-6\beta)
 \ge\tfrac23(L(r,H)+r/2-6\cdot.234)>.0426 .
$$
这里 $.0426$ 是按脚本打印值从有理界再次向下取整。

## 4. 转到反射噪声及任意路径事件

反设 (1) 失败，沿 $T,R\to\infty$ 取事件概率为 $\exp[-o(VT)]$ 的序列。对此事件条件化，按照[占有证明](OCCUPATION_ZH.md)第 1 节给原 Brownian 运动加入适应漂移。若两噪声的关系为 $d\mathcal W'=O_t d\mathcal W$，其中 $O_t=I$ 或割线反射矩阵，两个物理控制是 $F,O_t F$，满足 $E\int\|F\|^2dt=o(T)$。在每个重置块上，两份参考解都使用**同一个**新 Brownian 运动，分别从当前两初值出发。第二个差的附加扩散为 $\sqrt{2/V}(O_t-I)$。因 $\|O_t-I\|_{\rm HS}^2\le4$，平方度量的 Itô 漂移只多 $O(1/V)$。同一 Gronwall 计算给两份差的四矩积分之和至多
$$
 C_{H_0}\left[E\int\|F\|^2dt+T/V\right]
$$
（记 $H_0$ 为块长）。选块长充分慢地发散，使右侧为 $o(T)$。丢掉占比趋零的首段和末块，参考解的联合矩适用前述同噪长窗，故保留段的 $W$ 均值极限超过 $6\beta+.0426$。丢掉部分 $W\ge0$，与事件定义矛盾。这一步也允许任意可预测正交变换，条件是 $\sup_t\|O_t-I\|_{\rm HS}^2=o(V)$ 有确定的统一上界。
