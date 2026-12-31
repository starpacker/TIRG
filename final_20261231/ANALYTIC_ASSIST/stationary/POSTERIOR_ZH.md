# 原稳态易感度等于擦掉一维热噪声后最大的条件方差

[一维置换](ONE_NOISE_ZH.md)可改成正半定的条件协方差。这样只需一个原稳态过程，且未观察涨落的输入迹在整个时间轴上介于 1 与 2 之间。这给出真实非平衡态中主动项与三次力**联合配方**，偏度和雷诺型梯度项均包含在同一个等式内。

## 1. 精确的条件极值

记 $U_t=u_tu_t^\top$ 为适应原路径的秩一正交投影，$W'$ 为[前文](ONE_NOISE_ZH.md)的标量替换。改用可见记录
$$
 \mathcal G_t=\sigma(X_0,W'_{[0,t]}),\quad \widehat h_t=E[h_t\mid\mathcal G_t],
 \qquad m=\widehat X,\quad d=X-m,\quad C(y)=\widehat{d(y)^2}.
$$
$C$ 是局部条件方差，$C(y)$ 不等于全场条件协方差算子。定义
$$
 \Sigma=V\operatorname{Cov}_\mu X,\qquad
 K_t^U=V E[d_t d_t^\top],\qquad
 \mathcal E(t)=\operatorname{tr}K_t^U=V E\int C_t\,dy .
$$
其中 $dy$ 表示空间平均，$K=-\Delta$ 无时间下标时只表示物理 Laplacian 的负值。

**定理 1。** 对每一盒、每个 $T>0$，
$$
 0\preceq K_T^U\preceq\Sigma,\qquad
 \sup_U e^\top K_T^U e
   =\chi_e-V\operatorname{Var}_\mu(P_T f),\qquad
 \boxed{\ \sup_{T,U} e^\top K_T^U e=\chi_e\ },\quad f(X)=\langle e,X\rangle .
                                                                    \tag{1}
$$
证明只用全方差和 $\mathcal G_T$ 包含初态。对前文的 $u^{(T)}$，由条件正交式得到等号。更一般地，记 $M_t=P_{T-t} f(X_t)$，则
$$
 V E\operatorname{Var}(M_t\mid\mathcal G_t)=
 V[\operatorname{Var}_\mu(P_{T-t} f)-\operatorname{Var}_\mu(P_T f)] .
$$
因为同一个鞅从起点到任意中间时刻也与可见记录正交。对终点和给定任意测试 $j$，条件协方差乘 $V$ 取期望与真实 $V\operatorname{Cov}_\mu(f,j)$ 相差至多 $V\sqrt{\operatorname{Var}_\mu(P_T f)\operatorname{Var}_\mu j}$。

## 2. 真实条件能量方程

写 $R=\widehat U$，$0\preceq R\preceq I,\operatorname{tr}R=1$。给定 $\mathcal G_t$ 的真实均值满足
$$
 dm=\left[b(m)+P\left\{-m C/6-\widehat{d^3}/18+a\widehat{|\nabla d|^2}\right\}\right]dt
                  +\sqrt{2D}(I-R)dW' .                              \tag{2}
$$
事实上 $W'$ 是共同滤过的 Brownian 运动，未来增量不携带过去状态的附加信息。对 $\mathcal G$ 的投影中，原漂移取条件期望。原 $W$ 的投影鞅系数由与所有 $W'$ 可预测积分的等距配对给出 $\widehat{I-U}$。这就证明 (2)，未把 $d$ 假设成独立高斯量。固定盒上所用矩由原稳态多项式矩及 Jensen 控制。

对 $E(\|X\|^2-\|m\|^2)$ 用 Itô 等式，得到
$$
 \tfrac12\mathcal E'=p+\beta\mathcal E-\mathcal D,\qquad
 p=E\operatorname{tr}(2R-R^2)=2-E\operatorname{tr}R^2\in[1,2],
$$
$$
 \frac{\mathcal D}V=E\int \left[
  9|\nabla d|^2+\frac{3m^2d^2+3m d^3+d^4}{18}
  -a(Km)d^2-\tfrac a2 (Kd)d^2\right]dy .                            \tag{3}
$$
用到了 $E\langle d,b(X)\rangle$ 中 $d$ 带限、$\widehat d=0$、$2\int d\nabla m\cdot\nabla d=\int (K m)d^2$ 和 $2\int d|\nabla d|^2=\int (K d)d^2$。这里的 $p$ 包含擦掉方向本身不能由可见记录预测的影响，直接把它写成 1 通常有误。

**定理 2。** 令 $Z=d^2-C+\tfrac32 m d$，有完整的有号等式
$$
\boxed{\begin{aligned}
 \frac{\mathcal D}V= E\int\bigg[
 &9|\nabla d|^2-\frac{9a^2}{2}|Kd|^2
   +\frac{C^2}{18}-a(Km)C\\
 &+\frac{(Z-\tfrac92 a Kd)^2}{18}
   +\frac{(m d+9 a Kd)^2}{24}\bigg]dy .
\end{aligned}}                                                       \tag{4}
$$
展开平方，用 $\widehat d=\widehat{Kd}=0,\ \widehat{d^2}=C$ 即得。第一行梯度两项的空间积分至少为 $(9-9a^2/2)\|\nabla d\|^2$。全部偏度、条件中心场与未观察涨落的主动梯度交叉项均已算入。除去裸质量 $\beta$ 后，只有 $-a E\int (Km)C$ 在此式中保留独立的不定号。保留平方内的联合项对于决定净符号很重要。

## 3. 发散需要在整段时间内收支相抵

设 $\chi_e\to\infty$，用 (1) 在每盒选末时及其精确方向，使 $e^\top K_T^U e\ge\chi_e/2$。令 $s$ 为 $[0,T]$ 中 $\mathcal E$ 首次达到 $\chi_e/2$ 的时刻。则存在 $l\asymp\log\chi_e$，使 $I=[s-l,s]$ 上
$$
 \inf_I\mathcal E\ \ge c\sqrt{\chi_e},\qquad
 \fint_I\frac{\mathcal D(t)}{\mathcal E(t)}dt
        \le\beta+O(\chi_e^{-1/2}).                                 \tag{5}
$$
证明时先令 $\mathcal E_M=V E\|d\|_M^2$，$M=(I-.12K)^{-1}$。同一 Itô 计算给 $\mathcal E_M'/2=E\operatorname{tr}(M(2R-R^2))+V E\langle M d,b(X)-b(m)\rangle$。对 $X,m$ 用原割线耗散，故
$$
 \mathcal E\le\mathcal E_M\le\mathcal E/.88,\qquad
 \mathcal E_M'/2\le 2/.88+.234\mathcal E_M .
$$
从零初值积分得 $s\ge l=(\log\chi_e)/(4\cdot.234)$ 对充分大 $\chi_e$ 成立。由同一不等式从 $s$ 反推得第一项。对 (3) 除以 $\mathcal E$ 取时间平均，用 $\mathcal E(s)\ge\mathcal E(s-l)$ 即得第二项。这里只用发散本身，没有慢时钟的额外前提。

式 (5) 使持续增益必须出现在**真实可见噪声所诱导的条件分布**中。由 (4)，正平方、局部条件方差平方、热输入及条件均值的空间曲率都在同一分布中。即使假定曲率配对消失，也还要让其余正项超过 $\beta\mathcal E$ 才能排除发散。本篇不把条件分布任意放松为几个自由矩，也未证明实际比值有足够的统一正余量。
