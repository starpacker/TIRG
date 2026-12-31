# 一个标量热噪声通道精确恢复原稳态涨落

**核心等式。** 在原零场 M1 的真实不变律 $\mu$ 中选同一个初态，让两份系统按完全相同的物理方程演化。在每一时刻，只把热噪声沿一个单位向量的分量换成独立的一维 Brownian 增量。方向根据第一份场的过去和预定的读出决定。两份边缘始终严格是原稳态过程，对任意有限盒、任意 $T>0$ 和归一实 Fourier 读出 $f(X)=\langle e,X\rangle$，存在显式选择使
$$
 \boxed{\qquad \frac{V}{2} E|f(X_T)-f(Y_T)|^2
      =\chi_e-V\operatorname{Var}_\mu(P_T f) .\qquad}                 \tag{1}
$$
这里 $\chi_e=V\operatorname{Var}_\mu f$，$P_t$ 为原半群。先对每盒送 $T\to\infty$，右端恰趋于 $\chi_e$。只改变两份系统**之间**的关联，无外场、无钳制、无轨迹倾斜。零模自动围绕当盒真实均值。以下证明还给出任意单个完整时序统计量和任意两点函数的版本。

## 1. 逐时选择与精确正交

沿用[原 M1](../new_hypo/SIGNED_PATH_ZH.md)的 $D=1/V,\ \beta=-\tau$，$W$ 为全模实 Brownian 运动。令 $X_0=Y_0\sim\mu$，独立于 $W$ 及额外的标量 Brownian 运动 $B$。第一份用 $W$。给任意实平方可积的路径统计量 $F=F(X_{[0,T]})$，在包含初态的原滤过中作鞅表示
$$
 F-E[F\mid X_0]=\int_0^T g_t^\top dW_t .
$$
取 $u_t=g_t/\|g_t\|$，在零处任取固定单位方向。第二份系统用
$$
 dW'_t=(I-u_tu_t^\top)dW_t+u_t\,dB_t .
$$
方向可预测，先解 $X$ 再解 $Y$，无需解含不连续反馈的联合隐式方程。$W'$ 在扩大的共同滤过中仍为标准 Brownian 运动，因其括号为 $I\,dt$，并与初态独立。任意给定 $X_0$ 的 $W'$ 路径的平方可积泛函都可用 $W'$ 积分和初态函数表示。该积分与 $\int g_t^\top dW_t$ 括号为零。于是
$$
 E[F(X)\mid X_0,Y_{[0,T]}]=E[F(X)\mid X_0].                       \tag{2}
$$
这里是条件均值，通常不要求独立。若 $F$ 是事件指示函数，则该事件给定起点后确与整条第二路径独立。

对任一实平方可积路径测试 $J$，有
$$
 E[F(X)J(Y)]=E[E(F\mid X_0)E(J\mid X_0)] .
$$
特别地，令 $J=F$，得
$$
 \tfrac12 E|F(X)-F(Y)|^2=E\operatorname{Var}(F\mid X_0).            \tag{3}
$$
当 $F=f(X_T)$ 时，$g_t=\sqrt{2D}\,\partial P_{T-t} f(X_t)$，故 (1) 成立。完整半群把真实噪声、主动驱动和任意次数非线性反馈全部保留。恒等式没有对随机切向取绝对值上界。

## 2. 等价的静态判定和任意时滞

设 $\mathcal A$ 包含上述一切可预测单位方向，允许由过去两份记录决定，只取两解存在的耦合。定义
$$
 G_e=\sup_{T>0,u\in\mathcal A} V E|\langle e,X_T-Y_T\rangle|^2 .
$$
则
$$
                  2\chi_e\le G_e\le4\chi_e .                         \tag{4}
$$
下界用 (1) 和每个固定盒的中心化半群收敛，上界由两个原稳态边缘的三角不等式。若只取第 1 节为 $f$ 指定的 $u^{(T)}$，上确界精确为 $2\chi_e$。体积一致地排除或构造**该读出**的秩一噪声放大，和排除或构造真实静态易感度发散等价。全场距离增大本身只能给必要条件。

令 $F=f(X_{T+h})$，$J=j(X_T)$，方向按 $F$ 选。由 (2) 直接得到
$$
 E[(f(X_{T+h})-f(Y_{T+h}))j(Y_T)]
   =\operatorname{Cov}_\mu(P_{T+h}f,P_T j)
        -\operatorname{Cov}_\mu(f(X_h),j(X_0)).                      \tag{5}
$$
所以固定盒送 $T\to\infty$ 后，单向交叉式可精确恢复有号滞后，连同时间顺序。对 $J=j(X_{T+h})$ 亦可同样取任一等时观测。例如 $f$ 取零模，选择一次方向，改变 $j$ 即可分别读出 $q,\int X^3,\int|\nabla X|^2$ 与 $q$ 的真协方差，而无须分别耦合这三个源。

## 3. 原稳态整窗涨落

任意 $L>0$，取 $F=L^{-1}\int_T^{T+L} f(X_s)ds$。此时
$$
 g_t=\frac{\sqrt{2D}}{L}\int_{\max(T,t)}^{T+L}
                     \partial P_{s-t} f(X_t)ds
 \quad (0\le t\le T+L).
$$
由 (3) 和 Jensen，
$$
 \frac1L\int_T^{T+L}V E|\langle e,X_s-Y_s\rangle|^2ds
 \ge 2V\operatorname{Var}_\mu(F)-2V\operatorname{Var}_\mu(E[F\mid X_0]).
                                                                    \tag{6}
$$
固定盒和 $L$ 后，最后一项可由延长共同初态以来的时间 $T$ 任意减小，因为 $E[F\mid X_0]=P_T(L^{-1}\int_0^L P_s f\,ds)$。若 $[0,L]$ 内真实自相关始终至少为等时方差的一半，则 $V\operatorname{Var}_\mu F\ge\chi_e/2$。所以有慢化的发散族还必须允许同一通道在相应长窗产生持续的均方放大。

## 4. 留给物理方程的限制

给定初态，差 $\Delta=X-Y$ 的驱动仅有 $\sqrt{2D}u_t(u_t^\top dW_t-dB_t)$。任意时刻的协方差迹恰为 $4D$，与盒内热模总数无关。记 $M=(I-.12K)^{-1}$，由 [R153](https://github.com/starpacker/TIRG/blob/9a5fe32218ff07c0ac9603591d84b199d1927b95/final_20261231/ROUND_153_SIGN_CONTROLLED_LOW_SCHUR/REPORT.md) 的割线配方，
$$
 \frac{d}{dt}\frac V2 E\|\Delta_t\|_M^2
 \le \beta V E\|\Delta_t\|_M^2+\frac{2}{.88}.
$$
因此任何有界时段都无法单独产生发散。这个估计允许大时间增益，(1)–(6) 也没有直接给出它的上限。优势是接下来可在**两个始终处于真实稳态的边缘**上检查零初距、输入功率仅 $4/V$ 的有限振幅差方程，不必使用由罕见路径支配的末态导数上界。
