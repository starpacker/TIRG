# 无条件的复频响应圆盘和短时阶跃正性

原三维 M1、固定 $a=.18\sqrt3$、尖球、零外场、$0\le\beta=-\tau\le .234$。延续[两次平移证明](CENTERED_ZH.md)及[混合梯度证明](MIXED_ZH.md)。所有结论对充分大盒成立，无临界标度、时钟、FDT 或隐流假设。没有进行新物理积分。

写 $u_t=\partial P_t q$，$F_t=E\int u_t,\ A_t=E\int u_t|\nabla X|^2$，$F(\zeta),A(\zeta)$ 为相应因果 Laplace 变换，$\zeta$ 可为复数，$q=\int X$。特别 $F(0)=R_F,\ A(0)=R_a$。设 $z=E\int X^2$。

**定理。** 存在每盒、每质量一个实数 $.39<c_0<.5$，对整个闭半平面 $\Re\zeta\ge\beta$ 同时有
$$
\begin{gathered}
 F(\zeta)\ne0,\qquad \boxed{\quad
       |A(\zeta)/F(\zeta)-c_0|\le c_0/2 .\quad}                 \tag{1}\\
 H(\zeta)=1/F(\zeta)-(\zeta-\beta),\qquad
 \Re H(\zeta)\ge1/16,\qquad |H(\zeta)-z/9|\le z/9 .            \tag{2}
\end{gathered}
$$
两响应在此域相位差不超过 $\pi/6$。在实轴 $\zeta\ge\beta$，
$$
 F(\zeta)\ \ge\frac1{\zeta-\beta+2z/9},
 \qquad A(\zeta)>.195 F(\zeta).
$$
在固定 .234、.15625 取折扣等于质量幅度，均有 $F(\beta)>.625,\ A(\beta)>.12$。**零裸质量**处可直接取无折扣，得到
$$
 \boxed{1<R_F\le16,\qquad .195R_F<R_a<.75R_F.}                \tag{3}
$$
在全质量窗还有对原无折扣阶跃响应的界
$$
 0<T\le1.2\quad\Longrightarrow\quad
 \int_0^T F_tdt>.4T,\qquad \int_0^T A_tdt>.01T .               \tag{4}
$$
式 (4) 没有断言每个时刻 $A_t>0$。对固定正 $\beta$，零频 $\zeta=0$ 在闭半平面之外，不能用 (1) 直接排除其静态相消。

## 1. 外场响应的倒数

空间归一化，$M=I-sK,\ K=-\Delta,\ s=1/4,\ C=1/8$。以下复数平方项均用 Hermitian 内积。设 $n_R=DN,\ D=R^{-3}$。由[逐时热梯度](../fixed_bias/THERMAL_ZH.md)和[径向平衡](../fixed_bias/BIAS_ZH.md)
$$
 G=E\|\nabla X\|^2>.3459,\qquad z^2+(162-81a^2/4)G
    \le 18n_R+18\beta z .
$$
后式用 $9a\sqrt{(Q-z^2)G}\le Q-z^2+81a^2 G/4$，$Q=E\int X^4$。充分大盒有 $G<.5,\ z<7.2$，$\beta=0$ 时 $z<4.5$。

先取 $u=\partial(\zeta-L)^{-1}(q-Eq)$，$F=E\int u$，$\delta=\Re\zeta-\beta\ge0$，并令
$$
 M_u=E\langle u,Mu\rangle,\quad
 Y=u\nabla X-(6a/s)\nabla Mu,\quad
 p=(1-s)(9-6a^2(1-s)/s).
$$
对实数 f 写
$$
 \mathcal E_f(u)=
 D E\|\partial u\|_{M,{\rm HS}}^2+
 C E\|P[X(u-fF)]\|^2+
 \tfrac{s}{6}E\|Y\|^2+pE\|\nabla u\|^2 .
$$
由混合梯度证明的配方，这次先合并质量与 $\Re\zeta$，得
$$
 \mathcal E_0(u)+\delta M_u\le\Re F,\qquad
 E\int X^2u=6[1-(\zeta-\beta)F].                               \tag{5}
$$
若 $F=0$，第一式给 $P(Xu)=0$，与第二式矛盾。又 $M_u\ge|F|^2$，故
$$
 \frac{36C}z|H|^2\le \frac{\mathcal E_0(u)}{|F|^2}\le\Re H .
$$
这给 (2) 的圆盘。取 $\mathcal S=-D\partial\log\rho$ 为实际稳态得分的负 D 倍，$\bar k=\operatorname{tr}K/N$。用全 Fisher 迹及分部
$$
 n_R F= E\langle \mathcal S,Xu\rangle
       -D\sum_i E\langle Xe_i,\partial_i u\rangle ,
 \qquad
 |F|^2\le\frac{(9\bar k+z/6-\beta)/C+z/(1-s)}{n_R}\mathcal E_0(u)
 \le16\mathcal E_0(u).
$$
用了 $\bar k<.61,\ n_R>4$，及 $\mathcal S$ 在保留空间内。这给 $\Re H\ge1/16$。

## 2. 消掉输入源的能量恒等式

令 $f=1/(12C)=2/3$。由 (5) 中两个式子同时代入而得
$$
 \mathcal E_f(u)+\delta(M_u-|F|^2)\le C f^2 z |F|^2 .            \tag{6}
$$
此步消去了 $\Re F$。同样，若
$\dot u=(L+Db_{\rm drift}^*)u+\xi(t)e_0$，$\xi$ 任意复标量输入，$F=E\int u,\ A=E\int u|\nabla X|^2$，则
$$
 \mathcal E_f(u)+\tfrac12(\tfrac d{dt}-2\beta)(M_u-|F|^2)
 \le C f^2 z |F|^2.
$$
确实，源项变成 $\Re(\bar F\xi)-\dot M_u/2$，零模式变成 $E\int X^2u=6(\beta F+\xi-\dot F)$。若初始 $u$ 为确定空间常数，端点 $M_u-|F|^2$ 从零开始且总非负。因此 (6) 去掉非负项后也适用于在 $[0,T]$ 上按 $e^{-2\beta t}$ 积分的形式。

## 3. 一个不需要输入相位的对偶代价

取[脚本](check_disk.py)中参数，$\eta=1-\lambda$。令
$$
 c_0=(1-\eta f)g+\eta f G,\qquad
 g=D\sum_i k_i d_i .
$$
$g>.419,\ g<.5,\ \eta f<.32$，因此 $.39<c_0<.5$。采用前两篇的 $U,Z=X-U,B_X=P(X^2-z)$。令
$$
 B'=B_X-2jU,\qquad
 \mathcal D=-\eta K B'/2+\lambda(6a/s)KMZ .
$$
此时只作一次得分平移，令前篇 $\theta=r=0$。对任意场向量 u 都有精确式
$$
\begin{split}
 A-c_0 F
 &=D\sum_i d_i E\langle \eta k_i(X-j)e_i+\lambda\nabla X\cdot\nabla e_i,
                 \partial_i u\rangle\\
 &\quad+\eta E\langle KZ,P[X(u-fF)]\rangle
       +\lambda E\langle\nabla Z,Y\rangle
       + E\langle\mathcal D,u\rangle .
\end{split}                                                     \tag{7}
$$
所有左槽测试均为实向量。逐项是[混合梯度恒等式](MIXED_ZH.md) (3) 与得分分部，$\mathcal D$ 恒无空间常量分量。将四个槽做一次直和 Cauchy，记对偶平方代价为 $\mathcal J$，得
$$
 |A-c_0 F|^2\le\mathcal J\,\mathcal E_f(u).
$$
$\mathcal J$ 为四个测试分别在度量 $D M,C,s/6,pK$ 下的对偶范数平方和，第一槽含因子 $D d_i$。末槽只在非零模式取逆。取 $\theta=0$ 后混合梯度证明的 (4) 对 $k>0$ 原样成立，$k=0$ 左端取零。由于所有配对同步相乘，绝对值不损失末槽内部的有号交叉项。

脚本验证所有充分大盒有
$$
 \mathcal J+\ell^2 C f^2 z<2\ell c_0\cdot\tfrac12 .           \tag{8}
$$
这里明确复算接口。按[两次平移证明](CENTERED_ZH.md)式 (3)–(8) 处理四个槽，$\theta=r=0$，p 按本篇第 1 节，$D_*,E_*',W,q_*,U_*,K_*,T_*$ 和 Fisher 迹扣减不变。需上包的是 $\mathcal J+\ell^2 C f^2 z-2\ell c_0/2$，故对该文 (8) 作下列改动。

- $A_0$ 最后两行中删去全部 $\ell^2[\cdots]$ 和 $6\ell\eta\theta\beta$，把 $-2\ell(1-\eta f)g$ 改为 $-\ell(1-\eta f)g$。
- $A_1$ 仍有 $+\ell^2 Cf^2$，$A_2$ 不变，$A_3$ 中 $-2\ell\eta f$ 改成 $-\ell\eta f$。
- 用 $0<G<1/2$，$A_0$ 再加 $\max(A_3,0)/2$，去掉 $A_3 G$。

每行 $D_*+A_2<0$，$-(A_0-A_1^2/(4A_2))/(2\ell)>.0001$。各壳权在所在闭区间固定，内部质量按原证明的凸性核验两个端点。正余量保证返回充分大盒。用算术几何均值不等式，$\sqrt{\mathcal J C f^2 z}< c_0/2$，结合 (6) 即得 (1)。按时间积分还得到任意上述输入的估计
$$
 \int_0^T e^{-2\beta t}|A_t-c_0 F_t|^2\,dt
 \le(c_0/2)^2\int_0^T e^{-2\beta t}|F_t|^2\,dt .               \tag{9}
$$

## 4. 回到原无折扣短时阶跃

取真实脉冲，记 $P(t)=e^{-\beta t}F_t,\ Q(t)=e^{-\beta t}A_t$，本节字母 P 不指投影。由 (5) 的时域版本，不平移时
$$
 \int_0^T |P'(t)|^2\,dt
 \le\frac{z}{72C}(1-P(T)^2),\qquad |P(T)|\le1 .
$$
这是因为 $P'=-e^{-\beta t}E\int X^2u_t/6$，且初始度量为 1。由 $P(0)=1$、时间 Cauchy 与 $z/(72C)<.8$ 有
$$
 P(t)\ge (1-.8t)/(1+.8t).
$$
故 $T\le1.2$ 时 $P(t)>0$，其区间均值 $x$ 至少 $2\log(1+.8T)/(.8T)-1>.4$。再用 (9)、$P^2\le P$ 与区间内 $e^{2\beta t}$ 的均值小于 1.35，
$$
 \frac1T\int_0^T A_t\,dt
 \ge c_0[x-\tfrac12\sqrt{1.35x}]>.01 .
$$
这给出 (4)，只使用真实半群。对长时间的静态积分，(9) 在固定正质量幅度处有指数权，不能将权去掉。
