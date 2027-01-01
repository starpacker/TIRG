# 从已有的等时统计量包围原双帧增量与最优预测

[原稳态双帧率](../../collective_0101/analysis/RAW_ZH.md)的记号下，设
$x=q,\ Y=X-q,\ S=H(Y^2)$，其中 $H$ 是原球除零模外的正交投影。
记 $A=\int Y^2,\ C=\int Y^3,\ B=\|S\|^2,\ G=\|\nabla Y\|^2,\ Z=A+q^2$，$b_q$ 为原零模漂移。以下为**每个固定盒、连续真稳态下的总体公式**。给定任意固定的两个同帧函数 $d(Y),e(Y)$ 预测 $q,q^2$，允许两者各自拟合。所需期望假设有限。写
$$
 L=V E(q-d)^2,\quad t=V E b_q^2,\quad k=-V E[(q-d)b_q],\qquad
 r=E Z/6-\beta,
$$
$$
 J= E\left[(Z/6-\beta)^2+(B+4qC+4q^2 A)/36\right],\qquad
 I_+=(r+\sqrt J)/2,\quad I_-=1/L+\frac{(r-k/L)^2}{t-k^2/L}.
$$
最后分母为零时略去该分式。定义 $u=q-d,\ w=q^2-e$，令
$$
 T_*=V E[B u^2+2C uw+A w^2]/36 .
$$
有不需要未知稳定常数的界
$$
 \boxed{\begin{array}{c}
 1/I_+\le H_{\{0\}}\le L,\qquad
 \chi-L\le P_{\{0\}}^{\rm snap}\le\chi-1/I_+,\\
 0\le\Delta_{\{0\}}\le T_*+2r-2I_- .
 \end{array}}                                                     \tag{1}
$$
第二行的上界是时间方向增量的上包。它允许用同一张快照上观测的多个矩来估计，完全没有用总 EPR 代替增量。

## 1. 两个方向的 Fisher 控制

令 $s_q=\partial_q\log\rho$，$I=D E s_q^2$。对零模终点平移用[原热得分分部](../phases/TERMINAL_ZH.md)，在长度 $h$ 的末窗取 $\theta(t)=\sinh(\omega t)/\sinh(\omega h)$。由于起点在平稳律，$\partial_q b=\beta-P_{\rm ball} X^2/6$ 且
$\|H X^2\|^2=B+4q C+4q^2 A$，取终点条件期望再用 Jensen，令 $h\to\infty$ 给
$$
 I\le (\omega^2+2r\omega+J)/(4\omega) .
$$
只需在每个盒取 $\omega=\sqrt J$，得到 $I\le I_+$。反向将 $-s_q/\sqrt V$ 投向 $\sqrt V(q-d)$、$\sqrt V(-b_q)$ 的线性包。两个内积分部得到 $1,r$，两向量的 Gram 元为 $L,k,t$。先取第一列再正交化第二列，得 $I\ge I_-$。对只依赖 $Y$ 的项，$\int s_q\rho\,dq=0$，不要求预测器有导数。同理对真实条件均值有 $H_{\{0\}}\ge 1/I$。最优性与全方差得首行。

## 2. 向量漂移的实际平方误差

原式准确给出 $Hb(X)=Hb(Y)-(q S+q^2Y)/6$。用 $Hb(Y)-(dS+eY)/6$ 作整场向量预测，则 $V$ 乘平方风险恰为 $T_*$，因为 $\langle S,Y\rangle=C$。由条件期望最优性及[原双帧式 (5)](../../collective_0101/analysis/RAW_ZH.md)，
$$
 \Delta_{\{0\}}=V E\|(Hb)^\circ\|^2+2r-2I-D F_c
 \le T_*+2r-2I_- .
$$
$F_c$ 是非负的条件 Fisher 余项。此处的 $T_*$ 需要原尖球内的 $B$，未用全部四矩代替。

## 3. 一次删除完整七维块

用 $X_{1}$ 表示含六个实第一壳坐标的向量。对第一壳沿用末窗平移，完整简并壳求和时梯度交叉项消失，去掉投影只增大平方。令
$$
 r_1=r+9/R^2,\qquad
 J_1=r_1^2+\frac{E\int X^4-(E Z)^2}{36}+\frac{4a^2 E G}{3R^2}.
$$
由[原终端得分公式](https://github.com/starpacker/TIRG/blob/06673cf582914e4674a14a7e2ea4f3b54862b884/final_20261231/ANALYTIC_ASSIST/fixed_bias/BIAS_ZH.md)的同一计算，六个方向的平均 $D E s_i^2\le(r_1+\sqrt{J_1})/2$，每个方向对整组删除后的条件均值都可分部。由倒数凸性得
$$
 H_B\ge 1/I_++12/(r_1+\sqrt{J_1}),\qquad
 \chi_B-V E\|x-\widehat x(Y)\|^2\le P_B^{\rm snap}=\chi_B-H_B .
$$
此处 $Y$ 在最后一个式子表示删去整组的场，计算 $I_+$ 时仍用只去掉零模的矩。读入全场计算界，预测时不准读取被删部分。

## 4. 代入开发样本的限制

以上公式用总体期望。训练数据独立时可先固定训练出的函数。若把四个折视为随机选择一个预测器，投影论证在附加独立折号的空间也成立。档案上的实际交叉验证只是一组估计，各折之间存在训练重叠。用有限步长和有限时间样本均值替换真实期望后，(1) 的端点不再是有覆盖率保证的上下界。
