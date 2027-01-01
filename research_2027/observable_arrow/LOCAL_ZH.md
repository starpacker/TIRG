# 三维原标量场的两个原始读数

同位置的时间偶二阶矩给出总耗散密度。先在一点读一个标量、再在近旁读一个标量，时间奇三阶矩也给出它，并直接区分影片正反。两条公式均保留原非线性与固定驱动。以下用总体期望或重复的平稳记录。

## 设置与结论

球截断 $P$ 保留物理波数 $|k|\le1$，$K=-\Delta$，边长 $2\pi R$，$N$ 个实模，空间平均归一，$D=1/V=R^{-3}$。原三维 M1 零外场稳态满足
$$
 dX=b\,dt+\sqrt{2D}\,dW,\quad
 b=(\beta-9K)X-PX^3/18+B,\qquad B=aP|\nabla X|^2,\quad a=.18\sqrt3 .
$$
取 $0\le\beta\le.234$，包括 $\beta=.15625,.234$，$R$ 充分大。令 $v=b-D\partial\log\rho$，$s=E\|v\|^2=\dot{\mathcal S}/V$。下用[全路径耗散界 R143](https://github.com/starpacker/TIRG/blob/9d95687a538293ae51cdd1ea1bcab27d576c8dd6/final_20261231/ROUND_143_EXPLICIT_EPR_VOLUME/REPORT_ZH.md)的 $s>s_*=2.4\times10^{-9}$。这里计算总熵产生率，未扣除正则背景。

取第一轴与物理距离 $r$。每次只记录
$$
 Y=X_0(0)+\xi,\qquad Z=X_h(r e_1)+\zeta .
$$
噪声与过程及彼此独立，同分布、中心、方差 $\sigma^2$、有限四矩。设 $C(t)=E[X_0(0)X_t(0)]$，$F(h,r)=E[ZY^2-YZ^2]$。在原空间、时间单位下
$$
 \boxed{\begin{aligned}
 s&=-C''(0+)+9D\,\operatorname{tr}K-\beta DN+(DN/6)C(0),\\
 s&=(3a/2)\,\partial_r^2\partial_h F(0+,0),\\
 F(h,r)&= h r^2 s/(3a)+O(hr^4+h^2).
 \end{aligned}}                                                     \tag{1}
$$
误差常数对上述盒和质量一致。于是存在充分小但固定的 $r>0$，再取充分小但固定的 $h>0$，两标量的正放和倒放 KL 有体积无关的严格正下界。未给出工程帧距或所需样本数的实用常数。

## 关键的空间消元

噪声修正项的期望为 $\sigma^2 E[X_h-X_0]=0$。由平移及空间反演，
$$
 F(t,r)=E[\langle X_t,G_r(X_0)\rangle-\langle X_0,G_r(X_t)\rangle],
 \qquad G_r(X)=P\,\tfrac12(T_r+T_{-r})X^2 ,
$$
其中 $T_r$ 沿第一轴平移 $r$。令 $A_G$ 为右边换成任意充分正则 $G$ 的值。由稳态分部
$$
 A'_G(0+)=2E\langle v,G\rangle ,\qquad E\langle v,\partial U\rangle=0 .
$$
后式来自 $\partial\cdot(\rho v)=0$。以下均可先截断，在各有限盒用多项式矩和有限 Fisher 信息取极限。取 $U=\int X^3/3$ 得 $E\langle v,X^2\rangle=0$。再取 $U=\int X|\nabla X|^2$，其场梯度为 $P(2XKX-|\nabla X|^2)$。由 $K X^2=2X K X-2|\nabla X|^2$ 得
$$
 E\langle v,K X^2\rangle=-E\langle v,|\nabla X|^2\rangle=-s/a .          \tag{2}
$$
最后一步用 $b-B$ 为势梯度，以及 $E\langle v,b\rangle=s$。由三轴置换对称性得到
$\partial_r^2 A'_{G_r}(0+)|_{r=0}=2s/(3a)$。展开平移余弦，频率由 $P$ 限于 1，四阶余项在均方范数中由 $Cr^4(E\int X^4)^{1/2}$ 控制。这解释了间距的平方和正号。两个测点都只需读取场本身。

## 时间余项与时间偶读法

用[真实轨道估计](../growth_0101/gradient/NOLOG_ZH.md)、[稳态矩](../growth_0101/gradient/GAMMA_ZH.md)和[共同度量的短时流界](../growth_0101/analysis/SPEED_ZH.md)第 1 节。在 $0<t\le1$ 上
$$
 E\|b_t-b_0\|^2\le Ct,\quad E\|X_t-X_0\|_4^4\le Ct^2,\quad
 E(\|b\|^2+\|X\|_4^4)+D E\|\partial b\|_{\rm HS}^2\le C,\quad
 \|J_t\|_{\rm op}\le C ,
$$
$J_t$ 为对初态的流导数。没有用深质量点的混合或谱隙。对 $G=G_r$，由平移、投影收缩及 Cauchy 有 $E\|G_t-G_0\|^2\le Ct$。由基函数逐点平方和 $N$，也有 $D E\|\partial G\|_{\rm HS}^2\le4DN E\|X\|^2\le C$。两项对 $G=b$ 同样成立。对 $\partial_r^2G_r$ 仍成立，因其附加乘子有界。

令 $P_t$ 是过程半群。由 $J_t-I=\int_0^t(\partial b)_u J_u\,du$，有 $D E\|J_t-I\|_{\rm HS}^2\le Ct^2$。因此
$$
 D E[\operatorname{div} P_t G-\operatorname{div}G]
 =D E\operatorname{tr}[(\partial G)_t(J_t-I)]=O(t).
$$
均为场坐标的导数。有限维下可先用光滑截断，流导数和上述平方可积界保证分部成立。对 $\langle X,P_tG\rangle$ 用生成元乘积法则并取平稳期望，
$$
 A_G'(t)=E[\langle G_0,b_t\rangle+\langle b_0,G_t\rangle]+2D E\operatorname{div}P_tG.
$$
前两项的和相对零时的改变量恰为 $-E\langle G_t-G_0,b_t-b_0\rangle=O(t)$。这就证明 (1) 的时间误差，对二阶空间导数也成立。

由平移，$C(t)=E\langle X_0,X_t\rangle$，$C'(0+)=-DN$。同一乘积法则给
$$
 C''(t)=-E\langle b_0,b_t\rangle-2D E\operatorname{div}P_t b=C''(0+)+O(t).
$$
第一项用平稳二阶增量。稳态得分恒等式给 $s=E\|b\|^2+D E\operatorname{div} b$。又 $\sum_j e_j(x)^2=N$ 和 $\sum_j e_j\nabla e_j=0$，故主动项散度严格为零，
$$
 \operatorname{div} b=\beta N-9\operatorname{tr}K-(N/6)\|X\|^2 .
$$
代入得到 (1) 第一式。该式需要已知漂移的散度、噪声、截止及时钟。即使只保存同点读数的无序对，也能推断 $s$。未断言同点的有序电影严格可逆。

## 在有限数据中区分方向与测量大小

**固定双点判别。** 先选 $0<r\le r_0$，再取 $0<h\le c_0r^2$，使 (1) 末行两项误差各至多 $hr^2 s_*/(12a)$。于是 $E W\ge m=hr^2s_*/(6a)$，其中 $W=ZY^2-YZ^2$。倒放使期望变号。交换两个读数即为该相机的反向过程，因空间变换 $x\mapsto r e_1-x$ 维持场律。由平移和四矩 $E|W|^{4/3}\le C$。在 $\pm M$ 截断 $W$，取 $M=(2C/m)^3$，期望损失至多 $m/2$，二矩至多 $C M^{2/3}$。对正反密度差写成平方根差乘平方根和，Cauchy 给
$$
 D_{\rm KL}(p\Vert q)\ge\int(\sqrt p-\sqrt q)^2\ge c\,m^4 .
$$
可用 $p+q$ 作支配测度。样本均值检验用 $O(m^{-4})$ 次独立记录足够达到固定错误率。该幂次只给上界。

**时间偶估计。** 同点 $r=0$，取
$$
 \frac{(Z-Y)^2-2\sigma^2-2DN h}{h^2}
 +9D\operatorname{tr}K-\beta DN+\frac{DN}{6}\left(\frac{Y^2+Z^2}{2}-\sigma^2\right).
$$
偏差 $O(h)$，方差 $O(h^{-4})$。取 $h$ 为 $\epsilon$ 的充分小固定倍数，$O(\epsilon^{-6})$ 条独立记录足够达到固定置信度的绝对误差 $\epsilon$。

**时间奇估计。** 可去掉空间差分偏差。每条记录先独立抽 $n\ge0$，概率为 $p_0=1/3,\ p_n=4/(\pi^2 n^2)$（$n>0$），取 $r=n\pi$ 按盒周期折回。因为 $F(h,r)$ 是频带在 $[-1,1]$ 内的偶三角多项式，用
$$
 \omega^2=\frac13+\frac4{\pi^2}\sum_{n\ge1}\frac{(-1)^n}{n^2}\cos(n\pi\omega)
 \quad (|\omega|\le1)
$$
逐频率重建，得 $E[(-1)^{n+1}W]=\partial_r^2 F(h,0)$。故有号均值乘 $3a/(2h)$ 的偏差为 $O(h)$。把有号读数截在 $M\asymp(\epsilon h)^{-3}$，由上述四矩法，取 $h\asymp\epsilon$，$O(\epsilon^{-8})$ 次足够。若另有六矩一致有界，直接取均值只需 $O(\epsilon^{-4})$ 次。不能据此比较两种估计器的最优性。

该抽样的未折回距离均值发散。要限制其成本，可将 $\omega^2$ 在 $[-1,1]$ 外光滑延拓成支撑于 $(-2,2)$ 的偶函数，再作周期 4 的余弦展开 $\sum_{n\ge0}c_n\cos(n\pi\omega/2)$。取距离 $n\pi/2$、概率 $|c_n|/\sum |c_j|$、权重 $-\operatorname{sign}(c_n)\sum |c_j|$ 即可，所有固定阶距离矩都有限。判别方向本身只用上文一个固定间距。

[代数核验](check_local.py)检查能量变分、各向平均、平移采样和时间符号。结论依赖具体漂移及稳态先验，未测量临界指数。
