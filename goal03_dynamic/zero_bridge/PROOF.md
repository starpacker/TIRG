# 均匀场的全部稳态方程与横向余项

原三维模型中，均匀场单独的稳态分部能精确消掉一个标量通道。但即使扣除**所有**仅依赖均匀场的稳态方程对分布所施加的约束，按剩余分布的整体二范数付费仍无法给当前静态余项定号。这个结论适用于下文明确的估计族，未确定相机 A 的物理符号。

## 1　从生成元分离均匀场和横向力

沿用 [原静态约化](../static_bridge/PROOF.md) 的同刻八次多项式 $T=T_h$，取实部并按立方群平均。$Y=X_0-.824,\ \phi=X_\perp,\ m=2.974,\ g=.02,\ q_k=m+K_k$。$\gamma$ 是比较 OU 高斯，$\mu$ 是真实主动稳态。写 $H_n(y)$ 为方差 $1/m$ 的首一 Hermite 多项式，$\Phi_S$ 为 Fourier Wick 单项式。对全场生成元 L 和任意标量函数 $\psi$ 有
$$
 L\psi(Y)=\psi''(Y)+[\overline B(Y)+V_\perp]\psi'(Y),
 \qquad \overline B(y)=E_\gamma[B_0\mid Y=y].
$$
令 $\beta=.824,\ a_k=gK_k-\beta/2$。按 [Wick 核](../static_bridge/gaussian.py) 的常数 bias 和线性 lin，
$$
 \overline B=-my+\mathrm{bias}+\mathrm{lin}\, y-\tfrac\beta2 H_2(y)-\tfrac16 H_3(y),
$$
$$
 V_\perp=\sum_{k\ne0}(a_k-y/2)\Phi_{\{k,-k\}}
 -\tfrac16\sum_{i+j+k=0;\ i,j,k\ne0}\Phi_{\{i,j,k\}}.
$$
最后是有序和。它同时含横向场的功率、梯度平方和局域三次力。设 $\mathcal P,\mathcal R$ 分别为无序非零反向对及无序零总动量非零三元组，共 61、1116 个。令 $w(S)=\prod_{x\in S}q_x^{-1}$，$d(S)=\prod_x m_x(S)!$ 为重数阶乘积。由独立高斯 Wick 正交性，
$$
 V(y)=E_\gamma[V_\perp^2\mid Y=y]
 =\sum_{S=\{k,-k\}\in\mathcal P}(2a_k-y)^2 w(S)
 +\sum_{S\in\mathcal R}w(S)/d(S)>.0594033.
$$

需要两个条件多项式
$$
 A(y)=E_\gamma[T\mid Y=y],\qquad
 C(y)=E_\gamma[T V_\perp\mid Y=y].
$$
[程序](kernel.py) 给出 [有理区间](kernel.json)。下表为 $10^{-6}$ 单位的 Hermite 系数近似。

| 行 | $H_0$ | $H_1$ | $H_2$ | $H_3$ |
|---|---:|---:|---:|---:|
| A | .809352 | 1.019364 | .878592 | 0 |
| C | −2.912736 | −11.235766 | −3.044149 | −2.079923 |

### 为何只需 774 个目标

可在对原四个外根作群平均前计算 A、C，因为与之配对的条件量均为立方不变量。把 [Wick 路径](../static_bridge/STEIN.md) 看作从四个外根出发，漂移顶点各自守恒母腿的动量，Wick 缩并只连接一对相反动量。一次缩并至多把两个不同连通分量合成一个。对有 n 个最终叶的项，两次漂移最多把总次从 4 提升至 8，故缩并不超过 $\lfloor(8-n)/2\rfloor$。每个分量都含一个或多个外根。只要还有至少两个分量，由原四根无非空真子集动量和为零，每个分量至少留一个非零叶。

* 无非零叶时至少三次缩并，只能有 0、1、2 个零叶。
* 最终有一对非零反向腿时至多附加 2 个零叶。若有零叶，则至少两个分量，两个非零动量均须为外根真子集和。
* 最终有三条非零腿时至少有两个分量，其中必有只含一条非零腿的分量。因此三动量中至少一个为真子集和。若再有至少两个零叶，三个动量全部是此类和。零叶达到四个时至少有四个分量，矛盾。

OU 和静态逆算子在 Wick 基下对角，不增加连通或缩并。由此外根真子集和的 10 个可能值已足以筛掉其余目标。[kernel.py](kernel.py) 复用 [固定点区间递推](../static_bridge/cert.py) 反向匹配全部 774 个目标。非零对、三组的系数进入 C 时分别乘 $(2a_k-y)w(S)$、$-w(S)$，再用 $yH_n=H_{n+1}+n H_{n-1}/m$。纯零项与旧表逐项检验相交。

## 2　真实稳态的标量消元

对任意适当的 b 取 $\psi'=b$，由 $\mu L\psi=0$ 精确得到
$$
 \mu[A+bV_\perp]=\mu[A-b'-\overline B b].
$$
普通四阶位移上端 [s](../free_mean/mixed.json) 给 $|\mu Y|\le s,\ |\mu Y^2-1/m|\le2s/\sqrt m+s^2$。直接付 $\mu A$ 的区间约为 $[.31079,1.30791]\times10^{-6}$。更精确的等式使用一维辅助势
$$
 F(y)=\int_0^y\overline B(r)dr,\quad \pi(dy)=e^{F(y)}dy/Z_1,\quad
 \theta=\pi A,\quad b(y)=e^{-F(y)}\int_{-\infty}^y(A(t)-\theta)e^{F(t)}dt.
$$
于是 $b'+\overline B b=A-\theta$ 且
$$
 \mu[A+bV_\perp]=\theta
 \in[.8143248752925405620362,.8143248752925405620672]\times10^{-6}.       \tag{1}
$$
这是对该组合的真实期望。没有把 $\pi$ 代为 Y 的物理边缘律。完整 $\mu T$ 仍要加 $\mu[T-A-bV_\perp]$。

$\overline B'\le-\kappa,\ \kappa>2.46644$。辅助一维扩散的同步导数不超过 $e^{-\kappa t}$，漂移唯一零点在 $(0,.05)$。设 $A=\sum A_jH_j$。从 0 出发，对到零点的平方距离应用 Itô 可得 $E|Y_t^0|\le .05+\sqrt{.05^2+1/\kappa}$。对以 y 起步者另加 $|y|e^{-\kappa t}$。故由 $b=-\int_0^\infty\partial_y P_t^\pi A\,dt$，
$$
 |b(y)|\le c_0+c_1|y|,\quad
 c_0=\frac{|A_1|+2|A_2|(.05+\sqrt{.05^2+1/\kappa})}{\kappa},\quad
 c_1=\frac{|A_2|}{\kappa}.
$$
上述半群解由强收缩、有限二阶矩和对多项式的导数界收敛，代入一阶方程后由多项式增长唯一性与积分解一致。$b'$ 也至多多项式增长，物理分部可先截断再由全阶稳态矩取极限。

[scalar.py](scalar.py) 得 $\|bV_\perp\|_{2,\gamma}\le c_0\sqrt{\gamma V}+c_1\sqrt{\gamma[Y^2V]}<.323354\times10^{-6}$。但 T 沿所有 $u(Y)V_\perp$ 的投影范数 $\sqrt{\gamma[C^2/V]}$ 至少为 $23.6017575\times10^{-6}$。后者只需取次数不超过 3、7、11 的 u，直接用 $(\gamma Cu)/\sqrt{\gamma Vu^2}$ 给下端。对 C 的各区间半宽另按 $\|H_j\|_2/\sqrt{\inf V}$ 扣减。因此 (1) 的消元后该横向投影依然至少为 $23.2784037\times10^{-6}$。此处范数并非真实期望误差。

### 一维积分的保护

[scalar.py](scalar.py) 在 $y=5z,\ |z|\le1$ 写 $\exp(F(5z))=\sum p_n z^n$。取 $p_0=1$，$n p_n=\sum_{j=1}^4 5^j \overline B_{j-1} p_{n-j}$，分母 $10^{110}$ 每次作上下端点更新。取 $r=3/2$，N 以后系数绝对和不超过
$$
 r^{-N-1}3^{\left\lceil\sum_{j=1}^4 5^j|\overline B_{j-1}|r^j/j\right\rceil}.
$$
在对称区间按幂次精确积分。在 $\pm5$ 之外用 F 的两条切线上包，指数积分后的整数矩直接取有理数，常数 $e^{F(\pm5)}$ 用 $e^{-F(\pm5)}$ 的正项下端取倒数。$Z_1$ 用 1100 阶，下节 $Z_2$ 用 2100 阶。

## 3　把全部标量约束先投影出去

以下限定一种误差计价。若 $r_\mu=d\mu/d\gamma-1$ 无有限二范数，则任何减去有限二范数函数后的此类全局价格都不可用。否则设 $\mathcal M$ 为中心化的 $L\psi(Y)$ 在 $L^2(\gamma)$ 中的闭线性张成，取所有适用两律分部的光滑标量函数。包括紧支撑函数和多项式。定义 $\mathcal V=\{a(Y)+u(Y)V_\perp\}$ 的二范闭包，则 $\mathcal M\subset\mathcal V$。写
$$
 r_0= \frac{e^{F(Y)+mY^2/2}\sqrt{2\pi/m}}{Z_1}-1 .
$$
这是辅助测度 $\pi\times\gamma_\perp$ 相对于 $\gamma$ 的密度减 1。此测度也满足全部标量稳态方程，故 $\Pi_\mathcal M r_\mu=\Pi_\mathcal M r_0=:r_*$。这一步允许把全部这些占用作为已知量，完全移出余项。

[affine.py](affine.py) 以 $Z_2=\int e^{2F(y)+my^2/2}dy$ 得 $\|r_0\|^2=Z_2\sqrt{2\pi/m}/Z_1^2-1$，指数二阶导数至多 $-2\kappa+m<0$。圆周率上端由 Machin 公式的两条交错级数给出。对 $\psi_i(y)=y^i,\ i=1,\ldots,8$，记 $d_i=\psi_i''+\overline B\psi_i'$，$g_i=\gamma d_i$，
$$
 G_{ij}=\gamma[d_i d_j+V\psi_i'\psi_j']-g_i g_j.
$$
任意满足标量稳态方程的密度差在这八维的投影范数平方为 $g^\top G^{-1}g$。有理消元得 $\|r_0\|<.06182821$，$\|r_*\|>.06138063$，因此 $\|r_0-r_*\|<.00742598$。这个差仅在 $\mathcal V$ 内。由
$$
 \|\Pi_\mathcal V(T-\gamma T)\|^2
 =\operatorname{Var}_\gamma A+\gamma(C^2/V)
 \le\operatorname{Var}_\gamma A+\gamma(C^2)/\inf V
$$
得到
$$
 |\gamma T+\langle r_*,T\rangle_\gamma-\theta|<.22399103\times10^{-6}.
$$
另一方面，[五个 H 轨道](../static_bridge/STEIN.md) 各含四条非零腿，而 $\mathcal V$ 中至多三条，Wick 正交给
$$
 \|(I-\Pi_\mathcal M)(T-\gamma T)\|_{2,\gamma}\ge58.2167647\times10^{-6}.
$$
因此即使把 [当前未计动态误差](../free_mean/account.json) 设为零，取 $\delta=.919247048812473709\times10^{-6}$，要使
$$
 \delta+\gamma T+\langle r_*,T\rangle
   -\sigma_\perp\|(I-\Pi_\mathcal M)(T-\gamma T)\|_{2,\gamma}>0
$$
也必须 $\sigma_\perp<.033625417$。这里 $\sigma_\perp$ 须上包 $\|r_\mu-r_*\|$。对任何额外的标量 $L\psi(Y)$，已知中心与投影外余项都不变。此必要数值由上述特定估计推出。

## 4　非零模给出的占用下限

单独构造稳态试探函数 f。先对全体 44 个非零三模轨道测试，再加入 9 个非零反向对轨道分别附加 0、1、2 条零腿，以及每个反向对的自身二重积所对应的 Wick 轨道，共 80 个。令 $q_f=Lf-\gamma Lf$。在 [test.py](test.py) 中以有理数逐系数强制
$$
 E_\gamma[q_f\mid Y]=0,\qquad E_\gamma[q_f V_\perp\mid Y]=0 .
$$
因此 $q_f$ 与整个 $\mathcal V$ 正交。由 $\mu Lf=0$，
$$
 \|r_\mu-r_*\|_{2,\gamma}\ \ge\
 \frac{|\gamma Lf|}{\sqrt{\operatorname{Var}_\gamma Lf}} .
$$
[44 项](orthogonal.json) 的下端仅 $.00606367$，不足以作判断。[80 项](orthogonal_large.json) 严格给 $.0379535764$ 以上，超过第 3 节必要上端。这已允许使用全部标量稳态方程。下限本身与 A 的具体值无关。也未否定针对特定非零模函数的单侧比较，或继续在 $\mathcal M$ 外加入独立的物理约束。

## 复算

先核验 [static_bridge 的区间](../static_bridge/STEIN.md)，在仓库根运行下列命令。

~~~powershell
python -B -X utf8 goal03_dynamic/zero_bridge/kernel.py
python -B -X utf8 goal03_dynamic/zero_bridge/scalar.py
python -B -X utf8 goal03_dynamic/zero_bridge/affine.py
python -B -X utf8 goal03_dynamic/zero_bridge/test.py
python -B -X utf8 goal03_dynamic/zero_bridge/test.py --large
~~~

依次对照 [kernel.json](kernel.json)、[scalar.json](scalar.json)、[affine.json](affine.json)、[orthogonal.json](orthogonal.json)、[orthogonal_large.json](orthogonal_large.json)。最后两项各自使用 [test.json](test.json) 和 [large.json](large.json) 固定有理系数。添加 --propose 只生成候选，再以精确线性消元满足条件期望的零约束。不需要浮点优化器来核验。没有新增抽样、轨迹、初态或步长近似。原相机的完整 KL 下端、重开条件及 Gate D 均未解决。
