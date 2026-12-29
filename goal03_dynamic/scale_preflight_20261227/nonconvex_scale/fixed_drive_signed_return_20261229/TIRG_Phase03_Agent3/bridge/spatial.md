# A 相机的空间分解与条件反馈定理

本节处理固定物理驱动、原五帧 $h=.004$ 的完整方向后验二矩。结论是双侧比较，所付因子至多为对数平方。只要白化二阶矩有限，有限盒公式就成立。无需给定观测后的谱隙、标准化高矩、条件高斯或测量反演。数值常数仅依赖所选块的实维数。物理场是原三维连续主动稳态。底层概率恒等式也可用于其他具有独立高斯读出的模型。

## 1　从两条已共享的边缘到 A 的全部方向

记 $a=(1,0,0), b=(1,1,0), c=(1,2,0), d=(2,1,0)$。原 A 为 $abc$，B 为 $abd$。所有符号均指一个模的整条五帧历史。固定正驱动，$\epsilon=\pm1$ 表示等先验放映方向，$H_S=E\,E[\epsilon\mid Y_S]^2$。每一模按原来的实噪声白化。空间轴交换将 B 的 $bd$ 边缘送到 A 的 $bc$，$ab$ 边缘本来就相同。此处使用原对称增益及噪声配置。记 $p=\|E[s\mid Y_B]\|_2$ 为驱动也随机时的符号范数，$J^2=H_B$，$h_*=(pJ)^2$。$h_*$ 与帧距无关。

把 $Y_b$ 完整保留，仅在推导中对 $a,c$ 降低读出精度。定义如下的两个非负量 $\mathcal T_{a,c|b},\mathcal N_{a,c|b}$，则
$$
\boxed{
 H_A\le H_{ab}+H_{bc}-H_b+\mathcal T_{a,c|b}+\mathcal N_{a,c|b}
 \le C H_A \left[1+\log\frac{1+M}{H_A}\right]^2 .} \tag{1}
$$
$M$ 为白化无噪 $a,c$ 的合计二阶矩，$H_A=0$ 时右端取零。特别地，**B 的两条共享边缘付清以后，A 只剩最外两模之间的混合三阶条件矩，以及反向对齐的条件反馈**。两块都包括任意次数、任意多帧、任意相位的非线性测试，不限于原四阶见证。较大的顺向对齐项也不可能把这两个非负量抵消掉一个固定幂。单独的物理来源是否主导仍要看原有符号配对。

若 $M\le L^{O(1)}$，$L^{-O(1)}\le h_*\le1$，令
$$
 U_*=\max\{H_{ab},H_{bc},\mathcal T_{a,c|b},\mathcal N_{a,c|b}\}.
$$
则 $U_*\le h_*L^{o(1)}$ 与 $H_A\le h_*L^{o(1)}$ 等价，$U_*=h_*L^{o(1)}$ 与 $H_A=h_*L^{o(1)}$ 也等价。若已知 $H_A$ 幂下端，直接取对数即可。即使没有下端，$x[1+\log((1+M)/x)]^2$ 在很小的 $x$ 上递增，若 $H_A\le h_* L^{-\delta}$ 沿某子列成立，则 $U_*\le h_*L^{-\delta+o(1)}$，另一方向同理。这里 $L$ 表示外部选定的标度变量，例如 $R$ 或独立校准后的 $\xi$，没有将两者认同。

## 2　实际定义及有限盒的精确恒等式

下面 $D$ 为保留的带噪读数，$X,Z$ 分别为两个块的白化无噪向量，$M=E(|X|^2+|Z|^2)$。使用独立的数学 Brownian 通道
$$
 A_s=sX+W_s,\qquad C_t=tZ+B_t,\qquad 0\le s,t\le1 .
$$
本节 $s,t$ 为精度，驱动已固定。条件于两个原终点，其余都是与隐藏场和标签无关的桥。也可直接用 $\sqrt s X+N_x,\sqrt t Z+N_z$ 计算各点，$N_x,N_z$ 是独立标准高斯。给定 $D,A_s,C_t$ 的条件均值记为 $\langle\cdot\rangle$，定义
$$
\begin{aligned}
 w&=\langle\epsilon\rangle,\qquad H(s,t)=Ew^2,\\
 u&=\langle(\epsilon-w)(X-\bar X)\rangle,\quad
 v=\langle(\epsilon-w)(Z-\bar Z)\rangle,\\
 S&=\langle(X-\bar X)(Z-\bar Z)^\top\rangle,\quad
 T=\langle(\epsilon-w)(X-\bar X)(Z-\bar Z)^\top\rangle .
\end{aligned}
$$
横杠是同一条件下的均值。所有期望都用真实正倒混合律。引入
$$
 \mathcal T=\int_0^1\!\int_0^1 E\|T\|_F^2\,ds\,dt,\qquad
 \mathcal N=2\int_0^1\!\int_0^1 E(-u^\top S v)_+\,ds\,dt,\qquad
 \mathcal P=2\int_0^1\!\int_0^1 E(u^\top S v)_+\,ds\,dt .
$$
取正部发生在逐读数层面。$S$ 是两个不同模的条件交叉块，通常不是正半定方阵。恒有
$$
 H(1,1)=H(1,0)+H(0,1)-H(0,0)+\mathcal T+\mathcal N-\mathcal P .\tag{2}
$$
上文 $D=Y_b,X=X_a,Z=X_c$。相较于只沿共同精度对整台相机求导，(2) 单独留下 $10\times10$ 的混合块，并保留交叉项的两种符号。

**证明。** 固定 $t$，$dw=u^\top dI_s$，$dI_s=dA_s-\bar X ds$。这是将条件似然 $\exp(X\cdot A_s-s|X|^2/2)$ 的分子分母作 Itô 商法则得到的。故 $\partial_s H=E|u|^2$。同样 $\partial_t H=E|v|^2$。固定 $s$ 再沿 $t$ 走，$d\bar X=S\,dI_t'$，$dw=v^\top dI_t'$。将 $u=\langle\epsilon X\rangle-w\bar X$ 求微分得
$$
 du=T\,dI_t'-S v\,dt,\qquad
 \partial_t\partial_s H=E\|T\|_F^2-2E[u^\top S v].\tag{3}
$$
交叉变差项带负号。只在固定另一通道时使用单参数创新，不宣称两个参数方向的创新联合独立。对有界隐信号直接积分。有限二阶矩时，对正精度紧矩形可以用下节的噪声表示保证任意固定阶的中心矩可积，先局部化再应用等距。等价地截断 $X,Z$ 后对条件密度的分子分母作极限，正精度下有高斯平滑及下节的一致可积界。边上极限由 $0\le H(s,t)-H(0,t)\le sE|X|^2$ 及对称式保证，这由 $\partial_sH$ 和条件 Cauchy 得到。下节证明所有积分在两条轴附近绝对收敛，故 (2) 成立。

## 3　为何负项不可能消掉一个幂

令 $K=H(1,1)$。若 $K=0$，单调性使两个预测梯度几乎处处为零，(3) 给 $T=0$。下设 $K>0$。记
$$
 U=\sqrt s\,u,\quad V=\sqrt t\,v,\quad F=\sqrt{st}\,S,\quad G=\sqrt{st}\,T,\quad
 Q=\langle |N_x|^2+|N_z|^2\rangle .
$$
使用标准化读数，$\sqrt s(X-\bar X)=-(N_x-\bar N_x)$，另一块同理。故
$$
 |U|,|V|\le\sqrt Q,\quad \|F\|_F\le Q,\quad
 \|G\|_F\le2Q,\quad E e^{Q/4}\le 2^{(\dim X+\dim Z)/2}.
$$
指数矩仅属于仪器噪声，不给物理场加任何指数矩假设。以 $d\ell=ds\,dt/(st)$ 计，
$$
 \tfrac12(\mathcal N+\mathcal P)=\int E|U^\top F V|\,d\ell .
$$
在 $[\delta,1]^2$ 内，取 $B\ge1$。用 $Q\le B$ 和其补集分开，
$$
 E|U^\top F V|
 \le \tfrac B2(E|U|^2+E|V|^2)+C_d e^{-B/8}.
$$
因为固定 $t$ 有 $\int_\delta^1 E|U|^2 ds/s\le K$，$V$ 同理，主区代价至多
$B K\log(1/\delta)+C_d e^{-B/8}\log^2(1/\delta)$。
在余下的两条窄带，有
$$
 E|U^\top F V|\le C_d\sqrt M\min(\sqrt{s},\sqrt{t})
$$
（用一次 Cauchy，$E|U|^2\le s E|X|^2$，$\|F\|^2|V|^2\le Q^3$）。在最小坐标为 $s$ 的三角形上先积 $t$，两带合计至多 $4C_d\sqrt{M\delta}(2+\log(1/\delta))$。取
$$
 L_0=1+\log((1+M)/K),\quad \delta=e^{-2L_0},\qquad B=16L_0
$$
即得 $\mathcal N+\mathcal P\le C_d K L_0^2$。从任意正精度矩形上的 (3) 积分，左边角差至多 $2K$，故 $\mathcal T$ 也有限。从 (2) 及 $H(1,0)+H(0,1)-H(0,0)\ge0$ 还可直接取 $\mathcal T+\mathcal N\le K+\mathcal P$。这证明 (1)。

**计算时还可截短。** 若只算 $[\delta,1]^2$，精确重建 (2) 右边的有号和漏掉的绝对误差至多 $2\delta M$。对非负和 $\mathcal T+\mathcal N$，由同一恒等式，漏项至多 $2\delta M+8 C_d\sqrt{M\delta}(2+\log(1/\delta))$。因此若预先给出幂精度目标及 $M$ 上端，只需对数长度的精度区间。没有假定有限个固定求积节点就足以认证积分。

## 4　将共有的两组电影也化为混合块

若两位协作者尚未对整台 $ab,bc$ 证明上端，可以在它们上分别取空 $D$，对 $a|b$ 和 $b|c$ 再用 (2)。单模五帧也可能不可逆，不能置零。将单模历史逐次剥去末帧，即在 $k=2,3,4,5$ 时对前 $k-1$ 帧和第 $k$ 帧作 (2)，$D$ 空。单帧由真实平稳性方向信息严格为零。恰好得到
$$
 H_A=\sum_{i=a,b,c}\sum_{k=2}^5 \mathcal D_{i,1:k-1\,|\,k}
       +\mathcal D_{a,b}+\mathcal D_{b,c}+\mathcal D_{a,c|b},
 \qquad \mathcal D=\mathcal T+\mathcal N-\mathcal P .\tag{4}
$$
每个 $\mathcal D$ 可以为负。改用 $\mathcal T+\mathcal N$ 求和则上界全部 $H_A$，并且至多是其对数平方倍。各子片按实际显示顺序取已有读数的边缘，子片的二矩不超过 $H_A$。第 3 节中可对它们统一用 $K=H_A$ 及整片 $M$。所以是 **15 个混合块** 的双侧判据，其中 14 个完全在 B 的单模或双模边缘上，只有 $a,c|b$ 需 A 的三模联合律。该计数表示 15 个带积分的函数检验，绝非 15 个标量观测。

同一方法将 B 的三模用 $ab,bd$ 及 $a,d|b$ 分开。A、B 两个第三模交互的变化与共有边缘的变化可单独比较。B 在此公式中也是固定正驱动的方向二矩，不能把四臂等权混合的方向后验二矩代入。

## 5　一个不能省略的反馈项

这是检查一般推断的辅助例子，并非 M1。令 $X=L+\epsilon r,Z=L-\epsilon r$，$L\sim N(0,V_0)$，与方向独立，倒放交换两块。两端各加原单位高斯。用 $s,t$ 精度后，给定方向，两读数服从均值 $\pm r(\sqrt s,-\sqrt t)$、协方差 $I+V_0(\sqrt s,\sqrt t)(\sqrt s,\sqrt t)^\top$ 的高斯分布。后验为 $\tanh(\ell^\top y)$，其中
$$
 \ell=r\,(\sqrt s(1+2V_0t),-\sqrt t(1+2V_0s))/(1+V_0(s+t)).
$$
故 $H(1,1)\sim 2r^2$，各边缘 $\sim r^2/(1+V_0)$，在 $r\to0,V_0\to\infty$ 成立。高斯似然梯度给 $\sqrt{st}\,T=\partial_{y_1y_2}^2 w=-2w(1-w^2)\ell_1\ell_2$，故 $\mathcal T=O(r^6)$。而 $u v<0$，$S=V_0/(1+V_0(s+t))+(1-w^2)\ell_1\ell_2/\sqrt{st}$ 在 $V_0\ge1$、$r$ 充分小时为正，因为第二项模至多 $4r^2$。所以 $\mathcal P=0$，$\mathcal N\sim2r^2$。取 $V_0$ 为 $1/r$ 的任意固定正幂，删去反馈会真的漏掉领先幂。复算脚本也对不含高斯隐藏场假设的有限分布直接检验 (2)。

## 6　判据的物理边界

前期 TIRG_Phase03_uniform 第 2–3 节用整片同步精度以及单模条件线性预测。本节按两条共有边缘扣除，允许一般二阶矩，去掉对标准化高矩的依赖，并把方向竞争限定到指定跨模反馈。关于 $H$ 到 KL 的尾部仍须另证，见同包 kl/tail.md。正幂下端、真实 M1 上 15 块的量级、$p$ 的物理标度、独立 $z$ 与连续检测下界均未由这一定理推出。

