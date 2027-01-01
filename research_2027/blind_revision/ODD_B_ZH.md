# 有限曝光、反演奇变量与四帧检验的空隙校正

**结论。** 在广义详细平衡下，比较相邻两块，允许每一块面向比较边界的一端决定是否计分。若反射传播的负谱大小不超过 $\beta$，两臂分数为 $u,v\in[-1,1]$，用

$$
\boxed{\quad W_\beta(u,v)=
\frac{1-uv}{\sqrt{(1+\beta u^2)(1+\beta v^2)}}.\quad}
$$

在下述切块方式下，即使相邻因子共用一整块，固定相位的乘积仍然期望不超过一。只为实际用到的臂分数承担校正，暗臂分数为零时不扣该臂。**只一臂亮也必须给亮臂扣分。** 下文证明此式，给出直接由位流计算的公式及参数反演。无需知道总隐藏态数或混合时间。

## 1. 观测、分块与真实空隙

设隐藏过程在标准 Borel 状态空间上平稳、时间齐次且 Markov，平稳律为 $\pi$，转移算子为 $P_t$。物理反演 $\mathcal J$ 为保 $\pi$ 的对合，$Jf=f\circ\mathcal J$。允许动量等反演奇变量。假设在实 $L^2(\pi)$ 上

$$
P_t^*=JP_tJ,\qquad J^*=J=J^{-1}.
$$

这里包括反转全部物理奇变量。若外场或控制协议在物理反演下也须改变，而同一个平稳实验不能实现上式，则需另立零假设。

每个观测位 $S_i$ 的采样中心为 $ih$，时间外生、严格等距，单帧曝光宽度为 $w\le h$。曝光可取整段路径的函数，要求时间反演相容，反转段内时间并施加物理反演后读数为原位的同律副本。给定路径，切开的不同块的读出噪声独立，或把产生噪声的动力学纳入满足这些条件的隐过程。默认一帧不依赖邻帧。更一般地，可允许第 $i$ 位使用原始帧 $i-r,\ldots,i+r$，$r$ 是事前已知的非负整数，整个局部读出在逆序下相容，不得截断边界支持。允许单块内部的两次读出共用局部原始信息。

取整数 $k\ge1,\ s\ge2r+1$，令 $d=k+s$。从有效下标 $i$ 起，左块读 $i,i+k$，右块读 $i+d,i+d+k$。每块包括所需的全部隐藏路径与曝光，左块从 $(i-r)h-w/2$ 到 $(i+k+r)h+w/2$。下一块以同样方式平移 $dh$。块时长和**两块之间未观测的真实时长**分别为

$$
D=(k+2r)h+w,\qquad g=(s-2r)h-w\ge0.
$$

相邻块间的对比只用到各自完整的路径和读数，块与块可共享一个隐藏边界时刻。若只有 $w\le h$，可保证 $g\ge(s-2r-1)h$。通常的 B 取 $r=0,s=1$，不能保证任何严格正的空隙。取 $r=1,s=3$ 可容纳关于中心对称的三帧局部滤波，若再取 $s=4$ 则至少有一帧时长空隙。因果跟踪、全局平滑、非对称曝光与状态触发采样不自动满足假设。

## 2. 状态空间与块空间

以 $\mu$ 表示一个完整块 $b$ 的平稳律，块始末隐态为 $\xi(b),\zeta(b)$。块反演 $\mathcal R$ 交换并物理反演两个端点，倒转内部路径和帧序。广义详细平衡逐段反转有限维分布，加上读出相容性，给出 $\mu\circ\mathcal R^{-1}=\mu$。故 $Rf=f\circ\mathcal R$ 是 $L^2(\mu)$ 上的自伴等距对合。尤其有 $\zeta(\mathcal Rb)=\mathcal J\xi(b)$。

定义条件期望算子 $U:L^2(\mu)\to L^2(\pi)$ 和块转移 $K:L^2(\mu)\to L^2(\mu)$，

$$
Uf(x)=\mathbb E[f(b)\mid \xi(b)=x],\qquad
U^*a(b)=a(\xi(b)),\qquad
Kf(b)=(P_gUf)(\zeta(b)).
$$

$U$ 是收缩，$U^*$ 等距。$K$ 的表达式来自块末态的 Markov 性、间隙传播以及下一块的条件读出。将输出块反转得到

$$
H=RK=U^*JP_gU,\qquad H=H^*.
$$

算子 $H$ 把非负函数映为非负函数，但未必是正半定算子。令

$$
\kappa(g)=\max\{0,-\inf\operatorname{spec}(JP_g)\},\quad
\kappa(g)\le\beta\le1.
$$

因为 $JP_g$ 自伴且收缩，$-\beta I\le H\le I$。真实空隙只知下界 $g_0$ 时可以用 $\kappa(g_0)$ 取上界。事实上

$$
JP_{g_0+t}=P_{t/2}^*JP_{g_0}P_{t/2}
$$

及收缩性保证负谱大小不增。全偶可逆连续时间动力学有 $J=I$ 且 $P_g=P_{g/2}^*P_{g/2}$，所以包括 $g=0$ 时均可取 $\beta=0$。

## 3. 朝向边界的臂与算子收缩

取任何事先固定的实块分数 $A(b)\in[-1,1]$，按块的**起点**定义。左块用 $A(\mathcal Rb)$，右块用 $A(b')$。不要求 $A(\mathcal Rb)=A(b)$。以下记 $M_f$ 为乘以 $f$，$C=(1+\beta A^2)^{-1/2}$。把比较权乘入转移核得

$$
T_\beta=M_{C\circ\mathcal R}
\left(K-M_{A\circ\mathcal R}K M_A\right)M_C.
$$

它的逐对权恰为 $W_\beta(A(\mathcal Rb),A(b'))$。用 $R M_{f\circ\mathcal R}=M_f R$，

$$
RT_\beta=M_C(H-M_A H M_A)M_C
\le M_C(I+\beta M_A^2)M_C=I.
$$

此处为自伴算子的二次型上界。下界不能靠把 $H$ 当成正半定来求。由于 $1-uv\ge0$，$RT_\beta$ 保持非负性，故对任何实 $f$ 有

$$
|\langle f,RT_\beta f\rangle|
\le\langle |f|,RT_\beta |f|\rangle\le\|f\|^2.
$$

由自伴性得 $\|T_\beta\|=\|RT_\beta\|\le1$。固定相位有 $m$ 个块对时，

$$
\mathbb E\prod_{j=0}^{m-1}W_\beta(A(\mathcal Rb_j),A(b_{j+1}))
=\langle 1,T_\beta^m1\rangle_{L^2(\mu)}\le1.
$$

这一步处理相邻比较共用的块。不能把相邻对当独立样本。若有多个臂类型，可用欧氏范数不超过 1 的向量 $A$，将 $uv$ 换成内积、平方换成平方范数。证明中只需将 $M_A H M_A$ 换为各分量之和。

## 4. 直接从四帧计数实现

原始记录长 $N$，按 $r\le i<N-2k-s-r$ 取完整词，不首尾拼接。若已先剔除两个边界各 $r$ 帧且重新编号，则使用有效长度与从 0 开始的索引即可，不重复剔除。两臂从近端看向远端，定义

$$
l_i=S_{i+k},\quad r_i=S_{i+k+s},\quad
u_i=1_{\{S_i\ne l_i\}},\quad v_i=1_{\{r_i\ne S_{i+2k+s}\}}.
$$

取 $0\le x,y\le1$。亮臂不翻取 $-x$，亮臂翻转取 $y$，暗臂一律取零。即左分数为 $l_i[-x(1-u_i)+yu_i]$，右分数为 $r_i[-x(1-v_i)+yv_i]$。这正是上一节左右朝向不同的同一个 $A$。令

- $a,c,b$ 分别为两近端都亮、$u_i+v_i$ 等于 $0,1,2$ 的次数。
- $N_0=\sum_i[l_i(1-u_i)+r_i(1-v_i)]$，$N_1=\sum_i[l_iu_i+r_iv_i]$，计所有比较中的亮臂。必有 $N_0\ge2a+c$、$N_1\ge2b+c$。

每个起点按 $i\bmod d$ 分组，每组形成相隔真实空隙 $g$ 的连续块链。空组乘积取一。对 $d$ 组的乘积取几何平均，由算术平均上界知其期望仍至多一。写 $\alpha=a/d,\ \chi=c/d,\ \delta=b/d,\ U_0=N_0/(2d),\ U_1=N_1/(2d)$，得到

$$
\boxed{\quad
E_\beta(x,y)=
\frac{(1-x^2)^\alpha (1+xy)^\chi (1-y^2)^\delta}
{(1+\beta x^2)^{U_0}(1+\beta y^2)^{U_1}} .
\quad}
$$

零次幂按一处理。按任一事先确定的概率测度混合 $E_\beta(x,y)$ 也满足期望界。参数混合在全相位几何汇总之后进行，不要求各相位独立。固定记录长度是实质前提。

**简单的保守实现。** 若已有 $\beta=0$ 时同一参数先验的混合下界 $F_0$，除以 $(1+\beta)^{U_0+U_1}$ 仍是校正后混合量的下界。$U_0+U_1$ 至多是有效完整词数除以 $d$，在暗臂很多时可节约相当多的扣分。不要把未过筛时临时填入的对数零值当成 $F_0=1$。

## 5. 均匀混合的可计算界

记

$$
F(A,C,B)=\int_0^1\int_0^1(1-x^2)^A(1+xy)^C(1-y^2)^B\,dx\,dy.
$$

对 $0\le z<1$，$\log(1+\beta z)\le\beta z\le-\beta\log(1-z)$，故

$$
\int_0^1\int_0^1 E_\beta(x,y)\,dx\,dy
\ \ge\ F(\alpha+\beta U_0,\chi,\delta+\beta U_1).
$$

该下界可与上一节的保守下界取较大值，两者都逐样本受同一个真混合量支配。对非整数 $C=m+\rho$，$m=\lfloor C\rfloor,\ 0\le\rho<1$，由凹性 $(1+z)^\rho\ge1+(2^\rho-1)z$。令 $\mathrm B$ 表示 Beta 函数，

$$
J_j=\frac14\mathrm B((j+1)/2,A+1)\,\mathrm B((j+1)/2,B+1).
$$

则

$$
F(A,C,B)\ge\sum_{j=0}^m {m\choose j}
   \left[J_j+(2^\rho-1)J_{j+1}\right].
$$

仅展开整数幂后逐项积分即可。全部项非负，可用对数 Beta 函数和对数求和实现。这个末步对数损失最多 $(\log 2)^2/32$。固定 $z=xy$，设 $f(t)=\log[1+(2^t-1)z]$，则 $f(0)=0$ 且 $0\le f''(t)\le(\log2)^2/4$，故 $\rho f(1)-f(\rho)\le\rho(1-\rho)(\log2)^2/8$。这一误差只约束非整数幂的弦线近似，不含前面的分母校正损失。

**另一种计算原分母的方法。** 若不想把分母并进幂指数，可在 $J_j$ 中用以下正项积分替换两个单变量的半 Beta 因子。以左臂为例，

$$
\int_0^1\frac{x^j(1-x^2)^\alpha}{(1+\beta x^2)^{U_0}}\,dx
=\frac{(1+\beta)^{-U_0}}2
\sum_{t=0}^\infty\frac{(U_0)_t}{t!}
  \left(\frac{\beta}{1+\beta}\right)^t
  \mathrm B((j+1)/2,\alpha+t+1).
$$

这里 $(U)_t$ 是上升阶乘，$(U)_0=1$。提取 $1+\beta$ 后按 $1-x^2$ 展开，由非负性逐项积分。右臂以 $\delta,U_1$ 替换。任意有限截断均给下界，浮点误差另计。

## 6. 参数反演与不能排除的情况

对真实模型，取 $\beta=\kappa(g)$ 得到有效 e 值。任一上述随 $\beta$ 非增的下界 $\underline E_\beta$ 都能反演为单侧检验。对于事先分配的 $\varepsilon$，排除满足 $\underline E_\beta\ge1/\varepsilon$ 的 $\beta$ 及更小值。**无需为沿同一条单调曲线求根另付搜索代价**，因为错误排除真实值的事件包含于对应真参数的 Markov 尾事件。若搜索原点、窗口、时距、空隙、传感器、不同检验或记录，仍需事先分配误差或做固定权混合。对不同的 $\beta$ 临时改换参数先验不在本结论内。

若另有独立理由相信全部奇方向的生成元耗散不小于 $\gamma$，可以把 $\kappa(g)$ 用下节的上界替代，排除某个最小阻尼假设。在 $\tau=1/\gamma$ 的记法下这是对所需最慢松弛尺度的下限，不能把它自动认作小珠的机械惯性。若 $\beta=1$，Cauchy 不等式给 $1-uv\le\sqrt{(1+u^2)(1+v^2)}$，每个校正因子至多一。无限制的奇变量不能用此法排除。若 $g=0$ 且奇空间非平凡，$JP_0=J$ 已有负特征值 $-1$，实际校正正是这种退化情况。

本检验不证实隐藏空间满足 Markov 性、物理反演和给定阻尼。时钟抖动、选择偏差、非稳态制备、记录长度依赖于事件以及不相容的读出都会改变零假设。曝光版实际用四个时刻，不能冒充真正的瞬时三帧定理。

## 7. 从独立阻尼假设推出空隙上界

为使物理假设与校正公式可一起核验，这里给出一套完整的充分条件。设强连续半群的生成元为 $L$，$\Pi_\pm=(I\pm J)/2$，假定所有 $f\in D(L)$ 均满足

$$
-\langle f,Lf\rangle\ge\gamma\|\Pi_-f\|^2,\qquad \gamma>0.
$$

写 $x=\gamma g/2,\ a=1+\sqrt2$，则上文可取

$$
\beta=\min\left\{\frac{15+2x}{15+6x},
\left(1+\frac1{1+4a}\right)(1+a^2x)e^{-x}\right\}.
$$

两个分量的最小值随 $x$ 不增。第二项在其初始上升区间大于一。故实际只须有独立下界 $\gamma\ge\gamma_0,\ g\ge g_0$，以 $x=\gamma_0g_0/2$ 校正即可。以下先证明长时项，再证明短时项，物理参数的匹配模型另见[负谱分析](../experimental_test/EXP_BOUND_ZH.md)。

### 长时项

设 $B=I+2L/\gamma$，$Q_t=e^tP_{2t/\gamma}$。则 $B^*=JBJ$ 且 $\langle z,Bz\rangle\le\langle z,Jz\rangle$。取 $f\in D(B)$，$z_t=Q_t(aI-B)^{-1}f,\ y_t=Bz_t$。因 $a>1$，预解式存在且 $z_t\in D(B^2)$。记 $r=\langle z_t,Jz_t\rangle,\ h=\|y_t\|^2-\langle z_t,Jy_t\rangle$，有

$$
r'=2\langle z_t,Jy_t\rangle,\quad r''=4\langle y_t,Jy_t\rangle,\quad
h'=2\langle y_t,By_t\rangle-2\langle y_t,Jy_t\rangle\le0 .
$$

因此 $|r''|\le4h(0)+2r'$，积分得到 $r'(t)\le2r(t)+r'(0)-2r(0)+4t h(0)$。又 $Q_t f=az_t-y_t$。把 $r''$ 的下界和 $r'$ 的上界依次代入 $a^2r-ar'+r''/4$，由 $a^2=2a+1$ 消去 $r(t)$，得到

$$
-\langle Q_tf,JQ_tf\rangle\le C+2a^2t h(0),\qquad
C=2\|\Pi_+y_0\|^2-\langle f,Jf\rangle .
$$

写 $z=z_0,y=y_0,z_\pm=\Pi_\pm z,y_\pm=\Pi_\pm y$。由 $f=az-y$ 和 $\langle z,y\rangle\le\langle z,Jz\rangle$ 展开得

$$
\|f\|^2\ge\|y\|^2+\|z\|^2+4a\|z_-\|^2,
$$

$$
C-\|f\|^2\le-2\|z_+\|^2-4a\|z_-\|^2-4a\langle z_-,y_-\rangle,
$$

$$
h(0)-\|f\|^2\le-2\|z_+\|^2-4a\|z_-\|^2+2\langle z_-,y_-\rangle .
$$

取 $t=x/2$，$W=a^2x$。若 $W\ge2a$，交叉项系数 $2W-4a$ 在 $[0,2(1+W)]$ 内。因 $b=1+4a$ 给出

$$
-4a\|z_-\|^2+2\|z_-\|\|y_-\|
\le\|z_-\|^2+\|y_-\|^2/b\le\|f\|^2/b,
$$

得到 $C+Wh(0)\le(1+W)(1+1/b)\|f\|^2$。若 $W<2a$，则 $0\le x<1$，有 $e^x\le1+(e-1)x\le1+a^2x$，直接用收缩性即可。最后 $\langle Q_{x/2} f,JQ_{x/2} f\rangle=e^x\langle f,JP_g f\rangle$，由稠密性推广到所有 $f$。

### 短时项

若 $g=0$ 或负谱为空，结论显然。否则取 $f\in D(L)$，$\|f\|=1$，令 $c=-\langle f,JP_g f\rangle>0$，$h_t=P_tf,\ q_t=\|h_t\|^2,\ b_t=\|\Pi_-h_t\|^2$。由 $\langle h_t,Jh_{g-t}\rangle=-c$，有 $q_{g/2}\ge c$，且对所有 $0\le t\le g$ 有 $q_t\ge c^2$。令 $m=g/2$，取 $0\le u\le g/6$，记 $p=m-3u,\ v=m-2u,\ r=m-u,\ s=m+u$。由收缩性 $\|h_r-h_s\|^2\le\|h_p-h_r\|^2$，使用 $\langle h_p,Jh_r\rangle=q_v-2b_v$，展开并按奇分量用 Cauchy 得

$$
c^2+4c-1\le q_s+2c+2q_v-q_p
\le4b_v+4\sqrt{b_r}(\sqrt{b_s}+\sqrt{b_p}).
$$

由 $q_t'\le-2\gamma b_t$，区间 $[0,m]$ 与 $[m,m+g/6]$ 上 $b_t$ 的积分上界分别为 $(1-c)/(2\gamma)$ 与 $(1-c^2)/(2\gamma)$。令 $D=(1-c)/(\gamma g)$，对 $u$ 作均匀平均，换元给 $\mathbb E b_v\le3D/2,\ \mathbb E b_r\le3D,\ \mathbb E b_s\le6D,\ \mathbb E b_p\le D$。再次使用 Cauchy 得

$$
6c-2\le c^2+4c-1
\le (6+12\sqrt2+4\sqrt3)D\le30D.
$$

解出 $c\le(15+2x)/(15+6x)$，再用稠密性与上确界即得所需短时项。

## 8. 最小算子复算

下列合成例子用三个位置、两种反向速度。以速率 1 沿速度方向前进一步，以速率 0.3 翻转速度。均匀稳态满足物理反演下的广义详细平衡。取瞬时曝光、$h=0.1,\ k=7,\ s=3$，故 $D=0.7,\ g=0.3$。块只保留两个端点已经足够。加权前后，矩阵共轭到通常的欧氏内积后再取谱，不能忽略块的非均匀概率。

~~~python
import numpy as np
from scipy.linalg import expm

idx = np.arange(6)
J = np.eye(6)[idx ^ 1]
L = np.zeros((6, 6))
for i in idx:
    v = 1 if i % 2 else -1
    L[i, (i + 2*v) % 6] = 1
    L[i, i ^ 1] = 0.3
    L[i, i] = -1.3
assert np.allclose(L.T, J @ L @ J)
P, G = expm(.7*L), expm(.3*L)
x, y = np.indices((6, 6)).reshape(2, -1)
rev = 6*(y ^ 1) + (x ^ 1)
mu = P[x, y]/6
K = G[y[:, None], x[None, :]] * P[x, y][None, :]
assert np.allclose(mu, mu[rev]) and np.allclose(mu @ K, mu)
beta = max(0., -np.linalg.eigvalsh(J @ G)[0])
bright = idx//2 != 1
A = bright[x] * np.where(bright[x] == bright[y], -.66, .95)
C = 1/np.sqrt(1 + beta*A**2)
T = K * (1 - A[rev, None]*A[None, :]) * C[rev, None]*C[None, :]
S = np.sqrt(mu[:, None]/mu[None, :]) * T[rev, :]
assert np.allclose(S, S.T)
assert max(abs(np.linalg.eigvalsh(S))) <= 1 + 1e-12
print(beta, mu @ np.linalg.matrix_power(T, 10) @ np.ones(36))
~~~

该例给出 $\beta\simeq0.8352702114$，十次相邻比较的乘积期望约 $0.0856881355$。此项仅复算算子实现，不使用实验数据。
