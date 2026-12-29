# D-B06　不预设偏度的零外场恢复力下界

原三维 M1 的零场正驱动稳态中，均匀微扰的平均瞬时恢复系数 $\Lambda=\tau+E\int\psi^2/6$ 在一段负质量窗上有严格正下界。此前干扰正号的三阶偏度、反馈和负均值在这一估计中全部保留。若零动量磁化率要发散，必须存在单独可检验的正反馈抵消这项恢复力。$\Lambda$ 与二阶矩相关长度的关系还涉及质量差，因此此结论没有证明 $\xi$ 有界。

## 1　定理及物理含义

记号沿用前轮 D-B06 的 SCALE_ZH.md 和同轮 MEAN_ZH.md。此篇 $\Lambda$ 不含平均动能。始终使用同一原零场、正驱动、真实连续主动稳态，$s=R^2t_{\rm eng},\ \psi=X/\sqrt R,\ V=R^3,\ a=.18\sqrt3,\ D=\nabla/R$，$\tau=r_R/R^2$。期望加空间积分记作 $\langle\cdot\rangle$。设
$$
 z=\langle\psi^2\rangle,\quad m=\langle\psi\rangle,\quad g=\langle |D\psi|^2\rangle,\quad
 Y=\langle(\psi^2-z)^2\rangle,\qquad \Lambda=\tau+z/6 .
$$
下表每行的结论为 $\liminf\Lambda>L_0$，质量允许随 $R$ 变化。负驱动由反场等价。该表独立于 MEAN_ZH 的正均值证书。

| $\tau$ 的下端 | $L_0$ |
|---:|---:|
| $-.29$ | .002 |
| $-.28$ | .015 |
| $-.25$ | .050 |
| $-.20$ | .100 |
| $-.15$ | .140 |
| $-.10$ | .170 |
| $-.075$ | .180 |
| $0$ | .220 |

例如裸质量 $r_{\rm bare}\ge-2.25$ 对应 $\tau\ge-.25$，即有 $\Lambda>.05$（充分大盒）。**不把 $\Lambda$ 认作静态有效质量。** 令 $q=\int\psi,\ S={\rm Var}(q)$，定义实际有符号响应
$$
 \mathcal B_0=\frac{{\rm Cov}\left(q,\ \int[a|D\psi|^2-(\psi^3-3z\psi)/18]\right)}{S}.
$$
由 $q$ 的稳态方差方程及前轮 SCALE 的静态两模恒等式，
$$
 \Lambda=\frac1{VS}+\mathcal B_0
 =\frac1{9\xi^2}+\frac{\Delta}{r}+\mathcal B_0,
 \qquad r=S/S_1-1>0 .
 \tag{1}
$$
其中 $S_1$ 是首壳单模物理功率，$\Delta$ 是完整静态非线性投影在首壳与零模的差。第一等式不需 $r>0$。如果 $VS\to\infty$，必须 $\liminf\mathcal B_0>L_0$。如果只知 $\xi\to\infty$，则必须 $\liminf(\mathcal B_0+\Delta/r)>L_0$。这些检验不需要先假定零模标准矩有界，或平均源的剩余部分具有指定符号。式 (1) 本身没有给出反馈上界。

## 2　把静态得分直接放进偏度

真实稳态密度记 $\rho$。沿每个归一实 Fourier 方向 $e_i$ 写 $h_i=9|k_i|^2/R^2,\ f_i=-\partial_i\log\rho,\ I_i=E f_i^2$。有 $I_i>0$，光滑性、分部积分及方向 Fisher 估计见前轮 SCALE_ZH 第 1、4 节。该估计的具体形式为
$$
 \frac{I_i}V\le c(h_i;\Lambda,Y,g),\qquad
 c(h;l,y,b)=\frac{h+l+\sqrt{(h+l)^2+y/36+4a^2 h b/9}}2 .
 \tag{2}
$$
其证明仅用漂移导数、态平移不变性及 $E|\nabla_\psi f_i+(V/2)\partial_i b_{\rm drift}|^2=V^2E|\partial_i b_{\rm drift}|^2/4$，没有假定实际条件分布为高斯。

构造真实得分场
$$
 U=\sum_i e_i\, f_i/I_i,\quad W=\psi-m-U,\quad
 J=\sum_i 1/I_i,\quad g_*=\sum_i h_i/(9I_i),\quad d=z-J .
$$
$U$ 只用于分析，不是相机读数。由分部积分，$E f_i=0,\ E[(\psi_j-E\psi_j)f_i]=\delta_{ij}$，故
$$
 \langle U^2\rangle=J,\quad \langle W^2\rangle=d-m^2,\quad
 \langle UW\rangle=0,\quad
 \langle|DW|^2\rangle=g-g_*,\quad \langle|DU|^2\rangle=g_*.
$$
这里无需对不同得分方向假定独立性，正交基已经把各项分开。更重要的是，对任意空间点有 $E[\psi(x)^2 f_i]=2m e_i(x)$。因此
$$
 \langle(\psi^2-z)U\rangle=2mJ,\qquad
 \langle(\psi^2-z)(-D^2U)\rangle=2m g_* .
 \tag{3}
$$
原稳态零模等式 $\langle\psi^3\rangle=18ag-18\tau m$ 给
$$
 18ag = \langle(\psi^2-z)W\rangle+2m(9\Lambda-d),
 \qquad
 (18ag)^2\le d\big[Y+4(9\Lambda-d)^2\big].
 \tag{4}
$$
最后一步先以 $\sqrt{(d-m^2)Y}$ 支付第一项，再在两维中用 Cauchy。若只用 $\psi-m$ 而未扣去 $U$，代价中会以普通功率 $z$ 代替较小的剩余功率 $d$。这个区别决定下表能否闭合。

## 3　同一得分在径向方程中的第二次消除

令 $n=\#B_R/V$。由真实稳态的径向能量，利用 $\int\psi|D\psi|^2=\frac12\int\psi^2(-D^2\psi)$，
$$
 Y=18n-162g-18\tau z-z^2+9a\langle(\psi^2-z)(-D^2\psi)\rangle .
$$
式 (3) 扣掉 $U$ 后，$W$ 的二阶空间导数二范平方至多 $g-g_*$，这是硬球带限。故
$$
 (1-a^2/8)Y\le18n-18\tau z-z^2-(162-18a\sqrt d)\,g_* .
 \tag{5}
$$
确实，$-162(g-g_*)+9a\sqrt{Y(g-g_*)}\le(a^2/8)Y$，其余使用 $m\le\sqrt d$。没有在该步预设 $\psi|D\psi|^2$ 的符号。

## 4　严格复算

反设存在一行 $\tau\ge-t,\ \liminf\Lambda\le L_0$。在实现下极限的子列上 $\tau$、$z$ 有界，径向方程保证 $g,Y$ 有界，$J\le z,\ g_*\le g$。再取子列，以下各量指其极限，$n\le4.189$。初始上界为
$$
 z\le Z=6(t+L_0),\qquad
 g\le g_{\max}=\frac{4.189+t^2/[4(1/18-a^2/16)]}{8}
$$
来自前轮 SCALE 式 (1) 取吸收参数 1。由 $J\ge j,\ g_*\ge b$，式 (5) 给
$$
 Y\le Y_{\max}=
 \frac{18(4.189)+18t u-u^2-[162-5.613\sqrt{Z-j}]b}{1-.01215},
 \quad u=\min(9t,Z).
$$
初始 $j=b=0$。若 $j>Z$ 已矛盾。否则按式 (2) 在单位球按半径分成 1024 段，段 $[p_-,p_+]$ 对 $J$ 的下端贡献为
$$
 \frac{4(3.14159)(p_+^3-p_-^3)}{3 c(9p_+^2;L_0,Y_{\max},g_{\max})},
$$
对 $g_*$ 另乘 $p_-^2$。这是极限球体积的不等式，格点边界层为零体积分数。$c$ 对所置参数单调，因而用端点下包。脚本有理开根号向上，段贡献向下。重复五次得到新的 $j,b,Y_{\max}$，每轮都保持真实下端和上端。

令 $D_0=Z-j$，则 $0\le d\le D_0$。由 $\Lambda\ge-t+(j+d)/6$，
$$
 9\Lambda-d\le9L_0-d,\qquad d-9\Lambda\le9t-1.5j-d/2 .
$$
两个上端中至少有一个非负。对 $A=9L_0$ 或 $9t-1.5j$，$B=1$ 或 $1/2$，函数 $x[Y_{\max}+4(A-Bx)^2]$ 在 $x\ge0$ 非减，因为导数下界为 $Y_{\max}-4A^2/3$，逐行验证。由式 (4) 必须满足
$$
 (5.6118 b)^2\ \le\
 D_0\{Y_{\max}+4\max[(9L_0-D_0)^2,(9t-1.5j-D_0/2)^2]\}.
$$
同目录运行 feedback.py，八行不等式全部发生严格矛盾，左减右最小超过 .21。以 $t=.25$ 为例，$J>1.13623,\ g_*>.45229,\ Y<9.17103$，矛盾余量大于 .23。常数 $5.6118<18a<5.613$，$3.14159<\pi$ 也可用同批 sync.py 的整数根号与 Machin 公式验证。

这排除了一个只靠平均恢复力消失来获得临界性的分支，没有排除零场稳态通过足够强的非零模反馈进入临界。该证明是解析的实际三维结论，未引入额外轨迹、外场校准或相机资源，也未声称 Gate D 通过。

