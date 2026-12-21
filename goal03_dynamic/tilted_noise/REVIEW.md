# 零谐波加权耗散的独立复核

核对 [energy.py](../tilted/energy.py) 的漂移项、零列噪声、算子分块、切线和坏事件概率。采用原三维球截断、物理梯度和 [Stein 协方差](../stein/PROOF.md)。下文只验证该层推导，完整 HS 上端仍须另核相应高斯矩。

## 1　把产品零谐波保留到配方之后

记 $W=X-Z=d e_0+u$，d 为有符号实数，$s^2=d^2+w^2,\ w=\|u\|,\ T=\|\nabla W\|^2$，$Z=Z_0e_0+\phi$，$H=Z+W/2$。直接展开三次差和梯度平方差给
$$
 -\langle W,B(X)-B(Z)\rangle
 =s^2+T+\tfrac12\|HW\|^2+\tfrac1{24}\int W^4
       -2g\langle W\nabla W,\nabla H\rangle,\quad g=.02 .
$$
令 $P_k=E_v w_{|v\cdot k|}$，其中 v 取 [面上对角的十二个方向](../burn_stein/PROOF.md)。令 $U=\sum_kP_k|(HW)_k|^2$。对 H 乘任意实系数 y 后沿用有理 Gram 不等式，得到
$$
 \tfrac4{27} y\,\langle W\nabla W,\nabla H\rangle
 \le y^2 U+\tfrac{2C}{27}T,\qquad C=30.675 .
$$
判别式非正给 $\langle W\nabla W,\nabla H\rangle^2\le (27C/2)UT$。因此对 $r\ge1$，主动项损失至多 $U/(2r)+27Cg^2rT$。这里 $27Cg^2=.33129$，$P_0=.6138$，所有 $P_k\le19999/20000$。非零产品谐波余下的平方系数非负。保留均匀项，并用 $\int W^4\ge s^4$，可得
$$
 -\langle W,B(X)-B(Z)\rangle\ge
 s^2+(1-.33129r)T+s^4/24+
 h[Z_0 d+\langle\phi,u\rangle+s^2/2]^2,\quad h=(1-.6138/r)/2 .
$$

令 $Q_\phi=\sum_{i\ne0}|\phi_i|^2/K_i$（计正负模），则 $|\langle\phi,u\rangle|^2\le Q_\phi T$。取 $0\le\eta<1,\ \beta>0$，对 $Z_0d$ 分解成上述方括号、$-\langle\phi,u\rangle$、$-s^2/2$ 三项，作加权 Cauchy。可得逐场
$$
 \frac{Z_0^2 d^2}{h^{-1}+Q_\phi/\beta+6/(1-\eta)}
 \le h[Z_0 d+\langle\phi,u\rangle+s^2/2]^2+\beta T+(1-\eta)s^4/24 .
$$
故令 $\alpha=1-.33129r-\beta>0$，$c=(h^{-1}+T_0/\beta+6/(1-\eta))^{-1}$，$m=1+\mathbf1_{Q_\phi\le T_0} c\min(Z_0^2,L)$，可保留 $md^2+w^2+\alpha T+\eta s^4/24$。这里的 $6/(1-\eta)$ 来自 $24(1/2)^2$。权重仅在测试恒等式之后用于上界，生成元没有作用于指示函数或 m。

## 2　加权噪声及支持线

沿用 $S=Es^p,\ J=Es^{p-2}T,\ A=Es^{p-2}(md^2+w^2),\ \zeta=1-2/p,\ \theta=1-1/p$。因为 $w^2\le T/9$，
$$
 E(ms^p)\le A+cLJ/9.
$$
故若 $a\ge\|\|\Delta\|_{\rm HS}^2/m^\zeta\|_{p/2}$，则 HS 贡献至多 $a(A+cLJ/9)^\zeta$。若 a 是无权上端，还可取 $aS^\zeta$。令
$D=\operatorname{diag}(m,I+tK_\perp)^{-\zeta/2}$。对 W 在各坐标上的平方份额作 Jensen，
$$
 \|D^{-1}W\|^2\le s^2[(md^2+w^2+tT)/s^2]^\zeta.
$$
因此算子贡献至多 $b(A+tJ)^\zeta$，$b\ge(p-2)\|\|\Delta D\|_{\rm op}\|_p^2$。这里上式在 $s=0$ 取连续延拓。

对固定场令 $\omega=m^{-\zeta/2},\ a_0=\omega\|\Delta e_0\|,\ o=\|\Delta\|_{\rm op},\ e=\|\Pi_\perp\Delta e_0\|,\ u_*=(1+9t)^{-\zeta}$。把 $D\Delta^2D$ 按零模和垂直补空间分为两块，其交叉块范数至多
$$
 \sqrt{u_*}\,\omega\|\Pi_\perp\Delta^2 e_0\|
 \le\sqrt{u_*}\, e(a_0+o).
$$
另有 Cauchy 上端 $\sqrt{u_*}a_0o$。用这两个交叉界的较小者，配上 $a_0^2,u_*o^2$ 两对角，得到非负定的二阶矩阵。它的最高特征值的 $p/2$ 次幂不超过迹幂。逐项按闭路展开后均为非负单项式，此时才用未截交叉项代回并以 Hölder 分配 p 范数。在该算法里用 $e_p\le r_p/1.439$、$o_p$ 的无权上端和 [零列价格](PROOF.md) 加上坏事件补偿所得 $z_p\ge\|a_0\|_p$，故交叉项可写为 $\sqrt{u_*} e_p(z_p+o_p)$。还可独立应用
$D^2\preceq u_* I+(1-u_*)\omega^2 e_0e_0^*$，得 $u_*o_p^2+(1-u_*)z_p^2$。用于这个变体时可先取 $z_p\leftarrow\min(z_p,o_p)$，$u_*$ 的上舍入取至多 1。

记 $C_*=cL/9$，$R=.00141911$。总不等式为
$$
 A+\alpha J+\eta S^{1+2/p}/24\le
 a(A+C_*J)^\zeta+b(A+tJ)^\zeta+R S^\theta .
$$
取切点 $A=S=x^p,J=zx^p$，$x>0,z\ge0$，令 $v=a(1+C_*z)^{-2/p},\ w_*=b(1+tz)^{-2/p}$。右侧取切线上界，左侧四次项取切线下界。若 $k=1-\zeta(v+w_*)/x^2\ge0$，可用 $kA\ge kS$。所得支持线
$$
 \begin{aligned}
 [k+(1+2/p)\eta x^2/24-\theta R/x]S
 &+[\alpha-\zeta(C_*v+tw_*)/x^2]J\\
 &\le \tfrac2p x^{p-2}[v(1+C_*z)+w_*(1+tz)]
    +R x^{p-1}/p+\tfrac2p\eta x^{p+2}/24 .
 \end{aligned}
$$
v 和 $w_*$ 向上舍入使左侧减小，右侧增大。保留两系数皆正的行后，右端分别除以两系数并向上舍入即可作截距。

## 3　非零场的低壳精确积分

这里的概率只在比较高斯下计算。共轭对取一个代表，每个 $K=k$ 壳共有 $m_k=n_k/2$ 个独立复模，贡献为 $m_k$ 个速率 $\lambda_k=k(k+2.974)/2$ 的指数变量之和。对 $Q_\phi=Y+V$，取 $\lambda=\lambda_9=53.883$，$Y\sim\mathrm{Gamma}(3,\lambda)$ 为最低非零壳，V 为其余 58 个独立指数之和。对所有实数 x，
$$
 \Pr(\lambda Y>x)\le e^{-x}(1+x+x^2/2).
$$
$x\ge0$ 时等号成立。$x<0$ 时右侧导数为 $-e^{-x}x^2/2$，故右侧至少 1。这允许对所有 V 统一积分，避免外层尾概率截断。

令 $G=Ee^{\lambda V}=\prod_{k>9}(1-\lambda/\lambda_k)^{-m_k}$，
$a=\sum_{k>9}m_k/(\lambda_k-\lambda)$，
$b=\sum_{k>9}m_k/(\lambda_k-\lambda)^2$。把上式在 $x=\lambda(T_0-V)$ 处对 V 积分，得到
$$
 \Pr(Q_\phi>T_0)\le G e^{-\lambda T_0}
   \left[1+\lambda(T_0-a)+\tfrac12\lambda^2((T_0-a)^2+b)\right].
$$
G 约为 68.77705024，a 约为 .08705380083，b 约为 .00038850463。下表保留上端。

| $T_0$ | 概率上端 |
|---:|---:|
| .3 | $5.176184\,10^{-4}$ |
| .4 | $4.816684\,10^{-6}$ |
| .5 | $3.719204\,10^{-8}$ |
| .6 | $2.575155\,10^{-10}$ |
| .7 | $1.659990\,10^{-12}$ |
| .8 | $1.017360\,10^{-14}$ |
| .9 | $6.005184\,10^{-17}$ |
| 1 | $3.443218\,10^{-19}$ |
| 1.2 | $1.060648\,10^{-23}$ |

下面的独立复算不调用能量程序，按指数变量逐个递推 $Ee^{\lambda V},EVe^{\lambda V},EV^2e^{\lambda V}$，以 259 阶正项级数下界消去指数。输出整数乘 $10^{-42}$ 为概率上端。

~~~python
from itertools import product
from fractions import Fraction as F
from math import factorial,ceil,prod
rates=[]
for i in product(range(-3,4),repeat=3):
    k=9*sum(x*x for x in i)
    if k<=81 and i>tuple(-x for x in i):
        rates.append(k*(k+F('2.974'))/2)
rates.sort()
lam=rates[0]
assert len(rates)==61 and rates.count(lam)==3
g,h,j=F(1),F(),F()
for r in rates[3:]:
    z=r-lam
    g,h,j=r*g/z,r*(h+g/z)/z,r*(j+2*h/z+2*g/z**2)/z
def price(T):
    b=g*(1+lam*T+(lam*T)**2/2)-h*(lam+lam**2*T)+j*lam**2/2
    return b/sum((lam*T)**i/factorial(i) for i in range(260))
for z in ('.3','.4','.5','.6','.7','.8','.9','1','1.2'):
    T=F(z)
    print(z,ceil(price(T)*10**42))
~~~

这些概率是确定积分中的坏事件质量，已经通过单列或 HS 加权积分收费。它们不构成追加抽样的失准概率。
