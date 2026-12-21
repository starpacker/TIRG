# 保留混合 Hessian 的正谱和相邻角矩

在原连续三维有限盒的同一 [Stein 耦合](../stein/PROOF.md) 上，记
$W=X-Z=d e_0+u,\ s=\|W\|,\ w=\|u\|,\ r=w^2/s^2,\ T=\langle W,KW\rangle$，在 $s=0$ 令 $r=0$。以
$$
 A_j^{(p)}=E s^p r^j,\qquad B_{j-1}^{(p)}=E s^{p-2}r^{j-1}T
$$
表示同一偶数阶下的场矩及梯度矩。沿用 [tilted 的输入](../tilted/mixed.json) 中的 $A_1,B_0$。本文保持 p 和一阶角矩固定，重新核算 $2\le j\le p/2$ 的上端。下表的比值均是与此前同项上端的比值，按末一位向上舍入。

| p | 新 $\|w\|_p$ | 新 $Ew^p$ | $Ew^p$ 比值 | $Ew^{p-2}T$ 比值 |
|---:|---:|---:|---:|---:|
|4|.112193|.000158438|.999999|1|
|6|.163165|.000018869|.942640|.933474|
|8|.211383|.000003987|.866221|.856035|
|10|.260917|.000001463|.777216|.772211|
|12|.313604|.000000905|.699432|.658494|
|14|.377120|.000001177|.523828|.415418|

四阶基本持平，因为该阶只用纯非零模测试，二阶方向块退化为秩一。表中所有量均为未观测真实过程与比较高斯之间的**静态位移**费用，不能直接推出跨时余项的大小或符号。

## 1　有符号的二阶方向块

省略阶数 p 的上标，取 $l=2j,\ k=p-l,\ f=l/p,\ \zeta=1-2/p,\ \theta=1-1/p$。对 $s^k w^l/p$ 使用同一联合弱生成元。记 $P$ 为非零模正交投影，$v=W/s,\ z=u/s$，有 $v^\top z=z^\top z=r$。将 Hessian 乘以 $p/(s^{p-2}r^{j-1})$，得到
$$
 kr I+lP+G,\qquad
 G=k(k-2)r vv^\top+l(l-2)zz^\top/r+kl(vz^\top+zv^\top).
$$
对 $s=0$ 或 $r=0$ 用原多项式的连续值。G 在两条方向张成的空间外为零。两特征值（必要时补零）的和与积为
$$
 L(r)=k(k-2+2l)r+l(l-2),\qquad
 -2kl(p-2)r(1-r).
$$
行列式来自两方向的 Gram 行列式 $r(1-r)$ 与系数矩阵行列式的乘积。只保留正谱，用 $\Delta=\sqrt{I+M}-I$ 得
$$
 {\rm tr}(G\Delta^2)\le\Phi(r)\|\Delta\|_{\rm op}^2,\quad
 \Phi(r)=\tfrac12[L(r)+\sqrt{L(r)^2+8kl(p-2)r(1-r)}].
$$
这保留了 W 与 u 的夹角。若逐项取绝对值再分配同一算子上端，得到的旧系数为 $(p-2)(kr+l)$。在 $kl>0,\ 0<r<1$ 时旧系数严格较大，由将该系数代入特征多项式即可检验。

在 $t\in(0,1)$ 对 $\Phi$ 作切线，记 $\Phi(r)\le b_0+b_1r$。根下的二次式为 $C_2r^2+C_1r+C_0$。$C_1^2\ge4C_2C_0$ 保证根号函数在这一区间凹。程序核验 $C_2\ge0$ 并对根式向下取整后，分别用
$(C_1t+2C_0)/(2\sqrt{C_2t^2+C_1t+C_0})$ 及
$(2C_2t+C_1)/(2\sqrt{C_2t^2+C_1t+C_0})$ 上包根式切线的两系数。$k=0$ 时直接取常数 $l(l-2)$。独立复算对 $[0,1]$ 上的有理二次式
$(b_0+b_1r)^2-L(r)(b_0+b_1r)-2kl(p-2)r(1-r)$ 核对端点及内部极小点的符号。

## 2　两条角权分别使用 Hölder

令 $Y\ge A_{j-1},\ x=A_j,\ U=A_{j+1}$。适用于 $k>0$ 的约束为 $x^2/Y\le U\le x\le Y$。纯垂直测试 $k=0$ 省去 U。定义
$$
 H=(x^{k-2}U^l)^{1/p}\quad(k>0),\qquad
 V=(Y^k x^{l-2})^{1/p}.
$$
若 $\|F\|_{p/2}\le C$，直接应用 Hölder，分别有
$$
 E s^{p-2}r^j |F|\le C H,\qquad
 E s^{p-2}r^{j-1}|F|\le C V .
$$
第一式使用 $(s^p r^j)^{(k-2)/p}(s^p r^{j+1})^{l/p}$。保留额外角矩 U，使噪声与径向漂移的 $9\alpha U$ 能在同一个切点竞争。第一式只在 $k\ge2$ 使用。

记 $a\ge\|\|\Delta\|_{\rm HS}\|_p^2,\ o\ge\|\|\Delta\|_{\rm op}\|_p^2$。常向量误差 $R=.00141911$ 仅在零模，贡献由 $kR x^\theta$ 控制。取 $\alpha=.66871$，由 [面上对角耗散](../burn_stein/PROOF.md) 得全场方向耗散至少 $s^2+\alpha T$。非零模方向沿用 [投影估计第二节](../stein_perp/PROOF.md)，即
$$
 -u\cdot[B(X)-B(Z)]\ge d_0 w^2+eT-\mathcal E-.15\,d^2\|Z\|^2,
$$
其中 $d_0=1+(H_0/50)R_\kappa\kappa$，
$e=1-(H_0/50)R_\kappa-.09^2/[.08(1-\beta)]$，
$e_0\ge\|\mathcal E\|_{p/2}$ 取 $.18^2\mathrm{exc}(p,H_0)/(.08\beta)$。$R_\kappa$、$\mathrm{exc}$ 分别是上游投影卷积与完整高斯尾矩上端。由 $B_j\ge9U$，生成元恒等式给
$$
 k(x+9\alpha U)+l(d_0 x+e B_{j-1})
 \ \le\ (ka+b_1o)H+[l(a+e_0)+b_0o]V+kR x^\theta+.15l\,E(F_*\|Z\|^2),
 \quad F_*=s^p r^{j-1}(1-r).
 \tag{1}
$$
当 $k=0$ 时第一项噪声系数恰为零。这里的 $H_0$ 是投影尾阈值，与混合矩 H 分开。

## 3　高阶角矩进入熵余项

对偶数 $p<q\le28$，任取已证 $A_i^{(q)}$ 上端，限 $1\le i\le (j-1)q/p$。写 $\rho=q/p$，则
$$
 E F_*^\rho\le Q:= A_{i,\rm up}^{(q)}
 \max_{0\le v\le1} v^{(j-1)\rho-i}(1-v)^\rho.
$$
在可用 i 上取小。$i=1$ 给出旧的角上包，更高 i 可减少高阶尾部收费。由 [熵切线](../stein_perp/PROOF.md) 且 $EF_*\le Y-x$，对 $h>0,\ 2h<2.974,\ m=Y-x_0>0,\ n=\rho/(\rho-1)$，
$$
 E(F_*\|Z\|^2)\le nm/h+
 \frac{Y-x}{h}\max\left(0,\log E_\gamma e^{h\|Z\|^2}
       +\frac{\log Q+\rho\log(1/m)}{\rho-1}-n\right).
$$
该项只使用比较高斯边缘。程序按 28 至 4 阶降序复算，每个 q 内按 j 升序。28 阶只需 $A_1$，不存在循环使用目标矩。

为取得 $q=16,18,\ldots,28$ 的输入，先在 [原条件平方根](../tilted_hs/PROOF.md) 的 2048 个零模区间读取同一无权条件图费用第 $q/2\le14$ 项。无权估计不需要方差修正。远端 $|g_0|>16$ 用
$$
 \|\Delta\|_{\rm HS}^2\le{\rm tr}|M|\le\sqrt{123}\|M\|_{\rm HS},
 \qquad
 E[\mathbf1_{|g_0|>16}\|\Delta\|_{\rm HS}^q]
 \le\sqrt{123^{q/2}\|\|M\|_{\rm HS}\|_q^q e^{-128}} .
$$
第一式逐个特征值使用 $(\sqrt{1+x}-1)^2\le|x|$。因此只需要 [原无权矩阵](../stein/noise.json) 的 q 范数。将远端加到格内 q 次矩后开根，再加全域取整误差。算子项采用 [原条件算子范数](../stein_op/checked.json)。以 $C=a+(q-2)o$，全场多项式 $s^q/q$ 给
$$
 9\alpha A_1^{(q)}\le\alpha B_0^{(q)}
 \le\max_{v\ge0} v^{q-2}(C+Rv-v^2)
 =\frac{v_*^{q-2}}q(2C+Rv_*),\quad
 v_*=\frac{(q-1)R+\sqrt{(q-1)^2R^2+4q(q-2)C}}{2q}.
$$
该式的最后形式随 $v_*$ 单调，故可向上开根。这些是为熵余项专用的高阶输入。

## 4　仿射证书与独立复算

在 $x_0=tY,\ U_0=\omega x_0$，$0<t<1,\ 0<\omega\le1$，对 (1) 右边使用加权算术几何平均。H 和 V 的上包分别为
$$
 H_0'\frac{2+(k-2)x/x_0+lU/U_0}{p},\qquad
 V_0'\frac{k+2+(l-2)x/x_0}{p}
$$
其中 $H_0',V_0'$ 为相应点上的向上开根值。$x^\theta$ 的上包为 $x_0^\theta[1+(p-1)x/x_0]/p$。于是得到 $B_{j-1}\le L(x,U)$，L 是仿射函数。取
$t(2x-x_0)\le x^2/Y\le U\le x$，依 U 的系数符号可直接消掉 U。若剩下的上包在 $x_0$ 处小于 $9x_0$，因截距正而 $B_{j-1}\ge9x$，故 $x<x_0$。对梯度矩可另选切点，在 $[0,x_{\rm up}]$ 两端取最大值。最后与同一耦合的旧上端及 $B_{j-2}$ 取小，再以 $x\le B_{j-1}/9$ 回代。

浮点只建议参数。所有证书检查使用有理数、整数开根和 [对数上包](../stein_perp/coupled.py)。独立脚本跳过搜索，重建 (1) 的各项，分别代入两条 U 边界和 x 两端，共核验 78 个递推、156 条切线。复用同一上游静态高斯矩与投影常数，未独立重建这些上游证明。原始检查表均按偶数 p 编号，steps[j].moment 和 steps[j].gradient 分别为 $A_j,B_{j-1}$ 的上端。

从仓库根依次复算并与 [checked.json](checked.json)、[extended.json](extended.json)、[verified.json](verified.json) 对照。

~~~powershell
python -B -X utf8 goal03_dynamic/transverse_tilt/check.py
python -B -X utf8 goal03_dynamic/transverse_tilt/check.py --extended
python -B -X utf8 goal03_dynamic/transverse_tilt/verify.py
~~~

没有新增样本、轨迹或时间步近似。这里处理的是连续稳态下的无符号误差，未更改相机、初态或物理驱动。
