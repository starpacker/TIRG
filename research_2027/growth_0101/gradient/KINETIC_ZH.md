# 乘积的单因子导数与原热轨道的速度

沿用[原热轨道](../hidden/TIME_ZH.md)及[主动项的时间估计](../hidden/METRIC_ZH.md)的记号，$V=R^3$，$D=1/V$，$X$ 为三维原尖球、零外场、$a=.18\sqrt3$ 下的真实稳态。记 $P_*=P_B^{\rm snap}$，$\Lambda=1+\log(1+\log(2+R))$。

**定理。** 在 $0\le\beta\le .234$，$0<t\le1$，
$$
 \boxed{\quad E\|b(X_t)-b(X_0)\|^2\le C\Lambda^2 t,\qquad
 E\|X_t-X_0\|_4^4\le C\Lambda^2 t^2 .\quad}                        \tag{1}
$$
对[交叉稳态式](GAMMA_ZH.md)的固定长波块与 $F(Y)=L b(Ex+Y)$，
$$
 \Gamma_B+V E\|Lb\|^2+V E\|F\|^2
      \le C(\chi_B+\Lambda^{4/5} V^{2/5}P_*^{3/5}).                 \tag{2}
$$
只删零模时，两深点 $.15625,.234$ 均有
$$
 \boxed{\qquad
 \Delta_{\{0\}}\le C\chi_{\{0\}}\le
 C'\big(1+\Lambda^{2/5}V^{1/5}P_*^{4/5}\big).
 \qquad}                                                            \tag{3}
$$
在第一点 $\beta=.15625$，对整个七维块（零模和第一壳）也有 (3)，只需把式中单坐标下标同时换为整个块。若 $P_*=O(V^\alpha)$，右端体积幂为 $(1+4\alpha)/5$，另有双对数因子。式 (3) 与[无对数的时间估计](../hidden/METRIC_ZH.md)可取较小者。这里没有排除两项都广延。

## 1. 带内乘积的单因子导数

对任意两个实带内场 $f,g$，任一物理坐标导数 $\partial_j$，有
$$
 \|g\,\partial_j f\|_2
     \le C\Lambda\|gf\|_2+C R^{-5}\|f\|_2\|g\|_2 .                   \tag{4}
$$
这里所有范数都是空间概率 Haar。若允许 $\Lambda$ 换成 $\log(2+R)$，则可完全去掉末项。下面证明更强的双对数版本。

在平行第 $j$ 轴的一条直线上记物理坐标为 $x$，$F_0=fg$，带宽至多 2。若某因子恒零则直接成立。在其余直线上作复延拓，定义
$$
 M(x)=\sup_{z\in\mathbb C}|F_0(x+z)|e^{-5|z|}.
$$
沿这条直线有 $\|M\|_2\le C\|F_0\|_2$。取频率上在 $[-2,2]$ 恒为 1、支撑于 $[-3,3]$ 的光滑函数。其逆变换 $k$ 满足
$|k(s+i b)|\le C(1+|b|)^2e^{3|b|}(1+|s|)^{-2}$，由两次分部积分即得。将 $F_0$ 周期延拓，以欧氏卷积再现复值 $F_0(x+z)$，乘 $e^{-5|z|}$ 后由 $C\int(1+|y|)^{-2}|F_0(x-y)|dy$ 一致控制。对直线再对其余坐标积分，得全空间同样的二范数界。

固定 $F_0(x)\ne0$。$z_i$ 表示 $f(x+z)$ 的零点，重根重复计算，也是 $F_0(x+z)$ 的零点。半径 $2r$ 的 Jensen 圆均值公式给
$$
 \sum_{|z_i|\le r}\log\frac{2r}{|z_i|}
         \le 10r+\log\frac{M(x)}{|F_0(x)|}.
$$
边界有零点可由稍大半径取极限。$r\ge1$ 时将 $1<|z_i|\le r$ 按二进半径分层，每层计数后除以该层半径，得到
$$
 \sum_{1<|z_i|\le r} |z_i|^{-1}\le
 C\left(1+\log r+\log\frac{M(x)}{|F_0(x)|}\right).
$$
对 $|z_i|\le1$，在 $r=1$ 的式子中取指数。由于各因子 $2/|z_i|\ge2$，其和不超过乘积（空集单独处理），故 $|F_0(x)|\sum_{|z_i|\le1}|z_i|^{-1}\le C M(x)$。

取 $\log(2+R)\le r\le2\log(2+R)$，避开圆上零点。令
$$
 N_f=C\sqrt V\|f\|_2,\qquad N_g=C\sqrt V\|g\|_2 .
$$
由完整三维 Fourier 级数和 Cauchy 有 $|f(x+z)|\le N_f e^r$ 于 $|z|\le r$，且 $|g(x)|\le N_g$。在圆盘内把 $f(x+z)$ 除以所有内部零点的因子
$r(z-z_i)/(r^2-\bar z_i z)$，所得无零点函数记为 $h(z)$。这些因子在边界模长 1，故 $|h|\le N_f e^r$ 且 $|h(0)|\ge |f(x)|$。非负调和函数 $\log(N_f e^r/|h|)$ 在圆心的梯度模至多圆心值乘 $2/r$，直接对 Poisson 公式求导可得。各零点因子在圆心的对数导数模至多 $2/|z_i|$。因此
$$
 |g(x)f'(x)|\le C (1+\log r)M(x)
      +\frac{2}{r}|F_0(x)|\log\frac{N_f N_g}{|F_0(x)|}.
$$
用 $\log(N_fN_g/|F_0|)\le 9\log R+\log_+(R^{-9}N_fN_g/|F_0|)$，并用 $t\log_+(1/t)\le1$。第二项至多 $C M(x)+C R^{-6}\|f\|_2\|g\|_2$。积分即得 (4)。若只求单对数无余项版本，可直接写 $f=e^{-i n x/R}p(e^{ix/R})$，$n=\lfloor R\rfloor$，$\deg p\le2n$。每个非零根选 $|\operatorname{Re} z_i|\le\pi R$，对数导数贡献至多 $R^{-1}|1-e^{i z_i/R}|^{-1}$，在 $|z_i|\le R$ 时为 $O(1/|z_i|)$，其余为 $O(1/R)$。零根也只给 $1/R$。用前面半径 $R$ 的零点和即得。

## 2. 主动项只在初始时刻需要加权导数

令 $u=(I-.12K)^{-1}b$，$K$ 为空间负 Laplacian。对每个 $\partial_j X$ 与 $u$ 连续用两次 (4)，再用[实际耗散式 (7)](SPATIAL_ZH.md)及 $\|\partial_i u\|\le\|u\|$，
$$
 E\|b\nabla X\|^2\le C\Lambda^4 E\|u\nabla X\|^2
          +C\Lambda^2 R^{-10} E[\|u\|^2\|X\|^2]\le C\Lambda^4 .      \tag{5}
$$
这里 $b=u-.12Ku$，将两个空间导数都落在 $u$，另一因子保持 $\partial_j X$。

令 $B(X)=\beta X+aP|\nabla X|^2$，$U=9\|\nabla X\|^2/2+\int X^4/72$，$b=-\partial_X U+B$。写 $b_t=b(X_t)$，$N_t$ 为原噪声增量，$z_t=\int_0^t b_s ds$，$X_t-X_0=N_t+z_t$，$Z(t)=E\|z_t\|_4^4$，$d(t)=E\|b_t-b_0\|^2$，$D_t=\int_0^t d(s)ds$。由[热项余量](../hidden/METRIC_ZH.md)第 3 节和[真实轨道式 (3)](../hidden/TIME_ZH.md)，
$$
 c Z(t)+3D_t/8\le Ct^2+\int_0^t E\langle B(X_s)-B(X_0),b_s\rangle ds .
$$
具体地，先沿 $N_t$ 展开 $U$，二次热项由原稳态公式抵消。沿 $z_t$ 的剩余给 $c Z(t)$，交叉误差中 $t b_0$ 用条件平均得到 $O(t^2)$，余下 $z_t-t b_0$ 用 $D_t/8+Ct^2$。

将积分中的 $b_s$ 拆成 $b_s-b_0$ 和 $b_0$。前一项由 $E\|B(X_s)-B(X_0)\|^2\le C(s+\sqrt{Z(s)})$ 支付，至多 $d(s)/8+C(s+\sqrt{Z(s)})$。后一项展开为
$$
 E\left[\beta\langle b_0,z_s\rangle
   +2a\langle b_0\nabla X_0,\nabla z_s\rangle
   +a\int b_0 |\nabla(X_s-X_0)|^2\right].
$$
线性噪声因独立零均值消失。由 (5)、$E\|z_s\|^2\le Cs^2$ 及带内四范数导数界，上式至多 $C\Lambda^2s+C\sqrt{Z(s)}$。合并得
$$
 D_t+Z(t)\le C\Lambda^2 t^2+Ct\sup_{r\le t}\sqrt{Z(r)}.
$$
对左侧先取时间上确界，用 Young 吸收再代回。由平稳性 $d(t)\le4D_t/t$，且 $E\|N_t\|_4^4\le Ct^2$，得到 (1)。

## 3. 在原稳态上插值

按[真实轨道第 3 节](../hidden/TIME_ZH.md)，$\mathcal L F$ 的时间增量二矩至多
$C[d(t)+(E\|X_t-X_0\|_4^4)^{1/2}+t]\le C\Lambda^2 t$。这里 $\mathcal L$ 为完整场生成元。令 $u_0=\|F\|_{L^2(\mu)}$。半群恒等式 $P_t F-F=\int_0^t P_s\mathcal L F ds$ 与条件 Jensen 给
$$
 \|\mathcal L F\|_{L^2(\mu)}
        \le 2u_0/t+C\Lambda\sqrt t\le C'\Lambda^{2/3}u_0^{1/3},
$$
取 $t=\min(1,(u_0/\Lambda)^{2/3})$，$u_0=0$ 时取极限。写 $s^2=\chi_B/V$，$p^2=P_*/V$。由[交叉稳态式 (2)](GAMMA_ZH.md)得
$$
 u_0^2\le C(s^2+p\Lambda^{2/3} u_0^{1/3})
       \le u_0^2/2+C'(s^2+\Lambda^{4/5}p^{6/5}) .
$$
连同 $\|Lb-F\|_{L^2(\mu)}\le Cs$ 得 (2)。只删零模时，[有号去权式 (2)](../analysis/GROWTH_ZH.md)给
$s^2\le C(pu_0+p s+D)\le s^2/2+C'(D+\Lambda^{2/5}p^{8/5})$。乘以 $V$ 再用原始双帧界即得 (3)。[七维块证明第 6 节](../phases/SEVEN_ZH.md)在 $\beta=.15625$ 给出相同的 $s^2\le C(pu_0+p s+D)$，故以上代入对该块也成立。

[脚本](check_kinetic.py)核验复根分解、凸势交叉式和指数。未作物理积分。
