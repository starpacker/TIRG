# 热浴与真实尖球的显式体积幂

沿用[交叉稳态式](GAMMA_ZH.md)及[漂移矩与耗散](SPATIAL_ZH.md)的 $L,H,X=x+Y,x_*=Ex,b_x=Lb(X),F(Y)=Lb(x_*+Y)$。本篇只用后文所引的逐态耗散及矩界，不需要空间递推中未指定数值的 $\delta$。记 $P_*=P_B^{\rm snap}$。

**定理。** 固定实维数的原长波块上，两个深点及整个 $0\le\beta\le .234$ 有
$$
 \boxed{\quad
 \Gamma_B+V E\|b_x\|^2+V E\|F\|^2
      \le C\big[\chi_B+\min\{ V^{1/2}P_*^{1/2},\ V^{13/30}P_*^{3/5}\}\big].
 \quad}                                                             \tag{1}
$$
只删零模时，结合[有号割线去权式 (2)](../analysis/GROWTH_ZH.md)得到
$$
 \boxed{\quad
 \Delta_{\{0\}}\le C\chi_{\{0\}}
     \le C'\left[1+\min\{V^{1/4}P_*^{3/4},\ V^{13/60}P_*^{4/5}\}\right].
 \quad}                                                             \tag{2}
$$
第二个幂在 $P_*<V^{2/3}$ 时较小。如果 $P_*$ 有界，则 $\chi_{\{0\}},\Delta_{\{0\}}=O(R^{13/20})$。这里未判定 $P_*$ 自身是否有界。

## 1. 在真实三维盒中控制尖球的四范数代价

证明
$$
                   \|P f\|_4\le C R^{1/4}\|f\|_4 .                   \tag{3}
$$
仅本节用单位尺度角变量 $y/R$ 和整数频标，范数仍是概率 Haar。设带宽 $m$ 满足 $1\le m\le cR$，$c$ 为充分小的固定常数，$u$ 的 Fourier 支撑在 $||j|-R|\le C_0m$。则
$$
                   \|u\|_4^4\le C R m^2\|u\|_2^4 .                  \tag{4}
$$
将该壳分成固定有限个角片，每片内有同一个单位方向与所有频率的点积至少 $R/3$。只需逐片证明再用三角不等式。对同片两根之和 $l$ 有 $|l|\ge2R/3$。求 $u^2$ 的 Fourier 系数时，每个 $l$ 至多有 $C R m^2$ 个分拆。给每个可行的 $j$ 套单位立方体，所有立方体都在以 $0,l$ 为中心、厚度扩大常数倍的两个壳的交中。沿 $l$ 的坐标由两个半径平方相减限制在长 $O(m)$ 的区间内，对每个该坐标，正交平面内的半径平方范围长至多 $C Rm$，故截面积至多 $C Rm$。逐 $l$ 用 Cauchy 后求和得到 (4)。

下面把 (4) 用于厚度 $m$ 的平滑壳算子 $S_m$。设符号支撑在上述壳，$k$ 阶导数为 $O_k(m^{-k})$，$m$ 为整数。对 $m=1$ 允许任意模长至多常数的壳符号，直接由 (4) 给出所需结果。对 $m\ge2$ 将角环面均分成 $m^3$ 个小立方体 $Q_i$，中心为 $z_i$。取带宽至多 $C m$ 的三角多项式 $\psi_i$，在 $Q_i$ 上 $|\psi_i|\ge1$，且
$$
 |\psi_i(z)|\le C_N(1+m\operatorname{dist}(z,z_i))^{-N}.
$$
可以取实非负 Schwartz 函数，其 Fourier 支撑紧且函数在 $[-\pi,\pi]^3$ 上至少为 1，按 $m(z-z_i)$ 放缩后周期化。增大 $C_0$ 并相应减小 $c$，式 (4) 适用于 $\psi_i S_m f$。

记 $d(i,j)$ 为周期格上两盒编号的距离。有
$$
 \|\psi_i S_m f\|_2\le C_N\sum_j(1+d(i,j))^{-N}\|f\mathbf1_{Q_j}\|_2 .
                                                                    \tag{5}
$$
确实对 $g=f\mathbf1_{Q_j}$ 及任一坐标 $a$，算子 $S_m$ 和乘子 $e^{iz_a}$ 的 $k$ 次交换子的二范数算子界为 $C_k m^{-k}$，因为符号只作 $k$ 次单位差分及平移。把 $(e^{iz_a}-e^{i(z_j)_a})^N$ 穿过 $S_m$，在 $Q_j$ 内该差模长至多 $C/m$，故
$\|(1+m\operatorname{dist}(z,z_j))^N S_m g\|_2\le C_N\|g\|_2$。再用 $\psi_i$ 衰减和三角不等式即得 (5)。

取 $N>3$，由 (4)、(5)、离散 Young 和每个格的概率体积，
$$
 \|S_m f\|_4^4\le C R m^2\sum_i\|\psi_i S_m f\|_2^4
       \le C R m^2\sum_j\|f\mathbf1_{Q_j}\|_2^4
       \le C(R/m)\|f\|_4^4.
$$
取平滑阶跃函数 $\theta$，在 $(-\infty,0]$ 为零，在 $[1,\infty)$ 为一。将尖球按 $\theta((R-|j|)/m)$ 从 $m=1$ 到 $m$ 约为 $cR$ 的二进宽度逐层作差。最外层残差厚度 1，最内层是尺度 $R$ 的平滑球，后者核的一范数一致有界。各壳代价 $C(R/m)^{1/4}$ 可作几何求和，得到 (3)。去掉固定维的低频投影仍有同一上界。

## 2. 将三次测试拆成两部分

恢复物理变量。记 $f$ 为 $F$ 的任一实坐标，$e$ 为相应规范基，$B=x_*+Y$，$K=-\Delta$ 为空间算子。令 $T\ge1$，$f_l$ 只将 $f$ 中的 $B^3$ 换成 $c_T(B)=T^3 c(B/T)$，$c$ 光滑紧支撑且在 $[-1,1]$ 上为三次幂。令 $f_h=f-f_l$。目标是
$$
 \|\mathcal L f_h\|_{L^2(\mu)}\le C/T,\qquad
 \|\mathcal L^2 f_l\|_{L^2(\mu)}\le C T V^{1/12}.                      \tag{6}
$$
令 $G=I-.12K$，$u=G^{-1}b$，$W=1+\|b\|_{G^{-1}}^2$。由[漂移矩式 (7)](SPATIAL_ZH.md)，$Q\le C W$ 且对任意固定整数 $k\ge0$，
$$
 E W^k(1+\|X u\|^2+\|u\nabla X\|^2)\le C_k .
$$
这里以及下文的常数幂 $W^j$ 均为固定有限次方，可增大。$B-X=x_*-x$ 及其空间导数由 $C W^j$ 控制上确界，故 $Xu,u\nabla X$ 可换为 $Bu,u\nabla B$。另有
$$
 \|B\|_4+\|\nabla B\|_4+\|K B\|_4\le C W^j,qquad
 |\{|B|>T\}|^{1/4}\le C W^j/T ,
$$
其中第一式在频率球外光滑延拓物理导数。

令 $d_T(t)=t^3-c_T(t)$。在 $|t|>T$ 上 $|d_T'|\le C |t|^2$，$|d_T''|\le C|t|$，其余处均为零。于是 $D|\Delta_X f_h|\le C W^j/T$，因为收迹后只需控制 $\int |B|\mathbf1_{|B|>T}$。漂移项除常数外等于
$$
 \langle e d_T'(B),H b\rangle
   = \langle G(e d_T'(B)), u\rangle -\langle e d_T'(B), L b\rangle .
$$
第二项由 $\|Lb\|_\infty\le C W^j$ 和 $\int B^2\mathbf1_{|B|>T}\le C W^j/T^2$ 控制。第一项展开 $K$ 后均支撑于 $|B|>T$，除基函数及其有界导数外，绝对值至多
$$
 C |u|\big[B^2+|B|\,|\nabla B|+|B|\,|KB|+|\nabla B|^2\big].
$$
用 $\|Bu\|+\|u\nabla B\|$ 支付一个因子，剩余因子在该支撑上的二范数由四范数界至多 $C W^j/T$。由此得 (6) 第一式。

## 3. 低幅测试的二次生成元

写 $v=\partial_X f_l$，$J=Db(X)$。各阶场导数界给出
$$
 \|v\|\le C W^j,\quad \|\partial_X^2 f_l\|_{\rm op}\le C T,\quad
 D\|\Delta_X v\|+D^2|\Delta_X^2 f_l|\le C .
$$
一次导数用 $|c_T'|\le C B^2$，二阶用 $|c_T''|\le CT$，迹用 $|c_T'''|+|c_T''''|\le C$ 与 $D\sum_i e_i^2\le C$。另用 $|c_T'|\le CT|B|$，(3) 及带内导数的光滑延拓，得
$$
 \|v\|_4+\|\nabla v\|_4+\|K v\|_4\le C R^{1/4} T W^j .
$$
主动漂移的一阶配对在投影前为 $-2a\operatorname{div}(e\nabla B)$，四范数至多 $C W^j$。

对 $\langle v,J b\rangle$，主动项用 $\|v\|_4\|\nabla X\|_4\|\nabla b\|$。三次项用
$$
 \int X^2v b=\langle u,G(X^2v)\rangle,\qquad
 K(X^2v)=X^2 Kv+2XvKX-2v|\nabla X|^2-4X\nabla X\cdot\nabla v .
$$
每个乘积均用 $Xu$ 或 $u\nabla X$ 的二范数配另两个因子的四范数。因此这两类项的稳态二矩根均至多 $C R^{1/4} T$。其余项在
$$
 \mathcal L^2 f_l=\partial^2 f_l[b,b]+\langle v,J b\rangle
    +2D\langle \Delta_X v,b\rangle+D\langle v,\Delta_X b\rangle
    +2D\operatorname{tr}((\partial^2 f_l)J)+D^2\Delta_X^2 f_l
$$
中直接用前述场导数界和 $D\|J\|_{\rm HS}^2+\|D\Delta_X b\|^2\le C W^j$ 即可。这给出 (6) 的第二式。另外 $\partial\mathcal L f_l=\partial^2 f_l\,b+J^*v+D\Delta_X v$ 给
$\|\partial\mathcal L f_l\|_{L^2(\mu)}\le C(T+V^{1/2})$。以上光滑测试在有限盒增长至多多项式，允许截断后应用稳态方程。

## 4. 只插值一侧

令 $Z=1+V E(\|F\|^2+\|b_x\|^2)$。对 $f\mathcal L f_l$ 作稳态测试，第一因子保留完整的 $f$。用 (6)、交叉扩散和 Young 得
$$
 E|\mathcal L f|^2
   \le C \big[T V^{1/12}\sqrt{Z/V}+T^{-2}+D(T+V^{1/2})\big].
$$
具体地，$E[(\mathcal L f)(\mathcal L f_l)]$ 由稳态乘积式估计，$E[(\mathcal L f)(\mathcal L f_h)]$ 由 (6) 第一式吸收一半。当 $V^{-5/12}\sqrt Z\le1$，取 $T=(V^{-5/12}\sqrt Z)^{-1/3}\le V^{5/36}$。其余情况用[原交叉测试第 2 节](GAMMA_ZH.md)的 $E|\mathcal L f|^2\le C$。于是
$$
 \|\mathcal L F\|_{L^2(\mu)}\le C V^{-5/36} Z^{1/6}.
$$
交叉稳态式给 $Z\le C(\chi_B+\sqrt{P_*}V^{13/36} Z^{1/6})$。吸收 $Z^{1/6}$ 后即得 (1) 第二个幂。只删零模时去权式给
$\chi_{\{0\}}\le C(1+\sqrt{P_* Z}+\sqrt{P_*\chi_{\{0\}}})$。吸收几何均值后得 (2)，因为 $P_*\le CV$ 时 $P_*\le C V^{13/60}P_*^{4/5}$。第一个幂沿用先前估计。

[脚本](check_shell.py)核对球壳计数、生成元乘积恒等式和各体积幂。没有作物理积分。
