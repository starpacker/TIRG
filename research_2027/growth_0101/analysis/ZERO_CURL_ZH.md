# 零模的方向增量也有无条件正下界

**定理。** 取与[整块旋度证明](CURL_ZH.md)相同的原场和参数，单独删除零模 $q$，$Y=X-q$。在两个深点及 $0\le\beta\le.234$，对充分大盒，

$$
                 \boxed{\qquad \Delta_{\{0\}}\ge c\,a^2 V^{-5}.\qquad}       \tag{1}
$$

这里 $a=.18\sqrt3$ 固定。单个零模不进入主动项的梯度，前篇的混合旋度为零。这里利用稳态连续性方程，抽出主动项对非零模的二次导数，同时用三次反馈抵消未知零模速度。式 (1) 很保守，只证明该量不能精确消失或快于所有幂衰减，不能说明它有常数下界或增长。证明没有用 $P_{\{0\}}^{\rm snap}$ 的值。

## 1. 真实速度与恒定系数微分算子

写 $v=b-D\partial\log\rho$，$h=v_Y$，$h^\circ=h-E[h\mid Y]$。记
$$
 A=\int Y^2,\quad G=\int|\nabla Y|^2,\quad C_3=\int Y^3,\qquad
 B=\beta q-q^3/18-qA/6-C_3/18,\qquad u=v_q-aG .
$$
因此 $b_q=B+aG$。由于 $b_Y$ 中的主动部分仅依赖 $Y$，其余力为势梯度，得
$$
 \partial_i u=\partial_q h_i,\qquad
 b_Y=Hb(Y)-(qHY^2+q^2 Y)/6 .                                         \tag{2}
$$
$i$ 是任一非零实 Fourier 方向，$H$ 去掉零模并投回尖球。将 $\operatorname{div}(\rho v)=0$ 乘 $D/\rho$ 得
$$
 0=D\partial_q u+(aG+u)(B-u)
         +D\operatorname{div}_Y h+b_Y\cdot h-\|h\|^2 .               \tag{3}
$$

取两物理频率 $k,l$，沿第一轴具有整数频标 $\lfloor.7R\rfloor,\lfloor.3R\rfloor$。$D_k^c,D_k^s$ 表示沿对应规范实余弦和正弦的坐标导数。取第三个频率 $r$，沿第二轴有频标 $\lfloor.2R\rfloor$，故 $2r$ 在球内。定义
$$
 g=4(|k|^2-|l|^2),\qquad
 \mathcal T=(D_k^c)^2+(D_k^s)^2-(D_l^c)^2-(D_l^s)^2
               -3\sqrt2\,a g (D_r^c)^2D_{2r}^c .
$$
有 $g\ge1$ 且有统一上界。因每对实模平方和为 2，$\int Y=0$，以及 $\int(\sqrt2\cos(r\cdot z))^2\sqrt2\cos(2r\cdot z)=1/\sqrt2$，
$$
          \mathcal T G=g,\qquad \mathcal T B=a g.
$$
第二式中的符号关键，因 $(D_r^c)^2 D_{2r}^c B=-1/(3\sqrt2)$。

现在对 (3) 先作用 $\mathcal T$ 再作用 $\partial_q^3$。在 $\mathcal T$ 展开中，暂时留下含任意 $Y$ 导数打在 $u$ 上的项。其余来自第一个乘积的所有项恰好为
$$
 a g(B-u)+a g(aG+u)+a[\mathcal T(GB)-gB-G\mathcal T B] .
$$
中括号中每项含至少一个 $Y$ 导数打在 $B$ 上，故至多关于 $q$ 一次。于是三次零模求导后，留下的常数恰是
$$
                        -a g/3 .                                    \tag{4}
$$

## 2. 高阶终场分部的代价

对任意固定阶 $j$ 的规范实 Fourier 坐标导数（可重复，也可含零模），任意固定 $2\le p<\infty$，有
$$
 \left\|\frac{\partial^j\rho}{\rho}\right\|_{L^p(\mu)}
 +\|\partial^j\log\rho\|_{L^p(\mu)}\le C_{j,p} V^{j/2},\qquad j\ge1 . \tag{5}
$$
这是[终场二阶分部](CURL_ZH.md)的同一证明。为明确高阶情形，在其中取固定有限个方向之和为平移，指数函数保留到 $j$ 阶，余项以 $C_j(1+M_z)|\ell_z|^{j+1}$ 控制，期望为 $O_{V,j}(|z|^{j+1})$，这里 $|z|$ 可取参数向量的范数。对 $\ell_z$ 在原点的一次参数导数，任意固定阶矩范数至多 $C_p\sqrt V$。二次以上的导数至多 $C_{j,p} V$，因为随机积分的每个非零系数至多付一次 $\sqrt V$，而能量是两个系数的乘积。原漂移关于这些方向的一至三次导数向量范数至多 $C(1+\sqrt Q)$，$Q=\int X^4$，原稳态有一致的任意固定阶 $Q$ 矩。指数的导数是总阶数 $j$ 的这些因子的乘积之和，Hölder 及条件 Jensen 得第一项。对数导数由同一总阶的密度比乘积得到。有限维密度光滑严格正，以上分部也可先用紧支测试识别。

取光滑函数 $\psi(X)$，在 $\|b\|\le M$ 时为 1，$\|b\|\ge2M$ 时为 0，介于 0 到 1，只依赖 $\|b\|^2$。由[漂移二矩界](../gradient/GAMMA_ZH.md)，可固定 $M$ 使 $E\psi\ge1/2$。每个有限盒上 $\psi$ 紧支，因为径向内积中的四次势压过全部低次项。它的任意固定阶坐标导数都由 $1+Q$ 的固定多项式控制。在该支撑上，
$$
 \|\mathbf1_{\|b\|\le2M}\partial^j h\|_{L^p(\mu;\ell^2)}
 +\|\mathbf1_{\|b\|\le2M}\partial^j u\|_{L^p(\mu)}
       \le C_{j,p} V^{j/2},\qquad j\ge0 .                            \tag{6}
$$
确实，得分向量需在 (5) 中多一次导数和至多 $C V$ 个坐标，再乘 $D$，合计至多 $C V^{j/2}$。原漂移本身已被截断，更高导数及 $G$ 由势能矩支付。

## 3. 所有余项都只由隐藏方向流支付

以 $\psi\rho$ 测试第 1 节求导后的等式，不对 $\psi$ 求稳态方程。除 (4) 外只剩以下三类。

1. 乘积中有 $Y$ 导数落在 $u$ 上。用 (2) 把其中一个这样的导数换成 $\partial_q h_i$，总阶不变。
2. $b_Y\cdot h$ 或 $\|h\|^2$ 的导数。$b_Y$ 关于 $q$ 至多二次，所以每个非零项都至少有一个 $h$ 因子承受了 $q$ 导数。
3. $D$ 乘的散度项。对 $D\partial_q u$ 同样用 (2)，对 $D\operatorname{div}_Y h$ 已有三个 $q$ 导数。

前两类挑出上述一个被求导的 $h$，设它承受了 $j\ge1$ 个导数，包括至少一个 $\partial_q$。因此可在分布意义下换成 $\partial^j h^\circ$，而其余因子保持原来的光滑形式。将这 $j$ 个导数全部移到测试密度与其余因子上。若另一因子已有 $d$ 个导数，则 $d+j\le6$。由 (5)–(6) 及截断的导数界，移完后除以 $\rho$，其余因子的联合二矩范数至多 $C V^{(d+j)/2}\le C V^3$。有向量内积时直接在向量范数上作 Cauchy，(6) 已包含所有分量。第三类移完至多七个导数，取向量二矩时散度至多再付 $\sqrt V$，连同 $D$ 共至多 $C D\sqrt V V^{7/2}=C V^3$。这些步骤没有要求 $E[h\mid Y]$ 有普通导数。

由 (4) 得
$$
 \frac{|a|g}6\le \frac{|a|g}3 E\psi
               \le C V^3\|h^\circ\|_{L^2(\mu;\ell^2)} .
$$
平方后乘 $V$，由原始双帧恒等式得到 (1)。

[符号核验](check_zero_curl.py)检查真实模的空间平均、乘积导数中不含 $\partial_Y u$ 的部分、保留项及体积阶数。高阶分部是解析证明，不依赖数值逼近。
