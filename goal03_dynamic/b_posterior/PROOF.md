# 用完整路径的方向后验限制 DD 差权

原三维主动连续稳态中，长度 $h=.004$ 的完整场路径也只允许有限的方向判别。对正反路径各半的混合律，方向的后验均值满足
$$
 E\eta_h^8\le .00027589452637985641,\qquad
 \|\eta_h\|_8\le .35899870795539684500.
$$
作尺度比较，$.4\times1.171432h/2=.0009371456$。下文单独推导八阶界，无需这个比较式。只改进 [一帧传播](../../goal03r21/edge.md) 中的 DD 费用，保留原相机、物理动力学及三个壳的次序。

## 1　方向后验鞅

记 $B$ 为漂移，噪声为 $\sqrt2\,dW$，$v=B-\nabla\log\mu$。先等概率取方向 $\sigma=\pm1$，然后从同一个 $\mu$ 出发，分别按漂移 $B-v+\sigma v$ 演化。由稳态时间反演，任意时长 $t$ 上两律 $P_t,Q_t$ 互为整段时间倒序，每个时刻在混合律 $M$ 下仍有边缘 $\mu$。在完整状态路径的前缀信息 $\mathcal F_t$ 下，
$$
 \ell_t=\log(dP_t/dQ_t)
      =\int_0^t v(X_s)\cdot[dX_s-(B-v)(X_s)\,ds],\qquad
 \eta_t=E_M[\sigma\mid\mathcal F_t]=\tanh(\ell_t/2).
$$
正反扩散及光滑正密度条件沿用 [research159](../../research159/proof.md) 与 [research200](../../research200/proof.md)。在球内停时比较有界漂移差得到上式，再由两方向都不爆炸逐球取极限。无需假定全局指数矩。混合律下将漂移条件期望投影到 $\mathcal F_t$，减去 $(B-v+\eta_t v)(X_t)\,dt$ 后的增量除以 $\sqrt2$ 是连续鞅增量，括号为 $I\,dt$，记作 $d\widehat W_t$。平稳有限能量确保可积性。于是 $d[\ell]_t=2\|v(X_t)\|^2dt$，Itô 公式中漂移抵消，
$$
 d\eta_t=\frac{1-\eta_t^2}{\sqrt2}\,v(X_t)\cdot d\widehat W_t,\qquad \eta_0=0 .
$$
更少的读数信息可由条件 Jensen 继承矩上界。应用 DD 时仍保留隐藏全场，因为力依赖完整状态。

## 2　将高阶估计归约到二次流的四范

用同一 [Hodge 分解](../hodge/PROOF.md) $v=U+T$。本地只使用两个真实稳态量
$$
 \mu\|T\|^2\le a=.018756194074427138,\qquad
 (\mu\|U\|^4)^{1/4}\le u=1.88423966909549 .
$$
分别来自 [paired](../local_residual/paired.json) 的 squared_upper 和 [basis](../controlled_tilt/basis.json) 的 A.full.U4。后者与 B.full.U4 相同，由 [full(4,None)](../damped/prices.py) 在 [倾斜矩](../controlled_tilt/basis.py) 下得到，未投影隐藏模。两者只涉及物理边缘，不需合并不同的最优耦合。

设 $f$ 在 $[-1,1]$ 偶、凸、连续可微、分段二阶连续可微，$f(0)=0$。取正数 $\kappa,\rho$ 使
$$
 w(x)=\tfrac14(1-x^2)^2f''(x),\quad
 0\le w<1,\quad w/(1-w)\le\kappa\sqrt f,\quad x^8\le\rho f(x).
$$
记 $Y(t)=E_M f(\eta_t)$。导数连续排除局部时原子，二阶导数的有限个接点在 $d[\eta]$ 下不占质量。由 Itô 公式，$Y$ 非降且几乎处处有
$$
 Y'=E_M w(\eta_t)\|U+T\|^2
 \le a+E_M\frac{w(\eta_t)}{1-w(\eta_t)}\|U\|^2
 \le a+\kappa u^2\sqrt Y .
$$
第一步上包的逐点差为 $(1-w)\|T-\frac w{1-w}U\|^2$，第二步用 Cauchy。该配方避免对未知速度残差收取高阶矩，不要求后验和场独立。最后 $E_M\eta_t^8\le\rho Y(t)$。

## 3　逐区间确定性证书

[bound.py](bound.py) 的 barrier 取 $N=10000$，$S=9\cdot10^{28}$，$\kappa=p/q$ 遍历 $7/4,2,9/4,5/2,3,4$。在 $[0,1/20]$ 置 $f(x)=A^2x^4$，$A=19\kappa/60$。由 $3A(1+\kappa A/400)\le\kappa$ 得 $w\le\kappa\sqrt f/(1+\kappa\sqrt f)$。其余正半轴以常曲率分段，负半轴偶延拓。记 $F_i=2N^2S f(i/N),\ D_i=NS f'(i/N)$。这两个整数由种子端精确初始化，令
$$
 R_i=\lfloor S\sqrt{f(i/N)}\rfloor,\qquad
 C_i=\left\lfloor\frac{4SpR_iN^4}{(Sq+pR_i)(N^2-i^2)^2}\right\rfloor.
$$
在 $i\ge .99N$ 时改为 $C_i=0$。格内曲率 $f''=C_i/S$，故 $F_{i+1}=F_i+2D_i+C_i$，$D_{i+1}=D_i+C_i$。因 $f$ 非降且 $(1-x^2)^2$ 非增，左端条件控制整格。$\rho$ 取种子区间的右端 $x^4/A^2$ 及其余各格的 $((i+1)/N)^8/f(i/N)$ 最大值，向上舍入至 $1/S$。

时间分为 $m=8192$ 格，$\delta=h/m$，取 $S_t=10^{23}$，$V=\lceil\delta a S_t^2\rceil,\ W=\lceil\delta\kappa u^2 S_t\rceil$。若 $\sqrt{Y(j\delta)}\le x_j/S_t$，由非降性，全格微分不等式的右端可取末时刻。解相应二次不等式得
$$
 x_0=0,\qquad x_{j+1}=
 \left\lceil\frac{W+\lceil\sqrt{W^2+4(V+x_j^2)}\rceil}{2}\right\rceil.
$$
每格以右端的 $\rho (x_{j+1}/S_t)^2$ 在六个函数及平凡上界 1 中取小。八次根以 $10^{18}$ 放大后连续三次整数平方根向上取整。输出 norm_grid 每 32 格列一个上端，任意缩短的区间可取最近右端。这是对连续不等式的上包，不引入物理积分时间步。

## 4　回到同一无序对

按 [edge](../../goal03r21/edge.md) 记 $u_i=K_i+3,\ K=(9,18,45)$，$r=(.115,.195,.92)$，$\beta_i=h|81-2u_i|/2$。写 $\operatorname{sinhc} x=\sinh(x)/x$，零点取 1。则
$$
 k_i(s)=r_i(1-s)e^{.162s}
 \frac{\operatorname{sinhc}(\beta_i(1-s))}{\operatorname{sinhc}(\beta_i)} .
$$
上式比值随 $\beta_i$ 非增，由 $x\coth x$ 单调可知。故 $i<j$ 时
$$
 0\le k_j-k_i\le (r_j-r_i+r_i\epsilon_i)(1-s)e^{.162s},
 \qquad\epsilon_i=1-1/\operatorname{sinhc}(\beta_i).
$$
取 $t=hs,\ \mathcal D=D_i(X_0)X_l(0)D_j(X_t)$，$l$ 是余腿。原 DD 括号正好是 $E_{P_t}\mathcal D-E_{Q_t}\mathcal D=2E_M\eta_t\mathcal D$ 的实部。按 $8,8/3,8,8/3$ 作 Hölder，其绝对值至多 $2\|\eta_t\|_8 A_i B_l A_j$。三对的 DD 费用为 $2h\,\mathrm{DD}_{ij} A_i A_j B_l$，其中
$$
 \mathrm{DD}_{ij}=(r_j-r_i+r_i\epsilon_i)
 \int_0^1 (1-s)e^{.162s}\|\eta_{hs}\|_8\,ds .
$$
以每格右端上包后验范和指数，精确积分线性因子 $1-s$。指数保留 0 到 10 阶再加两倍第 11 阶。sinhc 取 $j=0,\ldots,6$ 的 $x^{2j}/(2j+1)!$ 再加两倍 $j=7$ 项。两级数的余项相邻比均小于 $1/2$。积分上端 .14687046985938554112，三对 01、02、12 的系数上端依次 .01178616616138893954、.11826725680944345685、.10651011074618764066。这里只替换原 DD 项的 $d/\pi+b$，DX、V、VX 不变。

仓库根运行 `python -B -X utf8 goal03_dynamic/b_posterior/bound.py`，与 [checked.json](checked.json) 比对。继承两个输入的抽样、截断及数值保护条件。无新增样本、轨迹或确认集访问。初态与离散步误差仍需另付，该界本身不能给出原开发数据的 KL 区间或临界指数。
