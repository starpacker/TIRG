# 早端共同质量项的精确消去

原三维连续稳态中，两个不同非零模的早端漂移若以相反系数相加，均匀场对这两个模的质量修正严格抵消。第一格的 a、d 组合由原来的 $.249864$ 降至 $.161479$，已含两条半群梯度。只有系数之和为零的部分可以用这组新价。这里没有改变三复模相机、动力学或高斯比较中心。

## 1　作用于同一时距的恒等式

按 [early_ibp](../early_ibp/PROOF.md) 的记号，$Y=X_0-.824$，$\phi=X_\perp$，$Q=K+2.974$，物理时距 $s=.004z$。令 $H=X_aX_cX_d^2$，$f_i$ 为删去槽 i 后的三腿乘积。重复 d 只删一个，其出现重数仍由原有符号核承担。将 $\mu$ 下的期望取实部，写
$$
 R_i(s)=\mu[D_i f_i P_s Y^6]+2\mu[f_i\partial_{-i}P_sY^6],\qquad
 D_i=B_i+q_i X_i .
$$
非零模 $D_i$ 的展开为
$$
 D_i=(1.974-X_0^2/2)\phi_i-\frac{X_0}2(\phi^2)_i
 +.02(|\nabla\phi|^2)_i-\frac16(\phi^3)_i .
$$
取常数 $v_\gamma=\sum_{k\ne0}1/q_k$，即比较高斯非零模的二阶矩之和。定义
$$
 A(X_0)=1.974-X_0^2/2-v_\gamma/2,\quad
 \widetilde D_i=D_i-A(X_0)\phi_i,\quad
 M(s)=\mu[A(X_0)H P_sY^6].
$$
则 $\widetilde R_i=R_i-M$ 直接由上式将 $D_i$ 换成 $\widetilde D_i$ 给出。梯度项与 M 无关，原价全部保留。相同 s 上任意实权 $r_i$ 和满足 $\sum_i u_i=0$ 的系数都有
$$
 \sum_i r_i R_i = \sum_i(r_i-u_i)R_i+\sum_i u_i\widetilde R_i.
$$
因此可对每格同一 Bernstein 控制点施加零和约束，或用同一次数的两组多项式逐系数约束。不同时间、不同端点及不同乘子之间没有使用此恒等式。新表不约束单独的原 $R_i$。

## 2　只删去一条非零腿的 Wick 分组

使用 [free_mean 的输入](../free_mean/inputs.py) 和 [force_mode](../force_mode/PROOF.md) 的同一比较耦合 $X=.824e_0+G+W$。只在 $G_\perp$ 上作代数 Wick 排序。$G_\perp^3$ 一次缩并为 $3v_\gamma G_\perp$，$3G_\perp^2W_\perp$ 的缩并为 $3v_\gamma W_\perp$。二次非零高斯的缩并不落在非零输出。该多项式等式允许 W 与 G 相关。由此恰好所有只含一条非零腿的分组都等于
$$
 \left(\ell-.824Y-Y^2/2\right)(G_i+W_i),\qquad
 \ell=1.974-.824^2/2-v_\gamma/2.
$$
[check.py](check.py) 在任何分组矩运算前，固定 $b+d\ge2$，其中 b、d 是该力中非零位移及未缩并非零高斯腿数。对 a、d、c 三壳各校验被删的六个高斯分组和六个位移分组的幅度，均与上式逐项一致。它保留较高非零阶的原核、所有梯度项和全部高斯尾部。没有用 $v_\gamma$ 替换真实场的实际功率。

各低次 U 权和 $U^3$ 中带横向幂的部分使用 [early_ibp](../early_ibp/bound.py) 的漂移平方和三腿平方的 Cauchy，$U=Y^2+.115\|\phi\|^2$。对 $Y^6$ 部分单列 [mark_drift](../mark_drift/PROOF.md) 的有横向位移项。原分组删除一条非零腿后，各项重新按位移阶定价，角度支持参数保存在 [mark.json](mark.json)。浮点提议只给候选，复算按原逐盒上包与切线验证。

## 3　无横向位移的中心与半径

沿用 [early_gauss](../early_gauss/PROOF.md) 对同一纯高斯轨道的 Gram 计算。原三项写成 $T_0+T_1Y+T_2Y^2$，其中 $T_2=-H(G_\perp)/2$。删掉共同项后对应的向量为
$$
 (\widetilde T_0,\widetilde T_1,\widetilde T_2)^\top
 =\begin{pmatrix}1&0&2\ell\\0&1&-1.648\\0&0&0\end{pmatrix}
 (T_0,T_1,T_2)^\top .
$$
对原 Gram 矩阵作上述合同变换。四条非零腿无反向配对，$E_\gamma H(G_\perp)=0$。因此原力纯高斯项的有符号期望不变。对 $P_sY^6$ 的非负乘子继续使用原区间分解，中心仍是纯高斯期望的一半。分别重算 0 至 8 条零模位移的费用，最高一项为零。各阶费用见 [gauss.json](gauss.json)。

## 4　可移植表

[early.json](early.json) 在每个 i 下保留原中心，四个 rows 分别覆盖 $0\le z\le1,2,3,4$。force 是减去中心后的力半径，gradient 是原两倍梯度的绝对上端，radius 为两者合计后的向上舍入。输入标量与 [free_mean/early.json](../free_mean/early.json) 一致。以下仅显示向上取整的 radius。

|i|1|2|3|4|
|---|---:|---:|---:|---:|
|a|.075623|.101515|.134080|.165392|
|d|.085856|.116317|.154318|.190276|
|c|.193905|.265244|.353850|.438431|

若控制点使用原中心 $c_i$，中心贡献仍为 $\sum_i r_i c_i$，半径可取 $\sum_i\left(|r_i-u_i|R_i^{\rm old}+|u_i|\widetilde R_i^{\rm new}\right)$。上式的 old、new 指两表半径。未将共同项单独作新的物理观测，也未估计相机有限时距的总符号。

根目录运行 python -B goal03_dynamic/common_mass/verify.py，三个独立进程分别复算 gauss、mark 和 early。可选参数提议使用 python -B goal03_dynamic/common_mass/check.py mark --propose。没有新抽样、物理轨迹、初态或时间步替换。
