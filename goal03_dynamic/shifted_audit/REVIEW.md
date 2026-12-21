# 中心化得分的独立核验

在原三维连续稳态盒，中心化得分方程用到标记输入的 Jacobian **列**。按实余弦、正弦对平均后，[jac_cost](../jac_cost/PROOF.md) 的上端可直接使用。下述核验保留原来全部十二个壳与次数的参数，包括未优于旧价的项。

## 方程及截断

先在一个归一实输入 i 上计算。令 $S=\nabla\log\mu,\ v=B-S,\ L^-=\Delta+(2S-B)\cdot\nabla$，$q=K_i+2.974$，记
$$
 T=S_i+qX_i,\quad D=B_i+qX_i,\quad
 M=\partial_i B+q e_i,\quad D^-=2T-D .
$$
稳态方程为 $\Delta\log\mu+\|S\|^2=\mathrm{div}B+B\cdot S$。对 i 求导，利用得分导数对称性得 $L^- S_i=\mathrm{div}_\mu\partial_i B$，其中 $\mathrm{div}_\mu F=\mathrm{div}F+S\cdot F$。由 $L^-X_i=2S_i-B_i$，
$$
 L^-T=\mathrm{div}_\mu M+q(T-D).
$$
取非负光滑紧支撑 z，以 $zT$ 乘上式并积分。左侧由乘积公式为 $\mu T^2Lz/2-\mu z\|\nabla T\|^2$，右端散度项为 $-\mu(z\nabla T+T\nabla z)\cdot M$。整理得
$$
 \mu(z-Lz/(2q))T^2=\mu\left[zTD+T M\cdot\nabla z/q
 +\frac z{4q}\|M\|^2-\frac zq\|\nabla T-M/2\|^2\right].
$$
要用非负多项式 $z(U)$，先以 $z\chi_R$ 代入，$\chi_R$ 非负、在半径 R 内等于一、半径 $2R$ 外为零，一阶和二阶导数分别为 $O(R^{-1}),O(R^{-2})$。先丢弃最后的负平方。其余截断误差只含多项式、得分、截断及其前两阶导数，由[得分增长上端](../../research159/proof.md)与稳态多项式矩有限可直接去截断。不需要预先假设 $\nabla S$ 有全域增长上端。

## 代价和矩阵

在上面的不等式中令 $s=2T$，乘四并整理，得到
$$
 \mu(z\|M\|^2/q)\ \ge\
 \mu[(z-Lz/(2q))s^2-2zsD-2sM\cdot\nabla z/q].
$$
用非负多项式 $c,B_m,e,h_0$ 分别给 $D^2,\|M\|^2,(s/2-D)^2,(s-D)^2$ 定价，目标为 $b(s-D)^2$，$b=(1-\mathrm{adj})U^p$。相减后对 $D,M$ 配方，足够条件为
$$
 A=c+e+h_0-b>0,\quad B_m>0,\quad
 Z=z-Lz/(2q)+e/4+h_0-b\ \ge\
 \frac{(z+e/2+h_0-b)^2}{A}+\frac{\|\nabla z\|^2}{q^2 B_m}.
$$
非负系数及非零多项式给 $U>0$ 的正性，原二次式在 $U=0$ 用连续性延拓。对实坐标成对相加除二，所有权、目标及梯度项都保持原形式。采用复 Fourier 坐标时这正是各量的复模长平方。对 $Lz$ 的上端，因 z 的非负系数，只需取[标量生成元的谱端点](../tail_cv/REVIEW.md)两项。二次式乘 $A B_m$ 后的下端对谱混合权仿射。

[search.py](../shifted/search.py) 的切平面等价于两个有理二次商的共轭表示 $x^2/a=\sup_t (2tx-at^2)$。浮点参数生成独立于证明。[recheck.py](recheck.py) 读取保留的参数，不调用 search 或 cert。用 $Y,V$ 直接计算 $\|\nabla z\|^2=z_Y^2+4Vz_V^2$，按各幂从真实标量算子重建 $Lz$ 的端点上端。对 Y 的两个符号及 $Y^2\gtreqless .115V$ 四张锥图分别验证，使用 [tail_cv](../tail_cv/verify.py) 的整数正域二分。共 $12\cdot2\cdot4=96$ 个域，全部通过，最大深度 21。逐项核对付款至原 18 位上舍入。与原极坐标法共享二分器，未共享极坐标变换或矩阵组装。

## 沿梯度方向的额外上端

取 $\delta=.115$，$U=Y^2+\delta V$，$\phi=X_\perp$。对任意 $\epsilon>0$，
$$
 |M\cdot\nabla z|^2\le4 z'(U)^2(Y^2+\delta^2 V/\epsilon)
 (|M_0|^2+\epsilon\|M_\perp\|^2).
$$
当 $0<\epsilon\le1$，$B_m$ 改付 $\epsilon\|M\|^2+(1-\epsilon)|M_0|^2$ 即可。此时只替换配方最后的梯度平方，$Lz$ 保持原坐标的精确系数。复输入 i 时
$$
 M_{0i}=(.04 K_i-.824-Y)\phi_{-i}-(\phi^2)_{-i}/2 .
$$
[row.py](row.py) 逐幂展开 $U^j$，第一项平方用 [jac_cost](../jac_cost/PROOF.md) 的场二次式，第二项平方用相同的 Wick 和位移卷积，两项在每个权下按 Minkowski 合并。保留的输出只有该输入壳，按真实壳维平均。该程序另输出 $\epsilon=.115$ 时的价格，此时 $Y^2+\delta^2 V/\epsilon=U$。K=9，$j=4$ 的零行价格小于 113.297，定向价格小于 485.661。新价格只在配套修改矩阵下才能使用，未代入原证书。

## 零行单独定价

在原全列代价 $B_m\|M\|^2$ 上另加非负多项式 $W(U)|M_0|^2$，则零行价格为 $B_m+W$，非零各行为 $B_m$。把两组分开配方，第三个分式相应换成
$$
 \frac{1}{q^2}\left(\frac{(\partial_Y z)^2}{B_m+W}
                   +\frac{4V(\partial_V z)^2}{B_m}\right).
$$
独立程序直接验证乘以 $A B_m(B_m+W)$ 后的多项式，单独加入 W 的各次幂乘 [row.json](row.json) 的 zero 列，使用 [split.json](../shifted/split.json) 参数。另 96 个域均通过，最大深度 25，付款也与 [split_checked.json](../shifted/split_checked.json) 逐项一致。

从仓库根运行下列命令，分别与 [recheck.json](recheck.json)、[row.json](row.json)、[split_recheck.json](split_recheck.json) 核对。没有新增统计事件或轨迹。

~~~powershell
python -B -X utf8 goal03_dynamic/shifted_audit/recheck.py
python -B -X utf8 goal03_dynamic/shifted_audit/row.py
python -B -X utf8 goal03_dynamic/shifted_audit/recheck.py --split
~~~
