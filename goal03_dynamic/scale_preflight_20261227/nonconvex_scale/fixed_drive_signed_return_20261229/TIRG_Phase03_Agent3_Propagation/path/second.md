# 物理方向的二阶稳态试探

与前包 TIRG_Phase03_Agent3_FixedGap/gap/curvature.md 相同，$R=3,r=u=1$，全 123 个实坐标，无外场。$X$ 为零模平移 $42g$ 后的坐标，$\mu$ 为被动 Gibbs。取 $A=-L_0,\ D=\nabla,\ \delta=D^*$，写
$$
 L_g=L_0+gB,\qquad B=V\cdot D,\qquad V=\beta-42(e_0+P\phi^2/2).
$$
这里计算的是原路径稳态**反序差**的二阶系数。平移另产生的二阶漂移 $-42^2X/2$ 是势梯度，其一阶反序响应连同稳态初值修正精确为零。因此可使用上面的仿射族。其稳态相对密度展开为 $1+gs+g^2\nu+O(g^3)$，即 $s=\mathcal P V,\ \nu=\mathcal P(sV)$，其中 $\mathcal P=A^{-1}\delta$ 取中心化解。以下二范、四范缺省均相对于 $\mu$。

## 1　输入及有号分拆

使用协作者 [94348e9](https://github.com/starpacker/TIRG/commit/94348e98e9e9eb06258df76f7dea7557495572a3) 的 tirg_actual_score_weighted_residual。随附 trial.json 与 ledger.json 是其原多项式与数值账本。取 $q_k=9|k|^2+5/2$，$\gamma$ 是精度 $q$ 的比较高斯，$\rho_*=9.665$ 是 $d\mu/d\gamma$ 的上界。$p$ 为试探多项式，$\alpha$ 为协作证明中的线性修正，$e=s-p$。令 $K_i=9|i|^2$，
$$
 c(i,j)=\frac{2(K_j-K_i)}{q_i+q_j+q_{-i-j}},\qquad
 M_{ij}=c(i,j)X_{-i-j}.
$$
任何腿越界时取零。$M$ 是 $V_J$ 的原函数，物理源含 $-V_J$。按协作者的复协向量约定
$$
 V=Dp-\delta_\mu M+E,\quad
 E=(\delta_\mu-\delta_\gamma)M+\alpha e_0,\quad
 e=\mathcal P E,\qquad \|e\|_2<2.256 .
$$
second.py 逐个单项式核对 $Dp=V+\delta_\gamma M-\alpha e_0$。$E$ 的第 2、4 层高斯平方范数沿用协作代码 check.py 逐轨有理计算后转为双精度的值，再加 $10^{-12}$ 上包转换舍入；所有数值均小于 10。零阶从有理式直接重算，含 $+\alpha$。

定义向量
$$
 T_i=\sum_l c(l,-i)X_{i-l}(Dp)_l .
$$
在 $i$ 输出行，$\delta_\mu(pM)=p\delta_\mu M-T$。由余微分平方为零，
$$
 \nu=\operatorname{ctr}_\mu(p^2/2)+\mathcal P(eV+pE-T),\qquad
 \operatorname{ctr}_\mu f=f-\mu f .
$$
将 $T_i$ 按 $\gamma$ 正规排序为 $t_i X_i+T_{i,3}$。$t_{-i}=t_i$ 为实数，故一次项整体就是二次势梯度。设
$$
 b=\tfrac12(p^2-\sum_i t_i|X_i|^2),\qquad
 \boxed{\nu-\operatorname{ctr}_\mu b=\mathcal P(eV+pE-T_3).}         \tag{1}
$$
这一步保留了有号的六次试探，不能将一阶分数误差当作二阶密度的误差。

## 2　矩的复算

对每个实分量的第 $n$ 层齐次高斯混沌，使用对称核规范 $\|I_n(f)\|_2^2=n!\|f\|^2$。对复数或向量分量，四范上界可先分实虚部，再用 Minkowski 合并平方。

对 $E$ 的四范，若秩 $2i$ 的二范为 $a_i$，则平方在秩 $k$ 投影的二范至多
$$
 \sum_{2i+2j-2l=k}a_i a_j
 \binom{2i}{l}\binom{2j}{l}l!\sqrt{\frac{k!}{(2i)!(2j)!}}.
$$
这是乘积公式及部分收缩二范不增，向量点积用 Cauchy。对 $k$ 平方求和开四次根，再乘 $\rho_*^{1/4}$。

对 $p$ 的秩三部分，设每个中性 Wick 字的高斯平方范数按三个位置各分 $1/3$ 给对应的 Fourier 腿，累加为 $d_i$，记 $U=\sum_i d_i,\ D_2=\sum_i d_i^2$。则其高斯四矩至多 $3U^2+90D_2$。证明取三张量展平为一个指标对两个指标，乘 $\sqrt{3!}$。不同第一指标对应不同总荷，所以行正交，Gram 对角就是 $d_i$。四份三张量的配对图按三组对边的重数分类。$(3,0,0)$ 含排列共给 $3U^2$；$(2,1,0)$ 有六种，每种乘数 $3!^4/(2!^2 3!^2)=9$，收缩值 $D_2$。$(1,1,1)$ 乘数 36，先在两对顶点之间各收缩一条边，再用 Cauchy 至多 $D_2$。加一次项的四范后 $\|p\|_{4,\gamma}<19.024$。

对 $E$ 的高矩进一步使用协作者 [77df45e](https://github.com/starpacker/TIRG/commit/77df45ec9dad826e10a3269e53553ead162b17bf) 中 fn_field_score_weighted_density_audit 的六阶矩思路。这里不用逐秩超收缩的粗价。把上面的乘积范数递推用到 $E^{\otimes m}$，保留每个输出秩，同一秩内相加，最后平方求和。若旧秩是 $a$，增量秩是 $b$，收缩 $r$ 条腿，就乘
$\binom ar\binom br r!\sqrt{(a+b-2r)!/(a!b!)}$。
额外的向量指标不收缩，采用 Hilbert 张量积范数，故最终二范平方正好控制 $\gamma|E|^{2m}$。得 $\|E\|_4<18.227,\ \|E\|_6<34.947$。

由 $Ae=\delta E$，测试 $e_L^3$（在 $\pm L$ 截断），Cauchy 后对偶函数 $e_L^2$ 使用谱隙 2：
$$
 \mu e_L^4\le 2.256^4+2\mu(e_L^2|E|^2).
$$
先用四范得到一致上界 100。令 $H_m(U)=2.256^{1-2/m}U^{2/m}$，每次以
$\min_{2\le m\le8}(2.256^4+2H_m(U)^2\|E\|_{2m}^2)^{1/4}$
更新，十六次后取极限，$\|e\|_4<22.846$，$\|s\|_4<57$。

## 3　加权求和与试探的用法

记 $w_k=(K_k+2+9\|k\|_1)^{-1}$，$|Z|_w^2=\sum w_k|Z_k|^2$。对分量为荷 $k$ 的奇函数，有
$\|\mathcal P Z\|_2\le\||Z|_w\|_2$。这是前包 gap/score.md 第 2 节的 Bessel 界，使用梯度交织、Hessian 下界 $K_k+1$ 和奇扇区谱隙 $9\|k\|_1+1$。式 (1) 的三项全满足。$V$ 的加权矩沿用该文第 3 节的实二次型迹公式，在 gap/score_inputs.py 原样复算。实部的非零荷二次型矩阵为
$(9i\cdot j-21)1_{j-i=\pm k}/(2q_i)$，零荷取 $(K_i-21)1_{i=j}/q_i$ 且减常数 42。非零荷的 $2m$ 阶矩转为模矩乘 $4^m/\binom{2m}m$。由此也核对了 $\||V|\|_4<186$。

按 (1) 的顺序，三项费用为
$$
 \min_m H_m(U)\||V|_w\|_{2m}<346.754,\qquad
 \rho_*^{1/4}P_4\||E|_w\|_4<189.922,\qquad
 (\rho_*\gamma |T_3|_w^2)^{1/2}<39.434 ,
$$
其中 $P_4$ 是上面 $p$ 的高斯四范上端。代码直接乘出 $T$ 的 Wick 三阶和一阶项，按十个立方轨道复算。二次修正中心化二范用高斯均值代替真实最佳常数求上界，至多
$(\rho_*\sum_i t_i^2/(2q_i^2))^{1/2}<93.288$。
因此，使用未截位有理值，
$$
 \boxed{\|\nu-\operatorname{ctr}_\mu b\|_2<576.11,\qquad
 \|\nu\|_2<1232.}
$$
后一界还加了 $\sqrt{\rho_*}P_4^2/2$ 和二次修正。第一界只适用于此处的 $b$，与协作包含四阶 $\eta_C$ 的试探不同。

另由 gap/density.md 的比值 $\rho=d\mu/d\gamma$ 得
$\|\rho s\|_{2,\gamma}\le\|\rho\|_{4,\gamma} P_4+\sqrt{9.526}\,2.256<42.3$。
由此可在静态 Poisson 残差中直接使用 42.3 乘高斯标准差。

## 4　四时距 Peano 判据更新

用前包 curvature.md 式 (8) 的符号，$M_1=Au-r_1-Bv,\ N=r_0-Av$，$\mu N=0$。对任何合适试探 $u,v$ 取
$J=r_2+Bu-p M_1+bN$。有
$$
 \mathcal R\ge\gamma J-\sqrt{.09441}\operatorname{sd}_\gamma J
 -\sqrt{9.526}(2.256\operatorname{sd}_\gamma M_1+577\operatorname{sd}_\gamma N).
$$
$\mu N=0$ 允许在 $J$ 中直接用未中心化的 $b$。配合本包新曲率，充分条件可放松到
$$
 \gamma J\ge-.10,\quad\operatorname{sd}_\gamma J\le.25,\quad
 \operatorname{sd}_\gamma M_1\le.015,\quad
 \operatorname{sd}_\gamma N\le.00096 .
$$
second.py 最后一项核对最坏损失小于 1.999。协作者的 .00027 对应另一套试探与预算。这里验证了充分条件的算术，尚未验证实际 $J,M_1,N$ 落在其中。若改用 propagation.md 的有限和，则 $\mu N$ 不必为零，必须依该文另外处理。
