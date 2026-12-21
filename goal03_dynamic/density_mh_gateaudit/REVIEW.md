# 单步 MH 中继项复核

四角上界可用于原被动 Gibbs 链的继承速度，不能单独从这里推得有限驱动五帧 KL 或临界指数。未发现使四角上界失效的代数错误。原程序未经外围误差和失败域计价，不能直接引用为证书。新程序的条件误差预算单列于 [ROUND.md](ROUND.md)。

## 复核对象

原始文件在 `goal03r4_next` 下，包括 gate_velocity/history.c、gate_scalar/conditions.h、gate_chol/test.h、tangent_cross/compact.py 及 gate_velocity 中的 Fourier 表。这里沿用[矩阵推导](GRAM.md) 的四次方差、余项和 tangent_inject 的注入前提。只验证对应的数学表达、关键连接和数值实现，不给任何新抽样结论。

从仓库根目录执行

~~~text
python -B -X utf8 goal03_dynamic/density_mh_gateaudit/check.py
python -B -X utf8 goal03_dynamic/density_mh_gateaudit/basis.py
python -B -X utf8 goal03_dynamic/density_mh_gateaudit/budget.py
~~~

复算只需本目录和相邻的 density_mh_gate，不读取未跟踪的旧目录。check.py 编译 bridge.c，对当前 price.c 的标量入口取值并在 gc_test 处截获实际装配后的下三角、八列及判定。dense.py 独立构造整张实基三角函数表，用实空间核平方与立方、物理梯度平方、八个复节点上的多项式系数恢复来核对。四个手工指定场，各跑 A、B，两相机共 88 个阈值。fast.json 的共享矩阵最大绝对差 $1.98\,10^{-15}$，列差 $1.27\,10^{-15}$ 以内，全部特征值判定一致。此处标量门的输出视为给定的系数，未用该抽查推断其余场的舍入误差。basis.py 逐格和逐谱比对当前 Plan，验证整数计数、折叠、相机、半谱符号和常数。没有随机输入。

## 模式、权重与乘法

记 $n=123,N=13^3,h=.001,\sigma^2=2h,Q_k=1+9|k|^2$，保留整数球 $|k|\le3$。相机读出实、虚各三坐标，动量为 $(1,0,0),(1,1,0)$ 及 A 的 $(1,2,0)$ 或 B 的 $(2,1,0)$。半谱实基是常数、$\sqrt2\cos$、$\sqrt2\sin$，即 $(X_0,\sqrt2\Re X_k,-\sqrt2\Im X_k)$。隐藏维数 117，零模为首坐标。小写 $\Pi$ 表示球投影，$M_f=\Pi f\Pi$。格点用平均内积，系数用欧氏内积。

四个带限场乘积最大分量频率为 12，不可能有非零分量绕回 0。故 $M_{x^2},\Pi x^3,\langle x^4\rangle$ 精确。投影核逐点平方、立方的实空间卷积算子为 $K_2,K_3$。$K_2$ 的乘子是两动量和的计数，支撑落在 $[-6,6]^3$；$K_3,L_3,M_3$ 是计数、三腿 $q$ 和、该和平方的有序卷积，在原球取值时 $9+3<13$ 也无绕回。复算给出 $K_4(0)=599011,\max K_3=7009$。较高次数 $z^6,z^8$、带平方根的卷积只能用作这一精确有限空间上的离散 Hölder 上包。不能称为原连续环面的精确矩，例如 $u=\cos(2\theta)+\cos(3\theta)$ 的六次方有两侧频率 13，总权 $12/64$。这里的离散 Hölder 直接作用于上述等值有限投影，故无此系统误差。top_field 用单位向量的格质量上限 $123/2197$，分给最高 17 格和第 18 格的 $106/2197$。space.h 里闲置的 HS 忽略了第二参数，不能单独调用。实际历史例程调用完整 exact_hs2_zero。

以精度 $Q+.6$ 的独立高斯为参考，Gibbs 换测度权
\[
 W(x)=\exp(.3\|x\|^2-\langle x^4\rangle/24)\le e^{.54}.
\]
由 Jensen 在 $\|x\|^2=3.6$ 取最大。沿用 goal03r3/partition_arc 的 $Z\ge.62632568$，有 $W/Z<2.74$。非负收费乘一次 $W$ 再除 $Z$，不在每步重复乘，也不能直接用归一化下端处理负量。

## 标量门及一阶矩阵

设 $G=Qx+\Pi x^3/6,\ m=x-hG,\ z=m+\sigma\xi$，$\xi$ 为标准实高斯。对数拒绝指数与接受、标记为
\[
 D=\tfrac h4(\|G(z)\|^2-\|G(x)\|^2)-\langle(z+x)(z-x)^3\rangle/24,\quad
 \alpha=e^{-D_+},\quad M=\alpha 1_{D>0},\quad r=1-E\alpha.
\]
$\operatorname{tr}Q^{1:4}=(6495,408471,28106151,2042004183)$，独立常数 $B=n\sigma^2=.246,C=\sigma^2\operatorname{tr}Q=12.99,H=\sigma^2\operatorname{tr}Q^2=816.942$。故 $E[(Qz)z^3]=(Qm)(m^3+3Bm)+3C(m^2+B)$。令 $t=m^2+B,\ v=\Pi(m^3+3Bm)$，
$f=h^2Qm-h(m-x),\,\phi=z(h^2Qz-h(z-x)),\,c_f=h^2 C-h B,\,v_f=h^4 H+h^2 B-2h^3 C$。有 $E\phi=mf+c_f$ 和 $E\phi^2=t(f^2+v_f)+4mf c_f+2c_f^2$。

$P_4=D-h\|\Pi z^3\|^2/144\le D$。在所选半空间上，用 $M_1$ 下包 $E1_A(P_4)_+$，用 $M_2$ 上包 $E1_A(P_4)_+^2$，则
\[
 R=M_1 (1-e^{-M_2/M_1})/(M_2/M_1)\le r\le S=(\mu_D+\sqrt{\mu_D^2+a^2+\beta^2})/2.
\]
左式对 $(P_4)_+$ 的大小偏置分布应用凸函数 $\int_0^1 e^{-tx}dt$，右式用 Cauchy，$a=\|E\nabla_\xi D\|,\beta=\beta_4+h_6/\sqrt2$。阈值是自由参数，其 Newton 猜值不用另证最优。半空间积分 $E[l H_j(l)1_{l>t}]/\varphi(t)$ 对 $j=2,3,4$ 依次为 $t^2+1,t^3,t^4-2t^2-1$。概率界 $p_*=\min(.5,p_{\max},1-p_{\min})$ 给 $p(1-p)\le p_*(1-p_*)$。basis.py 有理数核对所有 hinge 上端。

设 $c=E\nabla_\xi D,\ u=c/a,\ A=E\nabla_\xi^2D$。直接微分期望给
\[
 A_4=h^2Q^2+\tfrac12h^2(QM_t+M_tQ)+M_{E\phi},
\quad A_6=h^2[M_{mv}/6+M_t^2/4+\sigma^2 M_{K_2t}/2+\sigma^2\Pi m K_2 m\Pi+\sigma^4 K_3/2].
\]
记 $J=I-hG'(x), T=I-h(Q+1.858), P=(J-T)/\sigma$。$g_L=D_xb+D_z Lb$ 中偏导在独立的 $x,z$ 上取。其均值和一阶 Hermite 矩阵为
\[
 \mu_L=-hG'G/2+\Pi(m^3+3Bm-3mx^2+2x^3)/12+L^Tc/\sigma,
\qquad Y_L=\sigma M_{(t-x^2)/4}+A L/\sigma.
\]
故 $Y_J-Y_T=AP$。程序的 Hu 是 $Au/\sigma$，YJu 是 $Y_J^T u$。非零列用同一个 $A_4T$ 近似，零列各用自己的精确式。非零的两类误差分别为 $U_R=\|A_6\|_{\rm up}\|T_\perp\|/\sigma$ 及 $gap=U_R+\|A\|_{\rm up}\|J-T\|_{\rm up}/\sigma$，这里 $\perp$ 专指非零模。

## 接受与拒绝两支的联合交叉

令 $V$ 是相机投影，$e=VF/\|VF\|$ 以零填回，$\eta=e\cdot u,\ m_\eta=\|e-\eta u\|$，$z_0=EM,\ \ell=EM(u\cdot\xi)$，$w^2\ge z_0(1-z_0)-\ell^2$。$\lambda$ 为切向上界。对接受支
$C_b=\xi\cdot Pb-1_{D>0}g_T$，由高斯分部 $E\alpha C_b=-E[M g_J]$；拒绝原子得分是 $E[M g_J]/r$。普通可见线性创新 $\Lambda=e\cdot\xi$ 在拒绝支也取相应的居中原子。两分量交叉为
\[
 L=(1-r)e^TPb-E[M g_J\Lambda]-E[M g_J]\,E[\alpha\Lambda]/r.
\]
分部及 $\operatorname{sd}M\le1/2$ 给 $|E\alpha\Lambda|\le d=\min(\sqrt S,z_+a|\eta|+\operatorname{sd}_{\rm up}(\partial_e D)/2)$，第一项由 $E\Lambda=0$ 和 Cauchy。故末项平方不超过 $C_{\rm cross}=d^2/R$ 乘上**整笔**拒绝平方代价 $E[M g_J]^2/r$ 的上界。

写 $\nu=\mu_J$，$Y$ 为近似 $Y_J$，$q_J$ 为精确线性项以外的高阶余量。主项
\[
 (1-(R+S)/2)e^TPb-\ell\eta \nu^Tb-z_0e^TYb.
\]
另外六项按顺序上包
\[
 w\lambda m_\eta|\nu^Tb|,\quad
 \epsilon\|Yb\|,\quad (z_++\epsilon)\,gap\|b_\perp\|,\quad
 \tfrac12\|q_J\|_2,\quad (S-R)|e^TPb|/2,\quad
 d|E[M g_J]|/r.
\]
第四项用 $M-.5$ 及 $q_J$ 对 $\Lambda$ 正交。七个固定权的例子 $(.46,.07,.12,.09,.155,.005,.10)$ 之和为 1。以同一 $(z_0,\ell)$ 同时构造主项和拒绝平方，因联合凸性，矩形四角足够。

基本界 $\epsilon=\|E[M(\xi\xi^T-I)e]\|\le\sqrt2w$ 由二阶正交及条件方差给出。为验证替代项，取 $t=(e-\eta u)/m_\eta,\ B_t=t u^T-u t^T,\ T_c=B_t(\nabla D-c)$。$B_t\nabla D$ 切于 $D$ 等值面，所以高斯散度 $\delta$ 满足
$E[M(y\cdot\xi)\delta(B_t\nabla D)]=E[M y\cdot B_t\nabla D]$。可先用光滑有界的标量 $M(D)$ 逼近，切向导数一直为零。消去均值后
\[
 aE[M((y\cdot\xi)(t\cdot\xi)-y\cdot t)]
 = E[(M-.5)(y\cdot T_c-(y\cdot\xi)\delta T_c)].
\]
对单位 $y$ 用 $\|y\cdot T_c\|_2\le sd_c$ 和 $\|\delta T_c\|_2\le a\lambda_{\rm raw}$ 得
$\epsilon\le\sqrt2w|\eta|+\tfrac12 m_\eta(\lambda_{\rm raw}+sd_c/a)$。此处需截断前的 $\lambda_{\rm raw}$，不可误将 $\min(1,\lambda_{\rm raw})$ 代入。$m_\eta=0$ 时直接用基本界。

## 注入预算与使用限制

历史随机量 $\mathcal Y(x)=\sum_i E[K(b_i)\mid X_i=x]$ 采用
$K=.25^2\|b\|^2+(1-.25^2)\|b_\perp\|^2+24\|A_0b_\perp\|^2$。由既有单项上端合成
$U=E_\pi\mathcal Y\le .004071410/16+15(.000209423)/16+24(.0000034031)<.000532472$。
$V_{\rm hist}=\|\mathcal Y\|_2\le.001885874$ 用了 tangent_inject/cross.py 中非零分量的联合权，逐个相加不够。二者只可用于 $(sw,\rho)=(.25,24)$。$D_r\le1.29238\,10^{-6}$ 的补偿需乘 $c_r\ge0$，减项用 $c_r(1-S)$ 的方向正确。必须另付不在继承速度内的剩余项。

旧版 eval_one 依赖静态矩阵，不可并行。旧批处理 malloc 失败未填数组。新版本用线程专用工作区，调用端仍需预填两个判定为失败，并检查分配结果和非有限数。gc_test 成功才有判定，失败不是反例。原版若将网格再加裕度，统计阈值上端与 EX_CAP 都须同步扩大。未通过保护条件和网格末级的行必须另计代价。原有封存、截断和时间步要求完全不变。
