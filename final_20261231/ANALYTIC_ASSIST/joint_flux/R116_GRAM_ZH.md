# R116 的联合区间可从普通静态矩收敛恢复

接续 [主线 R116](https://github.com/starpacker/TIRG/blob/200ac43962dae65b4bf9b95ed1f93533788ba455/final_20261231/ROUND_116_JOINT_SCHUR_MULTIPLE_WARDS/REPORT_ZH.md)、[反对称分块](SCHUR_ZH.md) 与 [生成元矩外包](../joint/MOMENTS_ZH.md)。原 M1、物理尖球、固定盒，$D=1/V$，$f=q-Eq$，$\chi=V E f^2$。梯度 Hilbert 空间 $\mathscr G$ 内积 $(v,w)=E\langle v,w\rangle$，$P_G$ 为其正交投影。

**结果。** 对任意固定有限个 R116 线性形变 Ward，式 (4) 需要的**整个投影 Gram 矩阵、中心和半径**均是普通静态多项式矩的有序极限。另有从外侧单调收敛到 R116 上下端点的有限矩证书，可绕开小特征值的伪逆。它不需要事先知道得分、边缘密度、条件分布、Stein 核、任何逆算子或实际动力学的响应时钟。若改用全场测试而不限于 q，区间在每个固定盒收缩至真实有号响应。没有得到对此收敛速度的体积一致界。

## 1. 先移回整个梯度空间，避免直接算受条件约束的投影

令 $L_s=(L+L^\dagger)/2$，$\mathcal K$ 同 [SCHUR_ZH](SCHUR_ZH.md) 式 (4)，即 $(\mathcal K\partial F,\partial G)=V E[(j\cdot\partial F)G]$。固定盒内该算子有界反对称。记
$$
 x=\frac{\partial\psi}{\chi},\qquad
 M=\partial(-L_s)^{-1}(f/\chi),\qquad
 d_F=(I+\mathcal K)\partial F .
$$
用 $M$ 表示向量，线性形变的矩阵下文写作 T。由 $(I-\mathcal K)x=M$，有
$$
 \|x\|^2=(M,x),\qquad (d_F,x)=VE[F f]/\chi.                     \tag{1}
$$
对任一原扰动 U，目标为 $R_U/\chi=(P_G U,x)$。R116 的形变约束向量为
$$
 C_T=T b-Db\,T X-2D T S,\quad S=\partial\log\rho,\quad T=T^T,
 \qquad (P_G C_T,x)=E[(T X)_0]/\chi .
$$
任意固定组这类向量、常平移和伸缩 Ward 可同时放入 (1) 的仿射约束。

先令 F 只遍历 q 的函数。设 $h=F'(q)$，$e_0=1$。在 $\mathscr G=L^2(p)e_0\oplus\mathscr G_h$ 分解中，$d_F=(h,Bh)$，$B=\mathcal K|_{L^2(p)e_0}$。右端 $VE[F f]/\chi=E[\kappa h]$。故这些等式的全部解精确为
$$
 x=\kappa e_0+y,\qquad y\in\mathscr W=\{(-B^*v,v):v\in\mathscr G_h\}.     \tag{2}
$$
这里 $\kappa$ 只用于证明等价，计算时不用输入。代入平方等式，注意 $(M,\kappa e_0)=E\kappa^2$，得到
$$
 \|y\|^2=(M-2\kappa e_0,y)=(\Pi v_r,y).
$$
最后一式因为 $v_r=M-(I-\mathcal K)\kappa e_0$，而 $(I+\mathcal K)\kappa e_0\perp\mathscr W$。$\Pi$ 表示 $\mathscr W$ 正交投影。因此在 (1) 上把所有标量测试与选定的 Ward 联合截球，恰好还原 R116 的球和同一组线性约束。在线性目标上将 $\|x\|^2=(M,x)$ 改为 $\|x\|^2\le(M,x)$ 不改变端点。确实，$\mathscr W$ 无限维，有限个额外 Ward 及给定目标方向外总能取一个单位正交方向，将球内点延伸至球面并保持配对及目标不变。$\mathscr W$ 无限维也可从图表示看出，隐藏梯度包含任一非零 Fourier 坐标的所有一元梯度。

## 2. 普通矩给出全套 Gram 的有序极限

取中心化之外的实多项式基 $P_i$，只去掉常数单项式；取 $F_\ell=q^\ell,\ \ell\ge1$。对列向量
$$
 Z\in\{M,d_{F_\ell},P_G U,P_G C_T\}
$$
只需形成以下普通矩，
$$
 \begin{aligned}
 (M,\partial P_i)&=V E[f P_i]/\chi,\\
 (d_{F_\ell},\partial P_i)&=-V E[F_\ell L P_i],\\
 (P_G U,\partial P_i)&=E\langle U,\partial P_i\rangle,\\
 (P_G C_T,\partial P_i)&=E\langle T b-Db\,T X,\partial P_i\rangle
                    +2D E\,\operatorname{tr}(T\partial^2P_i).
 \end{aligned}                                                 \tag{3}
$$
U 取原主动场或任意多项式扰动。第二个等式保留了真实反对称方向，不能将 L 移到 $F_\ell$ 上。最后一个等式已把全部得分换成多项式分部。若 $J_{ij}=(\partial P_i,\partial P_j)$，$A_{iZ}=(\partial P_i,Z)$，则固定有限列下
$$
 A_{1:n}^T J_{1:n,1:n}^{-1} A_{1:n}\ \uparrow\
                 \operatorname{Gram}(Z)\qquad(n\to\infty) .        \tag{4}
$$
这里按二次型递增，J 正定来自真实密度严格正。多项式在固定盒 $H^1(\mu)$ 稠密，证明同 [生成元矩外包](../joint/MOMENTS_ZH.md) 第 3 节，先截断再用 Fourier 反演有限和与 Taylor 多项式。q 多项式导数在 $L^2(p)$ 同样稠密。

在取完 (4) 的极限之后，用 $d_{F_1},\ldots,d_{F_k}$ 的 Gram Schur 补去掉它们的张成空间。由于 $I+\mathcal K$ 有界且范数下界 1，该组法向量线性独立。$k\to\infty$ 时正交补递减到 $\mathscr W$，故得到所有 $\Pi P_G U$ 的内积。要恢复 R116 的 $v=\Pi v_r$，用
$$
 v=\Pi(M-2\kappa e_0).
$$
将 $\kappa$ 正交投到 $F_1',\ldots,F_k'$ 上，系数右端为普通矩 $E[\kappa F_i']=VE[F_i f]/\chi$。由 [Stein 物理尾](../fixed_test/STEIN_CLOCK_ZH.md)，固定盒 $\kappa\in L^2(p)$，这些近似强收敛。每个 $F_i'e_0$ 都是多项式梯度，可在 (4) 中添加。把 $M-2\kappa_k e_0$ 代入上述正交补并取极限，即得 v 的全部内积。$l_U=E[\kappa U_0]$ 也由此得到。有得分的 $U=C_T$ 用 (3) 最后一式取 $P_i=F_\ell$。至此恢复了 R116 全套真实联合 Gram。

上述有序极限本身没有有限阶可靠上包。以下给出更直接的区间构造，计算端点时不必先求出上述所有极限。

## 3. 每个有限列向量如何取得可认证的近似

这一节改取有界测试 F，例如 $\sin(tq),\cos(tq)$ 及有理非零 t。它们的导数在 $L^2(p)$ 张成稠密子空间，因为正交函数乘 p 的 Fourier 变换在稠密频率集消失。全场版本同理，可用可数个有理频率三角函数的梯度，或先在光滑紧支撑函数上作 Fourier 反演。取 [显式势垒](../joint/POINCARE_ZH.md) 的任一认证上包 $P_*$，故 $\|F-EF\|_2\le\sqrt{D P_*}\|\partial F\|$。

**得分的误差。** 对任意有界光滑三角向量 Z 有
$$
 E\|S-Z\|^2=-V E\operatorname{div} b+2E\operatorname{div}Z+E\|Z\|^2 .  \tag{5}
$$
由稳态 Fisher 迹和分部得出。三角向量在二范数稠密，故枚举有理候选或最小二乘可将 (5) 压到任意正容差。实际 $P_G C_T$ 先将得分替换成 Z，误差至多 $2D\|T\|_{\rm op}\|S-Z\|_2$。再把整个已替换向量逼近成有界三角向量，直接检查平方误差。对 $P_G U$ 同样做最后一步。

**梯度表示的误差。** 各列均可逼近成如下 Riesz 表示
$$
 (Z_*,\partial p)=V E[\eta\,p]+E\langle W,\partial p\rangle,\qquad E p=0,
$$
其中 W 有界光滑，$\eta$ 为多项式或有界三角因子乘多项式的有限和。对 M 取 $\eta=f/\chi,\ W=0$。对 $d_F$ 用
$$
 (d_F,\partial p)=E\langle\partial F,\partial p\rangle+V E[p\,j\cdot\partial F].
$$
取 $W=\partial F$，$\eta=(b-DZ)\cdot\partial F$，替换得分的梯度误差至多 $\sqrt{D P_*}\|\partial F\|_\infty\|S-Z\|_2$。其余的梯度投影只取已逼近的 W。

给定光滑三角多项式 h，记 $W_h=W-\partial h$，再选一个得分近似 $\widetilde S$。令
$$
 T_h=V\eta-\operatorname{div} W_h-\langle\widetilde S,W_h\rangle.
$$
用分部与显式 Poincaré 界得
$$
 \|Z_*-\partial h\|
 \le\sqrt{D P_*}
 \left(\|T_h-E T_h\|_2+\|W_h\|_\infty\|S-\widetilde S\|_2\right).      \tag{6}
$$
这些上界全部是普通矩及有限个三角函数矩。后者用 [生成元矩外包](../joint/MOMENTS_ZH.md) 的阶乘尾与有限阶 Taylor 余项，可在任一固定频率和有限多项式权下逼近到指定容差。例如指数 $e^{it\cdot X}$ 的余项绝对值不超过 $\|t\|^{n+1}\|X\|^{n+1}/(n+1)!$，乘固定次数多项式后仍可求二矩上界。式 (6) 中的上确界可直接用三角有限和的系数绝对值和。

**这些逼近能任意精确。** 在已固定 W 和 $\eta$ 后，$Z_*=\partial h_*$，弱方程 $-D^{-1}L_s h_*=V(\eta-E\eta)-\operatorname{div}W-\langle S,W\rangle$ 的右端在 $L^2(\mu)$，并且局部光滑。内部椭圆正则性给光滑版本。由 [真实尾部](../fixed_test/CONDITIONAL_OBSTRUCTION_ZH.md) 式 (3)、(11)，$S h_*,\partial h_*$ 均在二范数中。对 $h_*$ 乘半径增大的光滑截断，$L_s$ 作用的误差由上述二范数尾与 $L_s h_*$ 的尾趋零。截断后的函数可在带固定多项式权的二阶 Sobolev 范数中由三角有限和逼近，因而 $\operatorname{div}\partial h+\langle S,\partial h\rangle$ 也以二范数收敛。最后对已固定的 h 将 (5) 的误差继续缩小，得到 (6) 任意小。这里没有预设多项式矩闭合，也无需解原非平衡 Poisson 方程。

## 4. 直接从外侧收缩可靠区间

有界三角测试按顺序加入 (1)。取 $U_0\ge\sqrt{P_*/\chi}$，则 $\|M\|\le U_0$ 且 $\|x\|\le U_0$。可先用 [生成元矩外包](../joint/MOMENTS_ZH.md) 取得 $\chi$ 的严格正下界，也可用 $E f b_0=-D$ 及漂移二矩上界。然后保持任一固定的 $U_0$。每阶有有限个测试向量 Z，含 M、$d_F$、Ward 向量和目标向量。按第 3 节为它们分别求梯度近似 $\widehat Z_i$，误差 $\epsilon_i$。记未知有界矩阵为以下 Gram 形式
$$
 \begin{pmatrix}
   \operatorname{Gram}(\widehat Z_i)&z\\
   z^T&t
 \end{pmatrix}\succeq0,\qquad 0\le t\le U_0^2 .
$$
这里 $z_i$ 代表与 x 的配对，t 代表 $\|x\|^2$。左上块允许在普通矩的认证区间内变化。对 M 一列施加 $t\le z_M+U_0\epsilon_M$。对每个应满足 $(Z_i,x)=a_i$ 的仿射约束施加 $|z_i-a_i|\le U_0\epsilon_i$，右边的 $a_i$ 若未知可用向外区间。目标上下端点为目标列 $z_U$ 的范围再向两侧各放宽 $U_0\epsilon_U$。这给有限个线性条件和半正定约束。所有输入区间向外取有理数，输出也须有数学外包，不能直接使用浮点优化输出。

按阶数令每个固定列及其矩的误差趋零，同时依次纳入所有标量测试。将历阶目标区间取交即得单调外包。证明完备性时，对任一可行点列抽对角收敛子列，任意固定有限个列的上块都收敛到其精确 Gram。极限配对在这些列的线性张成空间上定义一个连续线性泛函，范数至多 $\sqrt t$，因为有限主子矩阵均半正定。梯度 Hilbert 空间中的表示向量 $x_*$ 于是满足 $\|x_*\|^2\le t\le (M,x_*)$ 及每一个精确仿射条件，且实现该极限目标。由第 1 节，这正是 R116 区间对应的可行域，故外包收敛到其两个端点。这个证法允许真实 Gram 奇异，也不要求统一正的最小非零特征值。若只用有理可行性判定，可将有限维实闭域量词消去作为概念上的外包程序，不声称大盒上可行。

最后，如果 F 遍历**全场**有理频率的三角函数，$d_F$ 线性张成在 $\mathscr G$ 中稠密。因为 $\partial F$ 的线性张成稠密，且 $I+\mathcal K$ 的逆存在并有界。所有等式同时成立时只剩唯一的 $x=\partial\psi/\chi$。同一个程序因此给出真实响应的任意精度固定盒证书。这与直接对有号响应矩规划的 [MOMENTS_ZH](../joint/MOMENTS_ZH.md) 互补，本篇还可单独逼近**仅使用 R116 选定诸 Ward 时**的联合几何区间，以区分那些约束本身能否给出符号。

**范围。** 这是固定盒收敛，不是固定阶数的统一误差定理。实用符号检验仍需要小的有限层余量和足够好的实际静态矩外包，未获得两点的真实临界排除。无新增物理积分或确认集访问。脚本 [check_gram.py](check_gram.py) 对球面平移、标量图法向、投影极限中的有限维恒等式与有向配对作有理核对。
