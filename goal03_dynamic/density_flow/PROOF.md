# 用高斯负一阶范数定价与大梯度尾的控制

在原三维连续主动稳态上，80 个系数与原 102 个稳态控制可改用高斯负一阶范数比较。对本次固定的部分下端 $9.08986377087518796$，只要 $\int|\nabla\rho|^2d\gamma<464.092914615$，这一组就有正余量。这里 $\rho=d\mu/d\gamma$。**本模块未证明该密度代价达到条件。** 后续若采用其他控制空间，应重新核定所需余量。

## 1　经核验的充分条件

令 $Q=K+mI,\ m=2.974,\ K_i=9|i|^2$，$Y=X-.824e_0$，$\gamma=N(.824 e_0,Q^{-1})$，$L_\gamma=\Delta-QY\cdot\nabla$。记
$$
 Z=\gamma\rho^2,\qquad d\nu=\rho^2d\gamma/Z,\qquad
 I=\nu|\nabla\log\rho|^2,\qquad J=ZI=\gamma|\nabla\rho|^2.
$$
以下密度论证以 $\rho\in H^1(\gamma)$ 为前提，尚需另证其有限性。若 $\psi=(-L_\gamma)^{-1}(P-\gamma P)$，则
$$
 |\mu P-\gamma P|=|\gamma\langle\nabla\rho,\nabla\psi\rangle|
 \le\sqrt{J}\,\|P-\gamma P\|_{-1,\gamma}.
$$
有限阶 Wick 展开足以给出此式。对轨道 S，高斯方差权为 $w_S$，特征值为 $r_S=\sum_{i\in S}q_i$，在负一阶范数的平方中相应权为 $w_S/r_S$。常数单列。此处将物理平均放大 $10^6$ 倍，沿用 [固定列](../cubic_control/lift.py) 以及 [原 Gram 计算](../cubic_control/gram.py) 的 80 个系数、102 个真实 $L$ 控制。利用 $\mu L U_k=0$，加入这些列不改变待估平均。区间端点误差在 $L^2(\gamma)$ 中小于 $10^{-20}$，在负一阶范数中更小，因为 $r_S\ge2.974$。80 个输入均无常数项。

[threshold.py](threshold.py) 对 234894 个非恒定轨道在公共分母下将上述新权向上取整，逐个确认取整后的整数 $M\ge10^{28}+1$，故取整倍数至多 $1+10^{-28}$。取整在同一轨道的外积上完成，保留列间相关。若 $\hat G$ 为取整后的矩阵，G 为未取整矩阵，则 $G\preceq\hat G\preceq(1+10^{-28})G$。设 u 最后一项为一，d 是各列常数，末项加上部分下端。正余量的充分条件为
$$
 J < \left(\frac{d^\top u}{\sqrt{u^\top\hat G u}+10^{-20}}\right)^2,\qquad d^\top u>0 .
$$
用[固定有理方向](directions.json)给出 [threshold.json](threshold.json)。当前常数下端 $-.485653979517$，含输入误差的负一阶范数上端 $.399400424369$。原较早部分下端 $7.95416$ 的充分阈值为 $349.67403786$。

为核对是否大幅漏掉相同控制内的最优值，给定测试数 t，沿用 [整数消元](../cubic_control/gram.py) 验证 $t^2\hat G-(d+t\,10^{-20} e)(d+t\,10^{-20}e)^\top\succ0$，e 为末坐标。初次定点化和每次 Schur 补将整个剩余块每项的下取整误差以维数倍单位阵扣除，故检查过的正主元是充分条件。仅对固定输入端点、正分子、固定控制空间，理想未取整的 $J$ 阈值也小于 $(1+10^{-28})t^2$。输出字段 optimum_at_fixed_midpoint_below 的固定系数具体取下端，并未对其他可能的系数或更大空间作优化障碍判断。

另一个用途是与低频证书配合。若通过低频控制得到 $Z\le c+J/R$，则 $I<R$ 时 $J\le cI/(1-I/R)$。给定 $J_*$，$I<J_*R/(cR+J_*)$ 充分。上面未用 $\mu$ 与 $\gamma$ 在高阶尾部接近的假设代替证明。

[早期试算](pilot.json) 直接在 $\mu$ 下对 $\nabla\psi$ 的位移展开施加分项 Hölder，采用 [原第一批控制](../cubic_control/first.json)。比较高斯的梯度均方根约 .40055。把每阶位移拆开后，试算费用约 261，损失主要出在三至六阶。[pilot.py](pilot.py) 只作浮点量级检查，不参与严格上界。

## 2　真实生成元对应的得分不等式

记 $D=B+QY=\Pi[d(X)+eG]$，其中 $d(x)=1.974x-m\cdot.824-x^3/6$，$e=.02$，$G=|\nabla_{\rm space}X|^2$。这里及以下的空间积分均为单位质量，$K=-\Delta_{\rm space}$。令 $\delta_r F=\langle(K+rI)Y,F\rangle-\operatorname{div}F$，散度在实场坐标取。若可对稳态方程使用 $\rho$ 并作分部，则 $2I=\nu\delta_m D$。例如 $\rho\in H^1(\gamma)$ 且 $\nu$ 有所需多项式矩时，用光滑截断乘 $\rho$，以 Cauchy 和这些矩去掉边界。对 $0<\lambda<2$ 和向量场 A，有
$$
 (2-\lambda)I\le \nu[\delta_m(D-A)+\lambda^{-1}\|A\|^2].
$$
令 $\kappa$ 是自由参数，$r=m+\kappa>0$，$A=F-\lambda\kappa Y/2$。交叉项恰使 $\delta_m F$ 变成 $\delta_r F$，右侧成为
$$
 \nu[\delta_m D-\delta_r F+\lambda^{-1}\|F\|^2+
 \lambda\kappa\delta_m Y/2+\lambda\kappa^2\|Y\|^2/4]. \tag{1}
$$
最后一项为正。这个变换不更换物理模型或密度比较律。

置 $S=\operatorname{tr}(K+rI)^{-1}$，$T=123-rS$。取
$$
 F=(K+rI)^{-1}\Pi\{r a(X)+K[B_1(X)+e A_2]+\nabla_{\rm space}^*(\nabla_{\rm space}X\,\phi(X,G))\}.
$$
这里 $A_2$ 可为 G，也可用 [主动项平方和](../density_sos/PROOF.md) 中有相同 $KX$ 收缩的二次场，两者经 K 乘任意偶 Fourier 乘子后场迹都为零。假设试探函数光滑且具有多项式增长。混合迹为零，带权梯度迹为 $TI_3/3$，带权场值迹为 S。于是
$$
\begin{aligned}
 \delta_r F={}&\int\{r[(X-.824)a-Sa']+(G-T)B_1'
 +(G-T)\phi-\tfrac23TG\phi_G\}+e\int(KX)G,\\
 \delta_m D={}&\int\{m(X-.824)d+(G-123)d'+em(X-.824)G\}+e\int(KX)G .
\end{aligned}
$$
同一末项严格消去，$em(X-.824)G$ 仍须支付。

采用平方和场时，给定 $b,l>0$，按每壳 $k=K_i>0$ 验证
$$
 r^2+k^2/b+k^2/l+k/D_*\le(r+k)^2 .
$$
则 $\|F\|^2\le\int[a^2+bB_1^2+33e^2l(X-z)^2G+D_*G\phi^2]$。取 $\phi$ 与 G 无关。令 $y=x-.824$，$W=D_*/\lambda$，
$$
 v(x)=d'(x)+\lambda\kappa/2+em y-B_1'(x)+33e^2l(x-z)^2/\lambda .
$$
要求 $v-\phi+W\phi^2\le0$，即 $v\le1/(4W)$，可取 $\phi=(1-\sqrt{1-4Wv})/(2W)$。此时只要对所有 x 有
$$
 m y d-123d'+\lambda\kappa(my^2-123)/2+\lambda\kappa^2 y^2/4
 -r y a+rS a'+T(B_1'+\phi)+(a^2+bB_1^2)/\lambda
 \le(2-\lambda)I_*, \tag{2}
$$
即得 $I\le I_*$。[sos.py](sos.py) 在有限网格用凸切线试探，参数 $\lambda=1.52,\ \kappa=2.5$，区间 $[-15,15]$ 分 60 格，其余参数见 [sos.json](sos.json)。较小的试算为 $z=1.5,b=1.5,l=3.1$，目标值约 144.32。这里没有证成 (2) 在格内、尾部或最优解上成立，不能将试算当作 I 的严格上端或下端。

## 3　无需样本的大梯度尾部

对原物理球内任意实场、任意中心 z、$M\ge0$ 有
$$
 \int G^2(1-9.8M/\sqrt G)_+^5
 \ \le\ 1029\int (|X-z|-M)_+^2 G. \tag{3}
$$
左侧在 G 为零处取零。只需带限性。证明如下。

固定单位方向 $\omega$，$p=\partial_\omega X$。物理波数在该方向绝对值至多 9。对 $0<u<\pi$ 取 $h=u/9$。差分 $\Delta X=X(\cdot+h\omega)-X(\cdot-h\omega)$ 除以 $2h$ 相比 p 多出乘子 $\sin(u\xi)/(u\xi)$，其中 $\xi$ 是方向波数除以 9。其逆在 $[-1,1]$ 取二周期延拓。记 $m_u(\xi)=u\xi/\sin(u\xi)$，Fourier 系数 $c_j=\int_0^1m_u(t)\cos(j\pi t)dt$。有 $(-1)^j c_j\ge0$。确实，$v/\sin v$ 的二阶导数分子 $v(1+\cos^2 v)-\sin(2v)$ 在 $(0,\pi)$ 非负，因其导数为 $3\sin^2 v-2v\sin v\cos v>0$。故 $m'_u$ 非负递增，分部一次后逐对比较相邻半波即得符号。再分部一次给 $O(j^{-2})$，所以
$\sum_{j\in\mathbb Z}|c_j|=m_u(1)=u/\sin u$。
乘子就是按这些系数叠加沿 $\omega$ 平移 $\pi j/9$。由绝对值、凸性和空间平移不变性，
$$
 \int(|p|-9M/\sin u)_+^4
 \le [u/(2h\sin u)]^4 \int(|\Delta X|-2M)_+^4 .
$$
取 $H(t)=\operatorname{sign}(t)(|t|-M)_+^2$。同号时比较两平方之差，异号时用两平方的和，均有 $(|a-b|-2M)_+^2\le2|H(a)-H(b)|$。施于两端的 $X-z$，用 $H'=2(|t|-M)_+$ 及区间长度 $2h$ 的 Cauchy，得
$$
 \int(|\Delta X|-2M)_+^4\le64h^2\int(|X-z|-M)_+^2 p^2 .
$$
三维方向均匀平均下，$|p|$ 在 $[0,\sqrt G]$ 均匀，左侧方向四次截尾变为 $G^2(1-9M/(\sin u\sqrt G))_+^5/5$，右侧的 $p^2$ 变为 $G/3$。因此常数为 $540 u^2/\sin^4u$。取 $u=233/200$，[tail.py](tail.py) 用交错 Taylor 有理下端得到 [tail.json](tail.json) 的 $9/\sin u<9.796$，常数小于 1028.452。另一方面取 $X=z+R\cos(3\theta_1)$，固定 M 令 $R\to\infty$，(3) 的最优常数至少 $3\cdot9^2=243$。这不是对一般平方和场的限制。

## 4　径向试探及缺口

改取 $A_2=G$，则每壳直接配方为 $\|F\|^2\le\int[a^2+(B_1+eG)^2+G\phi^2/(2r)]$。按 (3) 的常数 C 及倍数 $b_0>1$，可以把 $e^2G^2/\lambda$ 分成
$$
 \frac{e^2 b_0 C}{\lambda}(|x-z|-M)_+^2G,\qquad
 F_0(G)=\frac{e^2}{\lambda}G^2[1-b_0(1-9.8M/\sqrt G)_+^5].
$$
这是空间积分不等式。设 $W=1/(2r\lambda)$，
$$
 v=d'+\lambda\kappa/2+em y-B_1'+2eB_1/\lambda+
    e^2 b_0 C(|x-z|-M)_+^2/\lambda .
$$
对固定 x，(2) 中以 $b=1$ 且把 $T\phi$ 替为下式关于 G 的上端
$$
 v G+F_0(G)+(T-G)\phi+\tfrac23 TG\phi_G+W G\phi^2 .
$$
形式上以 $\phi=(2T/(3W))\partial_G\log f$ 线性化，取 $u=\sqrt G$，再以 $u e^{-3u^2/(4T)}$ 共轭，得到作用于半轴零端 Dirichlet 函数的算子
$$
 \frac{(2T/3)^2\partial_u^2+2T-u^2}{4W}+v u^2+F_0(u^2).
$$
[radial.py](radial.py) 用有限区间网格最大特征值相对 v 的切线试算。$x\in[-15,15]$ 共 70 格，$u\in[0,400]$ 步长一，$r=5.474,\lambda=1.52,z=.7,b_0=1.4$。在 [radial.json](radial.json) 中，若假设 $M=3,C=243$，试算约 94.27。实际已证 $C=1029$ 在 $M=3,4$ 时分别约 317.47、376.12。C 为 0、100 的行只是灵敏度对照，单模必要条件已排除它们。当前既无较小 C 的证明，也没有对离散算子、格间、超出计算区间的场值和梯度作严格外包。不能由此判定真实信号。

## 5　复算

从仓库根目录运行。前两项是严格有理检查，依赖上游固定模型与系数输入。后面三项只是浮点试算，数值可随求解器版本略有变化。

~~~powershell
python -B -X utf8 goal03_dynamic/density_flow/threshold.py
python -B -X utf8 goal03_dynamic/density_flow/tail.py
python -B -X utf8 goal03_dynamic/density_flow/sos.py
python -B -X utf8 goal03_dynamic/density_flow/radial.py
python -B -X utf8 goal03_dynamic/density_flow/pilot.py
~~~

以 directions.json 作为有理方向即可复核，无须重新求解。可选的 threshold.py --propose 产生候选。全部对象限于原连续主动单盒，未添加抽样、轨迹、初态或时间步的证据。
