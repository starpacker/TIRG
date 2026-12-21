# 在同一稳态下限制真实速度、其方向和原五帧的 KL

三维连续主动稳态中，旋度固定了流速的一部分。利用同一个显式向量场，可以同时限制真实耗散与六个可见实模的耗散。这里所有期望都在原截球和 $g=.02$ 上，比较高斯只用于构造向量场及积分余项。

## 1　真实速度的投影和平方恒等式

令 $B$ 为[原漂移](../hodge_force/PROOF.md)，$\mu$ 为其不变密度，$L=\Delta+B\cdot\nabla$，$v=B-\nabla\log\mu$，$V=\mu|v|^2$。附录所需积分分部来自[真实得分正则性](../../research159/proof.md)与[截断论证](../hodge_force/PROOF.md)。用实场欧氏内积和二形式无序对内积。下文把实部和立方群平均放在所有向量场运算前。定义

$$
 B^0=-Qy,\quad y=X-.824 e_0,\quad q_i=K_i+2.974,\quad K_i=9|i|^2,\quad D=B-B^0 .
$$

$\delta_b=-\sum(\partial_i+b_i)\iota_i$，$\delta_0$ 以比较高斯 $\gamma$ 的漂移 $B^0$ 代入，$\delta_\mu$ 以 $\nabla\log\mu$ 代入。对正次外形式，$R_0$ 是 $d\delta_0+\delta_0d$ 的逆。置

$$
 H=R_0^{(2)}dB,\quad U=\delta_0H,\quad C=D-U,\quad T=v-U,\quad
 \delta_*=\delta_{B-U}=\delta_0-\iota_C,\quad g_*=\iota_C H .
$$

三腿频率和除入 $dB$，其分母对三个槽全对称，故 $dH=0$。于是 $dU=dB$，$\delta_0U=0$。$C,T$ 都是梯度。由 $\operatorname{div}(\mu v)=0$，$\mu v\cdot U=V$，得到
$$
 V=\mu|U|^2-\mu|T|^2,\qquad \mu|T|^2=-\mu U\cdot C .
$$
后一式用 $T=C-\nabla\log(\mu/\gamma)$，且 $\mu U\cdot\nabla\log(\mu/\gamma)=0$，由 $\delta_0 U=0$ 分部。

对任意合格二形式 K，$\delta_\mu=\delta_*+\iota_T$ 给 $\mu T\cdot\delta_*K=0$，因为 $dT=0$ 且内乘两次相同向量为零。特别取 $K=H$，得
$$
 \mu T\cdot g_*=-\mu|T|^2,\qquad
 \|2T+g_*\|_{2,\mu}=\|g_*\|_{2,\mu}. \tag{1}
$$
这是对方向的限制。对任意试探标量 G 和二形式 K，置 $r=\alpha-dG-\delta_*K$，则
$$
 \left|\mu v\cdot\alpha-\mu U\cdot(\alpha-dG)+\tfrac12\mu g_*\cdot r\right|
 \le\tfrac12\|g_*\|_{2,\mu}\|r\|_{2,\mu}. \tag{2}
$$
只需在 $\mu v\cdot dG=0$ 后把 T 与 $\delta_*K$ 的配对去掉，再用 (1)。对多项式，可取 $G=\delta_0R_0^{(1)}\alpha,\ K=dR_0^{(1)}\alpha$。这时 $\alpha-dG=\delta_0K$，$r=\iota_C K$，误差积中多一份漂移差。应用于有限时间项时可先取 $G=K=0$，无需对无限级数求逆。

[真实力的估价](../hodge_force/PROOF.md)给 $\|g_*\|_{2,\mu}\le .4421013273336$。对[原分裂支撑](../reachable/REPORT.md)的 fit 选取，记 $\alpha$ 为有限曝光余项与回溯余项之和，已去掉的梯度可任取。$F=S_{\rm fit}+\mu v\cdot\alpha$，$S_{\rm fit}\ge5.03232129350029\cdot10^{-6}$。若 $G=K=0$，式 (2) 的中心为 $\mu(U-g_*/2)\cdot\alpha$，误差乘子为 $.2210506636668$。当且仅当已另有中心的下界，才能把它加入静态部分。若该下界为零，真实余项二范小于 $22.76546\cdot10^{-6}$ 就足够判正。目前两项均未知。七、八腿的比较二范不在此处代入。

## 2　全场耗散区间

在酉复 Fourier 基，取正负两侧所有模，$i+j=o$ 在球内才保留。由[逐槽复核](../hodge_review/REVIEW.md)，
$$
 U_o=\sum_{i+j=o}u(i,j):y_i y_j:,\qquad
 u(i,j)=\frac{(K_i-K_o)q_i+(K_j-K_o)q_j}{50(q_i+q_j+q_o)} .
$$
对立方对称权重 $a_o$，用 $P_a=\sum a_o|U_o|^2$。Wick 乘积的常数为 $2\sum_{i,j}a_{i+j}u(i,j)^2/(q_iq_j)$，二次项为 $4\sum_{i,j}a_{i+j}u(i,j)^2:y_i y_{-i}:/q_j$。四次项对每个零动量无序组 $(i,j,k,l)$ 求三种两两分配的 $a_{i+j}u(i,j)u(k,l)$ 之和，再乘 $8/\prod_s n_s!$，$n_s$ 是各动量重数。按轴置换和反号聚成轨道，保留 $K=81$ 的两个不同轨道。

[flow.py](flow.py) 把表缩放 $10^{-6}$ 后以 $10^{-24}$ 为单位向外舍入，计价后还原。对 $X=Z+W$，$Z\sim\gamma$，一阶位移用[联合生成元](../mixed/PROOF.md)。纯二、四位移项用相等槽数的动量块，四次中两、三个位移项用[四次迹](../triangle2/CROSS.md)。整场二范取 $.247$，由[共同二阶](../zero_static/PROOF.md) $Q\ge2.974I$ 得，非零模与四阶沿[加权矩](../weighted/PROOF.md)。同一公式对各个确定权重有效，不增加估计的随机事件。

取 $a=1$，比较常数 1.05484108，一阶位移在 $[-.105378,.096176]$，高阶合计绝对上界 .109470。由有理端点得 $\mu|U|^2\le1.26048576835396744871$。下端需独立论证。记
$$
 c=\mu\langle dB,H\rangle=\sum_o w_o\,\mu|X_o|^2,\qquad
 w_o=\sum_{i+j=o}\frac{(K_i-K_j)^2}{1250(q_i+q_j+q_o)} .
$$
[power.py](power.py) 下端以[得分投影](../../goal03r7/THEORY.md)用 $t_i=1+K_i+4.313/2$，$\mu|X_i|^2\ge1/t_i-V_i/(4t_i^2)$，$\sum V_i\le1.260486$。上端取同壳最大权并用[矩阵比较](../../goal03r14/THEORY.md)参数 $1,1.6$。得 $1.0474804<c<1.0934905$。用[真实得分的 Bochner 分部](../hodge_flow/PROOF.md)独立估计 $\mu|\delta_\mu H|^2\le2c-.98916602$，由 Cauchy 和未截尾端点，
$$
 .99224125420225806000\le V\le1.26048576835396744871 .
$$
全场连续路径的方向 KL 为 $.016V$。$c$ 本身不是耗散率，$\mu|U|^2$ 的下端也不能用于 V。

## 3　将速度的方向限制传入相机

沿[反向路径控制](../../research157/proof.md)与[隐藏反馈](../../research160/proof.md)，$O$ 是可见六实模投影，$N=I-O$，$V_o=\mu|Ov|^2,\ V_n=\mu|Nv|^2$。在倒序路径末段 $T_0=.012$ 的相对时刻 $x$，取控制强度 $y=.10+.51x+.39x^3$，之前控制位移为零。方程中仅在 $N$ 空间强迫 $2y Nv$，所有可见读数逐点不变。保留 160 的非线性反馈与开关，取四次积分阈值 5400、梯度能量阈值 375。令
$$
 b=T_0\exp[T_0(.008\cdot375/.9514-1)]\int_0^x y(u)\,du .
$$
沿 [201 的线性及非线性估计](../../research201/proof.md)，线性低域常数 $B_1=\sqrt{C_o}(\sqrt{5400}/2+.36\sqrt{375})$，其中[原相机乘法常数](../../goal03r4/steady.py)为 4.152 和 3.898。其余项记 $z=Eb+2Wb^2+4Jb^3$，E、W、J 按 [sensor.py](sensor.py) 实现 160 的高尾、二次及三次项，全场驱动仍用 $\sqrt{11}$。用 [edge2 的实速度矩递推](../edge2/PROOF.md)和 V 新上端，四、六矩上端分别为 4250、31600000，非零壳加权矩为 2010、11110000。B 的见证二矩也只替换这些端点，均值沿用原值。

半控制平方均值至多
$$
 [\sqrt{V_o+((1-y)^2+B_1^2 b^2)V_n+2B_1 b\sqrt{V_oV_n}}+z]^2 .
$$
取 $r=.184$，$\ell=1+B_1 b/\sqrt r$，$m=(1-y)^2+B_1^2 b^2+B_1 b\sqrt r$。根内用 $\ell V_o+mV_n$ 上包。再取任意正数 $t$，平方上端为
$(1+z/t)(\ell V_o+mV_n)+z(t+z)$。在 1024 个等宽格内 y 取左端，b 取右端，$t=\sqrt{1.26(r\ell+m)/(1+r)}$ 只选取 Young 参数。加上最初 $.004V$，得
$$
 I\le p V_n+q V_o+z_0 .
$$
实速度为原稳态下的等变向量，按有符号置换轨道取可见比例 $f_i=1/3,1/6,1/12$ 于 $K_i=9,18,45$，其他为零。由 $\mu v\cdot U=V$，对 $\lambda>p+(q-p)/3$ 且 $q>p$，
$$
 pV_n+qV_o=\mu\sum_i[\lambda\operatorname{Re}(\bar v_i U_i)-(\lambda-p-(q-p)f_i)|v_i|^2]
 \le\mu P_a,\qquad a_i=\frac{\lambda^2}{4(\lambda-p-(q-p)f_i)} . \tag{3}
$$
取 $\lambda=2.36p$。这一步将不同壳的速度和总耗散放在同一个平方中。以第 2 节的方法计算加权多项式，再加 $z_0$，得 A、B 上端 $.01497636201448098472,.01485479698397195437$ nat。[另一套算术](../hodge_review/SENSOR.md)独立复算了反馈与投影。以上不影响任何物理时间步，不要求修改相机或制备方式。
