# 缩放弛豫曲线的短时形状能否容许隐电流退到次阶

原 M1、零外场、实际固定驱动与三维尖球。记 $q=\int X$，$s_q^2=\operatorname{Var}q$，$\chi=V s_q^2\to\infty$。取任意时间尺度 $T$，假设
$$
 T/\chi\longrightarrow\gamma\in(0,\infty),\qquad
 \rho_R(Tt)\longrightarrow \rho(t),\qquad d(t)=1-\rho(t),
$$
其中 $\rho_R$ 是真实归一化自协方差，$\rho$ 在零连续。取 $t>0$，以 $H=tT$ 为真实阶跃时长，沿用[穿越公式](CROSSING_ZH.md)的记号
$$
 \psi_H=\int_0^H P_u(q-Eq)du,\quad U_H=\partial\psi_H,\quad
 F_H=E\int U_H,\quad A_H=E\int |\nabla X|^2 U_H,
 \quad J_H=E[j_0\psi_H\mid q].
$$
这里 $F_H,A_H$ 都是阶跃积分。$k_H$ 是方向穿越通量，$w_H=U_H-E[U_{H,0}\mid q]e_0$。下面一律**先取盒长极限，再令 $t\downarrow0$**。不假设能把有限盒的原点导数直接传到极限。

## 1　两种形状迫使真实隐电流承担全部首阶通量

若下列任一条件成立，
$$
 \begin{array}{ll}
 \text{(i)}& d(t)/t\to\infty,\\
 \text{(ii)}& d(t)=a_2t^2+o(t^3),\quad a_2>0,
 \end{array}
$$
则有
$$
 \boxed{\quad \lim_{t\downarrow0}\limsup_R
  \frac{\|U_H\|_{L^2(\mu)}}{\chi d(t)}=0.\quad}                \tag{1}
$$
因此相同双极限下，
$$
 \frac{\|k_H-J_H\|_{L^2(p)}}{s_q^2 d(t)}\to0,\qquad
 \frac{E J_H}{s_q^2 d(t)}\to1,\qquad
 \frac{\|w_H\|_{L^2(\mu)}+|F_H|+|A_H|}{\chi d(t)}\to0 .        \tag{2}
$$
这直接给两项真实反馈的相对量级。确实 $k_H-J_H=D E[U_{H,0}\mid q]$，$E k_H=s_q^2(1-\rho_R(H))$，梯度投影收缩，且 $P|\nabla X|^2$ 的稳态二范数一致有界。条件 (i) 包含 $d(t)\sim c t^\alpha$、$0<\alpha<1$。极限谱有非零二矩且绝对三矩有限时，余弦展开和支配收敛给 (ii)。

这不限于[反向相对熵无穷](SPECTRAL_ZH.md)的情形。例如概率密度 $8/[3\pi(1+y^2)^3]$ 的相关函数为 $(1+|t|+t^2/3)e^{-|t|}$，$d(t)=t^2/6+O(t^4)$，标准 Cauchy 对它的相对熵有限。该例只区分两个充分条件，未断言是原模型的极限。

## 2　线性斜率与二次项后的三次系数

对 $d(t)>0$ 记
$$
 j_* = \liminf_{t\downarrow0}\liminf_R \frac{E J_H}{s_q^2 d(t)} .
$$
取 $B=1.0865$，不附加任何主动响应条件。若另外有
$$
 \limsup_{t\downarrow0}\limsup_R
 \frac{F_H A_H}{\chi^2 d(t)^2}\le0 ,                            \tag{3}
$$
则可改取 $B=4.16$（全窗）或 $B=8.36$（$\beta\le.15625$）。有以下两项有号检验，
$$
 \boxed{
 \begin{aligned}
 d(t)=a_1 t+o(t),\quad a_1>0
   &\quad\Longrightarrow\quad j_*\ge 1-\sqrt{\gamma/(B a_1)},\\
 d(t)=a_2 t^2-b_3 t^3+o(t^3),\quad a_2>0
   &\quad\Longrightarrow\quad b_3\ge0,\qquad
 j_*\ge 1-\sqrt{3\gamma b_3/(2B a_2^2)} .
 \end{aligned}}                                                \tag{4}
$$
例如有限盒的 $[1-\rho_R(Tt)]'(0+)=T/\chi$。若斜率传到极限即 $a_1=\gamma$，即使不要求主动响应消失，$j_*>.0406$。若 (3) 也成立，则两质量窗分别有 $j_*>.509,.654$。因此对线性斜率，零模涨落响应恢复与原点斜率交换极限不能同时成立。

对于二次开头，若隐流不留下正的首阶贡献，即 $j_*\le0$，则 $\gamma b_3/a_2^2\ge2B/3$，三种 B 分别要求该比值严格超过 $.7243,2.773,5.573$。若只假定主动阶跃本身满足 $\lim_{t\downarrow0}\limsup_R |A_H|/(\chi d(t))=0$，在 (4) 两种形状下由下节的有界性可推出 (3)。

## 3　因果时间差分给出二次开头的精细界

用[谱证明](SPECTRAL_ZH.md)的半轴向量 $w_R(u)=\sqrt{2T/\chi}\,\partial P_{Tu}q$，在负半轴按零延拓，$\int\|w_R\|^2=1$。令
$$
 Q(t)=\limsup_R\frac{E\|U_H\|^2}{\chi^2}
      =\frac\gamma2\limsup_R\left\|\int_0^t w_R(u)du\right\|^2.
$$
由[有限时刻能量](CROSSING_ZH.md)的预测上包，
$$
 Q(t)\le (\gamma t/2)d(t)(2-d(t)) .                             \tag{5}
$$
这足以处理 (i) 以及线性斜率。二次开头需要多用一次因果性。

若 $d(t)=a_2t^2+o(t^2)$，极限谱 $\mu$ 存在且有二矩 $m_2=2a_2$。确实各盒的重标谱特征函数为 $\rho_R(Tt)$，由概率测度的特征函数连续性定理得到弱收敛。再对 $(1-\cos ty)/t^2$ 用 Fatou 和二次上包即得二矩。以下 $\rho''(t)=-\int y^2\cos(ty)\mu(dy)$。有
$$
 \boxed{\qquad Q(t)\le
    \frac\gamma2\left[\int_0^t \sqrt{2u(m_2+\rho''(u))}\,du\right]^2
    \le\frac{\gamma t^2}2[m_2 t+\rho'(t)].\qquad}              \tag{6}
$$

为证第一式，取 $h>0$，$v_h(u)=[w_R(u)-w_R(u-h)]/h$，这是因果向量。由时间平移和 Plancherel，
$$
 \int_0^u\|v_h(r)\|^2dr\le\int_{\mathbb R}\|v_h(r)-v_h(r-u)\|^2dr
  =\int |1-e^{-iuy}|^2 |1-e^{-ihy}|^2h^{-2}\,\mu_{R,T}(dy).
$$
关键是 $0<r<u$ 时被减项为零。固定 h 的右端为有界连续测试，先取 $R\to\infty$，再送 $h\downarrow0$，右端趋于 $2(m_2+\rho''(u))$，最后一步仅需**极限谱**二矩。另一方面，
$$
 \left\|\int_0^t w_R(r)dr-\int_0^t(t-r)v_h(r)dr\right\|
 \le\sqrt h ,\qquad
 \left\|\int_0^t(t-r)v_h(r)dr\right\|
 \le\int_0^t\sqrt{u\int_0^u\|v_h(r)\|^2dr}\,du .
$$
第一式只在末 h 时段有权重误差，第二式用 Fubini 和 Cauchy。右边代入前式，先固定 h 以 $16/h^2$ 控制内积分取盒长极限，再用 $4m_2$ 控制极限测度下的内积分取 h 极限。得到 (6) 首式。第二式对 u 用 Cauchy，$\rho'(0)=0$。

记 $g(t)=m_2 t+\rho'(t)$。其导数为 $\int y^2(1-\cos ty)\mu(dy)\ge0$，故 g 非负非减。若有 (4) 的二次展开，
$$
 \int_0^t g(u)du=m_2t^2/2+\rho(t)-1=b_3t^3+o(t^3).
$$
这给 $b_3\ge0$ 且 $g(t)=3b_3t^2+o(t^2)$。后一式以 $[(1-\delta)t,t]$ 与 $[t,(1+\delta)t]$ 上积分均值夹住 g，再令 $\delta\downarrow0$，不直接求余项的导数。因此
$$
 Q(t)\le (3\gamma b_3/2)t^4+o(t^4).                              \tag{7}
$$
当 $b_3=0$ 即得 (ii)。证明从未假设各有限盒谱有二矩。

## 4　把时间代价交给实际零模与主动参数

固定 $t>0$，由[脉冲上界](CROSSING_ZH.md)，$\|\partial P_Hq\|_{L^2}\le C(1+\sqrt\chi)$，而 $\mathcal A U_H=\partial P_Hq-e_0$。由[真实涨落间隙](../fixed_bias/CLOCK_GAP_ZH.md)式 (3) 和 $|F_H|=O(\chi)$ 得
$$
 1.0865\limsup_R (F_H/\chi)^2\le Q(t).
$$
若加上 (3)，则[两次平移](../joint_flow/CENTERED_ZH.md)的时域二次型在此处给
$$
 c (F_H/\chi)^2 \le F_H A_H/\chi^2 +\omega E\|U_H\|^2/\chi^2+o(1)
$$
对每一个固定 t 成立，因为端点储能导数与 $h F_H$ 至多 $O(\chi^{3/2}+\chi)$。具体时域式见[两次平移](../joint_flow/CENTERED_ZH.md)第 6 节及[穿越公式](CROSSING_ZH.md)第 3 节。以 $c\ge.0105$ 和 $c/\omega>B$ 除后，先取盒长上极限，再除以 $d(t)^2$ 并取 t 上极限。两种情形均得到
$$
 \limsup_{t\downarrow0}\limsup_R |F_H|^2/(\chi^2 d(t)^2)
 \le B^{-1}\limsup_{t\downarrow0}Q(t)/d(t)^2 .
$$
代入 $F_H/\chi=1-\rho_R(Tt)-E J_H/s_q^2$、(5)、(7)，即得 (4)。

[check_cusp.py](check_cusp.py) 核对有理阈值和有限熵例子。未判定原候选的极限相关形状，亦未将任一缩放阶跃当成静态值。没有新增物理积分或访问确认集。
