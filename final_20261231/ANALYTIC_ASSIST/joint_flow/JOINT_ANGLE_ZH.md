# 电流时钟和常平移 Ward 的联合角度区间

本篇把[电流角度](../joint/ANGLE_CLOCK_ZH.md)与[零模得分损失](../joint_flux/TWO_LOSSES_ZH.md)放在同一次正交投影里。固定原 M1、物理尖球、零场、$D=1/V,\ V=R^3$，记 $f=q-Eq,\ \chi=VE f^2,\ e=e_0$。所有梯度内积含实际稳态平均。以下只有一项是实际电流的有号积分时钟，其余参数均为静态量。
$$
\begin{aligned}
 J&=V E[j_0(-L)^{-1}j_0],\qquad
 M=\partial(-L_s)^{-1}(f/\chi),\quad S=\|M\|^2,\quad
 L_s=(L+L^\dagger)/2,\\
 B&=PX^2/6-\beta e,\qquad d=\|B\|^2,\quad m=(B,e),\quad
 I=D E(\partial_0\log\rho)^2,\quad \epsilon=1/\chi,\\
 z&=(B,M)=\frac{\operatorname{Cov}(q,\int X^3/18-\beta q)}
                      {\operatorname{Var}(q)} .
\end{aligned}
$$
上式的 P 是空间尖球投影。最后一式由 $B=\partial(\int X^3/18-\beta q)$ 和对称 Dirichlet 形式得到。$\rho$ 为实际密度。用 $x=\partial(-L)^{-1}f/\chi,\ r=R_F/\chi,\ t=T_q/\chi$ 表示两个动态目标，故 $(x,e)=r,\ \|x\|^2=t$。

## 1. 联合区间

令
$$
 \begin{aligned}
 n&=2I-m,\qquad d_0=d-n^2,\quad b=1-2J,\\
 u&=m-bn,\quad v=2\epsilon-z-n,\\
 E_0&=1-b^2-u^2/d_0,\qquad E_1=S-1-v^2/d_0 .
 \end{aligned}
$$
有 $d_0,E_0,E_1\ge0$。若 $d_0=0$，则 $u=v=0$，所有相应的零比值约定为 0。固定盒必有
$$
 \boxed{\quad
 \left|r-\left(1-J+\frac{uv}{2d_0}\right)\right|
       \le\tfrac12\sqrt{E_0 E_1},\qquad
 t\le S-\frac{(z-\epsilon)^2}d .
 \quad}                                                        \tag{1}
$$
首式的区间包含于只用 J 与 S 的角度区间内，因为
$|uv|/d_0+\sqrt{E_0E_1}\le 2\sqrt{J(1-J)(S-1)}$。$E_0\ge0$ 展开恰是零模得分损失式。联合区间同时用了 $E_1$ 及平移项的符号。

记 $r_-$ 为 (1) 左端点，$t_+=S-(z-\epsilon)^2/d$。在 $\chi\to\infty$ 时，若
$$
 \liminf r_->0,\qquad \limsup t_+/r_-^2<B_0 ,
$$
则 $\liminf R_a/\chi>0$，其中 $\beta=.234,.15625$ 可分别取 $B_0=4.16,8.36$。这直接使用[两次平移证明](CENTERED_ZH.md)，因为 $t/r^2=\chi T_q/R_F^2$。两个不等式均未在实际大盒序列上验证。

## 2. 证明与额外精度

在梯度空间取前述两篇的正交变换 $O=(I+\mathcal K)(I-\mathcal K)^{-1}$，$u_e=Oe,\ v_M=OM$，其中 $\mathcal K$ 为实际不可逆部分的反对称算子。已有
$$
 x=(M+v_M)/2,\quad
 (u_e,e)=b,\quad (v_M,e)=2r-1,\quad
 (u_e,v_M)=1,\quad (M,x)=t.
$$
实际场的两条额外配对是
$$
 (u_e,B)=2I-m,\qquad (v_M,B)=2\epsilon-z.
$$
第一条来自[得分测试](../joint_flux/TWO_LOSSES_ZH.md)式 (4) 之前的等式，该篇的 $\partial_0 b_{\rm drift}=-B$。第二条来自常平移 $(B,x)=\epsilon$。把 e 和 $v_M$ 分别沿单位向量 $u_e$ 及与它正交的 $B-n u_e$ 投影，两个剩余平方范数恰为 $E_0,E_1$。对剩余部分作 Cauchy 得 (1) 首式。另有 $\|M-x\|^2=S-t$，沿 B 取投影得次式。

还可保留球面截面的全部半径。取 $\Pi$ 为向 $\operatorname{span}(e,B)$ 的正交投影，按给定 r 令 $x_0=\Pi x$，由 $(e,x_0)=r,(B,x_0)=\epsilon$ 唯一确定。令
$$
 y=x_0+(I-\Pi)M/2,\qquad
 \delta^2=S/4-\|x_0-\Pi M/2\|^2 .
$$
若 $\delta^2<0$，该 r 不能出现。否则 $\|x-y\|=\delta$，故
$$
 t\le\|x_0\|^2+\big(\|(I-\Pi)M\|/2+\delta\big)^2 .             \tag{2}
$$
这是对 (1) 次式的进一步上包改进。令 $A=P|\nabla X|^2$，$c,\omega,h$ 为两次平移证明的常数。对每个 $\lambda\ge0$ 置
$D_\lambda=(1-\lambda r)A-\lambda\omega M$，则
$$
 \boxed{\quad
 R_a/\chi\ge \lambda(c r^2+h r/\chi)
       +(D_\lambda,y)-\delta\|(I-\Pi)D_\lambda\|.
 \quad}                                                       \tag{3}
$$
证明只须把 $r(A,x)+\omega(M,x)\ge c r^2+h r/\chi$ 乘 $\lambda$，剩余线性项 $(D_\lambda,x)$ 在球面上取下界。P 是空间投影，A 不必是场梯度，若先将 A 投到场梯度子空间则可进一步收紧。若给定响应 r 的信息仅为 (1)，可在该区间内对每个 r 先最大化 (3)，然后取最小。这个步骤无需假设 r 正。各静态内积可用[普通矩投影](../joint_flux/R116_GRAM_ZH.md)的办法外包。

## 3. 联合式可严格改进两个分开的角度测试

取抽象极限例子 $\epsilon=0,\ S=2,\ J=.15,\ d=.36,\ m=.3,\ I=.15,\ z=.6$。仅用 J 与 S 给出的 $r/\sqrt t$ 下界小于 .38，零模得分损失式也允许这些数值。现在 $n=0,\ E_1=0$，故 (1) 直接给出 $r=.6,\ t\le1$，从而 $r/\sqrt t\ge.6$，高于 $1/\sqrt{4.16}$。

数据在抽象正交模型内相容。四维取 $e=e_1,\ M=e_1+e_2,\ B=.3(e_1+e_2)+\sqrt{.18}e_3$，令
$$
 Oe_1=.7(e_1-e_2)+\sqrt{.02}e_4,\qquad Oe_2=-B/.6.
$$
右端为正交单位对。也可令 $\mathcal K(e_i+Oe_i)=Oe_i-e_i$，$i=1,2$，这两个输入线性无关，且指定映射在其张成空间上配对反对称。按正交补补全反对称矩阵即可得到所需 Cayley 变换。该例只检查两种测试的逻辑强弱，没有将其当成原场的实际参数。无新增积分或确认集访问。
