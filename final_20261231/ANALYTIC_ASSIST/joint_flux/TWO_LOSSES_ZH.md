# 零频抵消需要的两笔独立损失与静态得分检验

原 M1，固定盒，$q=\int X$，$f=q-Eq$，$D=V^{-1}$，$\chi=V E f^2$。记 $L_s=(L+L^\dagger)/2$，$j=b-D\partial\log\rho$。以下两个无量纲数都在 $[0,1]$，
$$
 \delta=V\int_0^\infty E[j_0(X_0)j_0(X_t)]\,dt,\qquad
 \mu_*=1-\frac{\chi^2}{V E[f(-L_s)^{-1}f]} .                   \tag{1}
$$
$\delta$ 是 [原电流有号积分](DYNAMIC_CURRENT_ZH.md) 的零模，$\mu_*$ 只用真实稳态和对称算子。二者没有统计独立假设。它们不含外场或主动响应，不用实际零模的积分时钟。下文还给出用真实静态矩、得分和 Poincaré 上界代替二者的检验。

**定理。** 对 $\delta+\mu_*<1$ 的任何盒，
$$
 \boxed{\begin{aligned}
 \frac{R_F}{\sqrt{\chi T_q}}
   &\ge C_*:=\sqrt{(1-\delta)(1-\mu_*)}-\sqrt{\delta\mu_*}
    \ \ge\ 1-\delta-\mu_*,\\
 \frac{R_F}{\chi}
   &\ge \sqrt{\frac{1-\delta}{1-\mu_*}}\,C_* .
 \end{aligned}}                                                \tag{2}
$$
两条首界在只用这两个数的抽象反对称问题中同时可达。沿 $\chi\to\infty$ 的候选序列，若 $\limsup R_a/\chi\le0$，则
$$
 \boxed{\quad \limsup C_*\le1/\sqrt B,\qquad
            \liminf(\delta+\mu_*)\ge 1-1/\sqrt B .\quad}        \tag{3}
$$
其中 .234、.15625 分别可取 $B=4.16,8.36$，故总损失分别须超过 .509 和 .654。若 $\mu_*\to0$，改为 $\liminf\delta\ge1-1/B$，分别超过 .759 和 .880。若 $\delta\to0$，对 $\mu_*$ 有同样的必要界。任一子列上若 $\liminf C_*>1/\sqrt B$，则该子列有 $\liminf R_F/\chi>0$ 和 $\liminf R_a/\chi>0$。

## 1. 用反对称变换同时传递两个角度

在[反对称分块](SCHUR_ZH.md)的真实梯度空间中取单位向量 $e=1$，定义
$$
 M=\partial(-L_s)^{-1}(f/\chi),\quad
 P=(I-\mathcal K)^{-1},\quad O=2P-I .
$$
这里 P 是梯度空间上的算子，和空间尖球投影 $P_{\rm sp}$ 不同。$\mathcal K^*=-\mathcal K$，所以 O 正交。由 $(e,M)=1$ 和对称能量，$\|M\|^2=1/(1-\mu_*)$，故 $0\le\mu_*<1$。由电流 Poisson 解，$\|(P-I)e\|^2=\delta$。令
$$
 \theta=\arcsin\sqrt{\mu_*},\qquad \varphi=\arcsin\sqrt\delta .
$$
则 M 与 e 的夹角为 $\theta$，Oe 与 e 的夹角为 $2\varphi$。$\delta+\mu_*<1$ 等价于 $\theta+\varphi<\pi/2$。由球面三角不等式，OM 与 e 的夹角 $\gamma$ 至多为 $\theta+2\varphi<\pi-\theta$。

原 Poisson 向量 $x=u/\chi=P M=(M+OM)/2$。因此
$$
 (e,x)=\frac{\|M\|}2(\cos\theta+\cos\gamma)
   \ge\|M\|\cos\varphi\cos(\theta+\varphi)>0 .
$$
又 M 与 OM 间的夹角至少 $|\theta-\gamma|$，所以
$$
 \|x\|\le\|M\|\cos((\theta-\gamma)/2),\qquad
 (e,x)/\|x\|\ge\cos((\theta+\gamma)/2)\ge\cos(\theta+\varphi).
$$
由 $\chi T_q=\|u\|^2$ 得 (2) 的两个首界。第二个简化界只需
$$
 (1-\delta)(1-\mu_*)-(1-\delta-\mu_*+\sqrt{\delta\mu_*})^2
   =(1-\delta-\mu_*)(\sqrt\delta-\sqrt{\mu_*})^2 .
$$
在二维取 $\mathcal K$ 为乘 $\tan\varphi$ 的正向直角旋转，$M=(1,\tan\theta)$，$e=(1,0)$，则 O 为正向 $2\varphi$ 旋转，上述两个首界同时取等号。没有声称原模型能达到这个抽象端点。

若 $\liminf C_*>1/\sqrt B$，则 $\cos\varphi\ge C_*$，(2) 保证 $R_F/\chi$ 远离零。代入[全窗有号定理](../joint_flow/CENTERED_ZH.md)式 (1)，由于 $\chi T_q/R_F^2\le C_*^{-2}<B$ 有固定余量，推出 $\liminf R_a/\chi>0$。对子列取逆否即得 (3)。不需预设 $R_F$ 符号或增长。

## 2. 只用静态信息上包电流损失

写 $S=\partial\log\rho$，$A=\partial_0 b=\beta e-P_{\rm sp}X^2/6$，$I_0=D E S_0^2$，$m=E\|X\|^2/6-\beta$，$v=E\|A\|^2-m^2\ge0$。记 $s=1-\delta$。真实模型有
$$
 \boxed{\qquad (I_0-ms)^2\le v s(1-s). \qquad}                  \tag{4}
$$
取 $s_-$ 为该二次不等式在 $[0,1]$ 的最小可行点，便有 $\delta\le1-s_-$。这个有号式比简单的 $s\ge I_0^2/E\|A\|^2$ 至少一样强。

证明。$P e=\partial(-L)^{-1}(-D S_0)$，因此 $(Pe,e)=\|Pe\|^2=s$。由[得分反向方程](SOFT_CURRENT_ZH.md)第 3 节，
$L^\dagger S_0=\operatorname{div}_\rho A$，故
$$
 (Pe,A)=-E[(-L)^{-1}(-D S_0)\, L^\dagger S_0]=-I_0 .
$$
固定盒下由 (6) 的一阶得分导数界和多项式尾部保证分部，或先取生成元弱形式。把 $P e=s e+w$，则 $w\perp e,\ \|w\|^2=s(1-s)$。又 $(A,e)=-m$，对 $A+me$ 用 Cauchy 即为 (4)。

若 $P_*$ 是任一真实静态 Poincaré 上界，约定 $\operatorname{Var}(G)\le D P_* E\|\partial G\|^2$，有
$$
 1-\mu_*\ge\chi/P_* .
$$
因此 (3) 的纯静态必要条件包括
$$
 \limsup \left[
 \sqrt{s_-\,\chi/P_*}-
 \sqrt{(1-s_-)(1-\chi/P_*)}
 \right]\le 1/\sqrt B .                                       \tag{5}
$$
可以只对 f 使用对称 $H^{-1}$ 上包，等价于把 (5) 中 $\chi/P_*$ 改成更准确的 $1-\mu_*$。$I_0$ 的下界可从普通矩的 $D(E\partial_0 F)^2/E F^2$ 得到，对任意非零标量多项式 F 成立。只用下界时把 (4) 左端换为 $(I_{\rm low}-ms)_+^2$；若有上界，还可使用区间距离。$m,v$ 至多需四阶矩。

## 3. 只靠静态得分和漂移的更多线性测试

(4) 只取常量 t 向量场 $t=e$。更一般对任意多项式场向量 t，置
$$
 Z_t=(L^\dagger+Db)t,\qquad F_t=-D\operatorname{div}_\rho t .
$$
其中 $Db$ 是实际漂移的场 Jacobian。直接有
$$
 (P e,Z_t)=E[F_t S_0] .                                        \tag{6}
$$
确实对紧支撑测试标量 G，
$$
 (\partial G,Z_t)=E\langle\partial L G,t\rangle
                 =V E[F_t L G] .
$$
取 $G=(-L)^{-1}(-D S_0)$ 得 (6)。严谨地先截断 t，使 $F_t$ 紧支撑，用局部分布方程，再以固定盒得分尾部去截断。式 (6) 也可看成由 [电流梯度测试](DYNAMIC_CURRENT_ZH.md) 式 (4) 对得分方向作分部。

给定有限列 $t_i$，以 $\Gamma$ 表示 $Z_{t_i}-(Z_{t_i},e)e$ 的 Gram 矩阵，$d_i(s)=E[F_{t_i}S_0]-s(Z_{t_i},e)$。则必须有
$$
 \begin{pmatrix}
 s(1-s)&d(s)^T\\ d(s)&\Gamma
 \end{pmatrix}\succeq0.                                      \tag{7}
$$
若加入 $t=e$ 就包含 (4)。加列使可行集单调缩小。这里无需逆过程积分，虽然用到真实稳态的得分。还可将所有 $Z_t$ 先作真实梯度投影以加强。当前没有对两个深负点核实 (5) 的严格反向条件。

**检查。** 同目录 [check_two_losses.py](check_two_losses.py) 以有理运算核实两个角度的界、二维等号和数值门槛。没有新增物理积分或确认集访问。
