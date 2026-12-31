# 真实漂移谱的全频严格下界，以及仅用两条自相关读出隐电流

原 M1、固定 $a=.18\sqrt3$、零外场、三维物理尖球、$0\le\beta=-\tau\le.234$。$D=1/V$，$b$ 是原漂移，$f=q-E q$，$s^2=E f^2$，$\chi=V s^2$，$b_0=Lq$。本篇的谱 $S$ 是无 $2\pi$ 因子的双侧 Fourier 变换。先在固定盒计算所有量。

**无条件全频结论。** 对每个充分大盒、任意频率 $\xi\in\mathbb R$、任一确定性实单位方向 h，
$$
 \boxed{\quad \frac V2 S_{\langle h,b\rangle}(\xi)
       \ \ge\ \frac{.0796}{1+(\xi/.614)^2}.\quad}                \tag{1}
$$
该界也适用于原零模，且对趋零但非零的频率一致。固定盒在零频恰有 $V S_{\langle h,b\rangle}(0)/2=1$。第 2 节给只用 $f,b_0$ 各自的自相关、不用任何交叉时序或得分的外场响应与**平均隐电流**等式。

**用于主动响应。** 定义真实指数半值时间 $T_E$ 及
$$
 \lambda_*=1/T_E,\qquad
 G_*=V\int_0^\infty e^{-\lambda_*t} E[b_0(X_0)b_0(X_t)]dt .
$$
沿任意 $\chi\to\infty$ 的序列，不预设 $T_E/\chi$ 的上下界，必有
$$
 \liminf G_*>.5398.
$$
若相应指数折扣主动响应 $A(\lambda_*)$ 满足 $\limsup A(\lambda_*)/\chi\le0$，则
$$
 \boxed{\qquad
 \liminf G_*\ \ge\ 1-\frac1{2B}\ >
 \begin{cases}
 .8798,& B=4.16\quad(\beta\le.234),\\
 .9401,& B=8.36\quad(\beta\le.15625).
 \end{cases}\qquad}                                          \tag{2}
$$
故只要 $G_*$ 的上极限低于相应门槛，同时有 $\liminf A(\lambda_*)/\chi>0$ 和 $\liminf F(\lambda_*)/\chi>0$。与[静态残差检验](../joint/DRIFT_ZH.md)不同，本判据仅用漂移自身的折扣谱，$f$ 的记录只用于选时间窗。第 4 节给原无折扣实频率对应的门槛。

## 1　每个保留方向的漂移功率谱

取 $f_h=\langle h,X-E X\rangle$，$b_h=Lf_h$，$v=\partial(i\xi-L)^{-1} f_h$，零频逆作用在中心化函数上。则 $\partial(i\xi-L)^{-1}b_h=i\xi v-h$，由稳态平方等式有
$$
 V S_{b_h}(\xi)/2=E\|i\xi v-h\|^2 .
$$
以保留 Fourier 基写 $k$ 为物理频率平方，[真实涨落间隙](../fixed_bias/CLOCK_GAP_ZH.md)的常数为
$$
 z=E\int X^2,\quad r=z-6\beta>1.04,\quad C_k=r+54k,\quad
 W_k=12.5+3.5(r-1.04)+48a^2 k z,\qquad C_k^2\ge .0865 W_k.
$$
令 $p_l=i\xi(E v)_l-h_l$，用该文式 (3) 于 $i\xi v$。因 $\mathcal A v=i\xi v-h$，得
$$
 \frac V2 S_{b_h}(\xi)
 \ge \sum_l\left[|p_l|^2+
      \frac{|(C_k+6i\xi)p_l+C_k h_l|^2}{W_k}\right]
 \ge \sum_l \frac{C_k^2|h_l|^2}{W_k+C_k^2+36\xi^2}.
$$
第二式逐模作复平方配方。$C_k^2/(W_k+C_k^2)>.0796$，$(W_k+C_k^2)/36>.614^2$，证明 (1)。在矩阵谱的复 Hermitian 二次型中同理，向量 h 可取复数，使用 $E[\overline{b_h(X_0)}b_h(X_t)]$ 的谱。即使不同时间方向使用不同的实线性组合，同一个矩阵下界仍适用。

例如取长度 H 的常系数矩形时间窗，逆 Fourier 变换给出
$$
 \frac V{2H}\operatorname{Var}\int_0^H b_h(X_t)dt
 \ge .0796\left[1-\frac{1-e^{-.614H}}{.614H}\right].
$$
这里归一化 Lorentz 谱对应核 $.614 e^{-.614|t|}/2$。此下界适用于所有 H，未用任何混合率上界。

## 2　无交叉记录的外场和平均电流公式

记 $C_f(t)=E[f(X_0)f(X_t)]$，$C_b(t)=E[b_0(X_0)b_0(X_t)]$，$F_t=E\partial_0P_t f$ 为外场脉冲。稳态乘积律给
$$
 2D F_t=-C_f'(t)-E[b_0(X_0)f(X_t)]
        =-C_f'(t)+\int_t^\infty C_b(v)dv .                     \tag{3}
$$
第二个等号用 $L f=b_0$ 和固定盒去相关。因 $E[b_0 f]=-D$，$\int_0^\infty C_b=D$。这也得到第 1 节的零频归一化。记 $F^{[H]}=\int_0^H F_tdt$，$J^{[H]}$ 为[有限滞后通量](CROSSING_ZH.md)中的条件电流记忆，$\rho=C_f/s^2$。由 (3) 与真实通量，
$$
 \begin{aligned}
 2 F^{[H]}/\chi
   &=1-\rho(H)+H/\chi-\operatorname{Var}(\int_0^H b_0(X_t)dt)/(2s^2),\\
 2 E J^{[H]}/s^2
   &=1-\rho(H)-H/\chi+\operatorname{Var}(\int_0^H b_0(X_t)dt)/(2s^2).
 \end{aligned}                                                  \tag{4}
$$
因 $\int_0^H(H-v)C_b(v)dv$ 是漂移积分方差的一半。此式不要求同一条试验记录内同步获得 q 和 $b_0$，只要求两者来自同一原稳态。特别在无折扣静态极限，固定盒有
$$
 2R_F=\chi+V\int_0^\infty t C_b(t)dt,\qquad
 2VE J_\psi=\chi-V\int_0^\infty t C_b(t)dt.                      \tag{5}
$$
不对有号一阶矩作绝对值替换。

对 $\Re\lambda\ge0$ 记 $F(\lambda)=\int_0^\infty e^{-\lambda t} F_tdt$，$A(\lambda)$ 为主动响应的同种变换，$G(\lambda)=V\int_0^\infty e^{-\lambda t}C_b(t)dt$，$d_\lambda=1-\lambda\int_0^\infty e^{-\lambda t}\rho(t)dt$。若 $\lambda\ne0$，则
$$
 2\lambda F(\lambda)=1+\lambda\chi d_\lambda-G(\lambda),\qquad
 2\lambda V E J_\lambda=\lambda\chi d_\lambda-1+G(\lambda).     \tag{6}
$$
对复数 $J_\lambda$ 仍用 $E[j_0(\lambda-L)^{-1} f\mid q]$。式 (6) 来自 (3) 和稳态通量的线性延拓。这里只恢复平均 $EJ_\lambda$；一般没有恢复整条条件曲线。$b_0$ 是完整原场的已知观测，不假设冻结相机能提供它。

## 3　由指数半值时间看漂移谱的下降幅度

由[真实未来预测](FORECAST_ZH.md)，$d_{\lambda_*}=1/2$。记 $x=\lambda_*\chi>0$，$y=\lambda_* F(\lambda_*)$，$v=\partial(\lambda_*-L)^{-1}f$，则
$$
 G_*=1+x/2-2y,\qquad y^2\le\lambda_*^2 E\|v\|^2\le x/4 .
$$
只须考察 $G_*$ 有界的子列，于是 $x$ 有界，$\lambda_*\to0$。再次用涨落间隙的零模式，
$$
 E\|v\|^2\ge F^2+|(r+6\lambda_*)F-6|^2/W_0,
 \qquad 1.0865 y^2\le x/4+o(1).
$$
故 $G_*\ge1+x/2-\sqrt{x/1.0865}-o(1)\ge1-1/(2\cdot1.0865)-o(1)$。

若 $\limsup A(\lambda_*)/\chi\le0$，只须处理 $G_*\le1-\delta$、$\delta>0$ 的子列。此时 $y\ge\delta/2$ 且 $x\ge\delta^2$。使用[两次平移](../joint_flow/CENTERED_ZH.md)的系数及 [BAND](BAND_ZH.md) 式 (5)，有
$$
 c y^2\le \omega\lambda_*^2 E\|v\|^2
     + y\lambda_*[A(\lambda_*)-h]\le\omega x/4+o(1).
$$
因 $c/\omega>B$，$G_*\ge1+x/2-\sqrt{x/B}-o(1)\ge1-1/(2B)-o(1)$。这证明 (2) 及其子列逆否结论。另由 (6)，[全频带证明](BAND_ZH.md)所需的单一窗口条件 $\limsup E J_{\lambda_*}/s^2\le0$，当 $x$ 上下有正的有限界时等价于 $\limsup[G_*-1+x/2]\le0$。这把该条件改写为两项被动自相关信息。

## 4　无折扣频率上的有号结论

取任意非零实频率 $\xi\to0$，令 $G_b=V S_{b_0}(\xi)/2$，$F=F(i\xi)$，$A=A(i\xi)$，$N^2=E\|\partial(i\xi-L)^{-1}f\|^2$。第 1 节给
$$
 G_b=1+\xi^2 N^2-2\Re(i\xi F).
$$
只要 $G_b<1$，就有 $|F|\ge(1-G_b)/(2|\xi|)$ 和
$N^2/|F|^2\le1/(1-G_b)$，后式由 $1-G_b+\xi^2 N^2\ge2|\xi|N\sqrt{1-G_b}$ 得到。因此若 $\limsup G_b<1-1/B$，不预设任何静态时钟与隐流条件，
$$
 \liminf \Re(A/F)>0,\qquad \liminf |\xi A|>0.
$$
这是因 $\Re(A/F)\ge c-\omega/(1-G_b)-|h|/|F|$，且 $c\ge.0105$。若 $|\xi A|\to0$，相应的 $\liminf G_b$ 在两个窗中分别至少为 $1-1/4.16$ 或 $1-1/8.36$。未证明原候选存在足够大的漂移谱下降。零频 $G_b=1$，这里不能替代静态检验。

[check_drift_spectrum.py](check_drift_spectrum.py) 检查复配方和有理阈值。没有新增物理积分或访问确认集。
