# 用两条零频功率的差直接读出联合有号响应

原零场 M1、固定 $a=.18\sqrt3$、$D=1/V$。沿用[伸缩判据](DILATION_LAG_ZH.md)的 $S,B,C,f=q-m,\chi=V E f^2$，$m=Eq$。再定义
$$
 P_0=\tfrac1{18}\int X^3-\beta q,\qquad U=S-mq,\qquad
 W=B-3a\sigma S-m P_0 .
$$
除前文式 (1) 外只需 $LP_0=\langle b,PX^2/6-\beta e_0\rangle+D N q/3$，$LU=LS-m b_0$。所有量都来自真实完整场。取 $\sigma=0$ 对应纯主动响应。

## 1. 不用方向性滞后的静态充要判据

任取实数 $l>0$，对两条中心化信号 $Z_\pm=f\pm l LW$ 取
$$
 \mathcal P_T(Z)=\frac{V}{2T}{\rm Var}\left(\int_0^T Z(X_s)ds\right),
 \qquad \mathcal P(Z)=\lim_{T\to\infty}\mathcal P_T(Z)
 =V\int_0^\infty E[Z(X_0)Z(X_t)]dt .
$$
每个固定盒精确有
$$
 \boxed{\quad
 \mathcal P(Z_\pm)=\chi T_q+l^2 E\|\partial W\|^2
                       \mp 6a l (R_a+\sigma R_\tau).
 \quad}                                                       \tag{1}
$$
特别取 $l=\chi$，
$$
 \boxed{\quad
 \frac{R_a+\sigma R_\tau}{\chi}
 =\frac{\mathcal P(f/\chi-LW)-\mathcal P(f/\chi+LW)}{12a} .
 \quad}                                                       \tag{2}
$$
两项各自非负。若负号信号的严格下端高于正号信号的上端，就证明响应严格正；差额需要有正下极限才能排除相对于 $\chi$ 的一阶消磁。可以直接对同一对时间积分的协方差构造联合区间，避免分别估计两个大平方。

证明取 $u=\partial(-L)^{-1} f$。平移 Ward 给 $E\langle\partial P_0,u\rangle=1$，伸缩判据给 $E\langle\partial B,u\rangle=m+3aR_a$。故
$E\langle\partial W,u\rangle=3a(R_a+\sigma R_\tau)$。另一方面由稳态平方恒等式 $\mathcal P(Z_\pm)=E\|u\mp l\partial W\|^2$，展开即得。若 W 中的 m 使用估计值 $\widetilde m$，式 (2) 右边多出 $(m-\widetilde m)/(3a\chi)$，可以单独包围。

## 2. 有限窗的两个端点修正

对任意 F 定义实际增量
$$
 M_F(T)=F(X_T)-F(X_0)-\int_0^T LF(X_s)ds .
$$
写 $I_T=\int_0^T f(X_s)ds$，$A_t=E\langle A,\partial P_t f\rangle$，$R_\tau(t)=-E\langle X,\partial P_t f\rangle$。每个固定 $T>0$ 满足
$$
 \boxed{\quad
 3a\int_0^T(1-t/T)[A_t+\sigma R_\tau(t)]dt=
 \frac{V}{2T} E[I_T M_W(T)+f(X_T)M_U(T)] .\quad}             \tag{3}
$$
右侧首项展开为
$$
 \frac{\mathcal P_T(Z_-)-\mathcal P_T(Z_+)}{4l}
 +\frac V{2T}E[I_T(W(X_T)-W(X_0))].
$$
后一项及 $V E[f(X_T)M_U(T)]/(2T)$ 均不能漏掉。可直接测量，亦可分别用
$$
 \sqrt{2V\,\mathcal P_T(f)\operatorname{Var}(W)/T},\qquad
 \sqrt{\chi E\|\partial U\|^2/(2T)}
$$
上包。它们在固定盒随 T 增长消失，没有默认体积一致。

记 $d_F(t)=E\langle\partial F,\partial P_t f\rangle$。有限时伸缩式及平移对易 $d_q'=-d_{P_0}$ 给
$$
 3a[A_t+\sigma R_\tau(t)]=d_W(t)+d_U'(t),\qquad d_U(0)=0 .
$$
三角权积分后第二项为 $T^{-1}\int_0^T d_U(t)dt$。真实 Itô 等距与 Markov 性给
$E[f(X_s) M_F(T)]=2D\int_0^s d_F(t)dt$ 对 $0\le s\le T$ 成立。分别沿 s 积分及取 $s=T$ 即得 (3)。修正上界来自 Cauchy 与 $E M_U(T)^2=2DT E\|\partial U\|^2$。

公式仅需端点和三个时间积分。段内样本概括为积分后可以丢弃顺序，必须保留同一连续时间段的分组和求积误差。[主线 R121](https://github.com/starpacker/TIRG/blob/366f2f03a2aacadfe5c42f630a44d5274ddeb5e0/final_20261231/ROUND_121_STATIC_EPR_CALIBRATED/REPORT_ZH.md)的无序共轭场静态档案不提供这种原零外场分段方差。未还原无序数据，未运行新物理积分，未访问确认集。见 [check_power_pair.py](check_power_pair.py) 的有理极化和有限窗符号核验。

