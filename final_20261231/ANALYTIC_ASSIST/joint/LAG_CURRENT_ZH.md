# 指数半值时间上的真实电流时钟与两条反馈

固定原 M1、尖球和零外场，$\beta=-\tau\in[0,.234]$。记 $q=\int X,\ f=q-Eq,\ \chi=VE f^2,\ R=(\lambda-L)^{-1},\ \lambda>0$。沿用[真实预测检验](../joint_ward/FORECAST_ZH.md)的记号，令
$$
 x=\lambda\chi,\quad d=1-\lambda E[f Rf]/E f^2,\quad
 r=E[\partial_0 R f]/\chi,\quad c_j=E[j_0 R f]/E f^2=d-r,\quad
 J=V E[j_0 R j_0].
$$
$c_j$ 是真实条件电流记忆的有号平均，J 则是该折扣下的电流自相关积分。J 不必小于 1。[零频角度界](ANGLE_CLOCK_ZH.md)中的 J 只对应 $\lambda=0$。

**每个固定盒、每个正折扣的精确结论**为
$$
 \boxed{\quad
 J\ge x c_j^2+(J-xc_j)^2,\qquad
 xr^2\le d(1-d).
 \quad}                                                        \tag{1}
$$
两式均无时间反演对称假设。特别地
$$
 \frac{J-\sqrt{J(1+x-J)/x}}{1+x}
 \ \le\ c_j\ \le\
 \frac{J+\sqrt{J(1+x-J)/x}}{1+x},\qquad 0\le J\le1+x.           \tag{2}
$$
这给出用真实自相关检验条件流符号及大小的办法，无需假定其非正。

取 $\lambda=1/T_E$ 为[指数半值时间](../joint_ward/FORECAST_ZH.md)，即 $d=1/2$。若 $\chi\to\infty$，$\limsup T_E/\chi\le1/x_0$ 且主动响应 $E\langle P|\nabla X|^2,\partial R f\rangle=o(\chi)$，则有如下**必要的有号电流时钟下界**。各数字向下舍入。

| $x_0$ | $\beta=.234$ 的 $\liminf J$ | $\beta=.15625$ 的 $\liminf J$ |
|---:|---:|---:|
| 1/2 | .01549 | .04027 |
| 1 | .09160 | .14143 |
| 2 | .32270 | .40685 |
| 4 | .91888 | 1.04956 |
| 10 | 3.08469 | 3.30388 |

若 $\limsup J$ 低于相应门槛，且时间条件成立，则同一指数窗的主动响应除以 $\chi$ 的下极限严格为正。另一个不需要任何主动响应假设的结论是
$$
 T_E/\chi\to0\quad\Longrightarrow\quad
 c_j\to1/2,\quad J/x\to1/2,\quad
 E\langle P|\nabla X|^2,\partial R f\rangle/\chi\to0 .           \tag{3}
$$
这个快时间情形不能将低频强电流忽略掉。这里并未证明真实原盒满足快时间条件。

## 1. 反向解给出精确缺额

只在证明中取 $z=R^\dagger j_0$。真实能量恒等式及 $E[f j_0]=0$ 给
$$
 J=V\lambda E z^2+E\|\partial z\|^2,\qquad
 E[fz]=c_j E f^2,\qquad
 E\partial_0 z=J-xc_j.
$$
最后一式由 $E[z(\lambda-L)f]=0$、$L f=b_0=j_0+D\partial_0\log\mu$ 与分部得到。故 (1) 首式左减右严格等于
$$
 V\lambda E(z-c_j f)^2+E\|\partial z-(J-xc_j)e_0\|^2 .
$$
第二式由 $E\|\partial Rf\|^2/\chi^2\le d(1-d)/x$ 得到。将第一式视作 $c_j$ 的二次不等式即得 (2)。若要只用实际路径定义 J，$j_0(X_0)$ 是给定完整 $X_0$ 的 $(q_h-q_{-h})/(2h)$ 在 $h\downarrow0$ 下的条件平均极限。两侧转移的导数为 $Lq$ 与 $L^\dagger q$。须先分别取条件平均再相乘，不能直接把同一路径的两个短增量相乘。实际得分与逆漂移存在性见[真实电流时钟](../joint_flux/DYNAMIC_CURRENT_ZH.md)。

## 2. 将两式与主动反馈联立

在 $x\ge x_0-o(1)$ 的子列，$r$ 和 $\|\partial R f\|_{L^2}/\chi$ 均有界。按[有号代价](../joint_flow/CENTERED_ZH.md)第 6 节的源项拆分，用实折扣解的 $H=1-\lambda E\partial_0 R f$ 及 $Q=E\partial_0 R f-\lambda E\|\partial R f\|_M^2$，可得
$$
 r A_\lambda/\chi
 \ge c r^2-\omega\, d(1-d)/x+h r/\chi .
$$
这里 $A_\lambda=E\langle P|\nabla X|^2,\partial R f\rangle$，其余额外项为 $\lambda$ 乘非负二次型，$c/\omega>B$，两点 B 取 4.16 或 8.36。若 $A_\lambda=o(\chi)$，在半值处必有
$$
 c_j\ge C-o(1),\qquad C=\tfrac12-1/(2\sqrt{B x_0})>0 .
$$
按 (1)，J 不小于
$$
 L(x,c_j)=\tfrac12\left[1+2xc_j-\sqrt{1+4xc_j(1-c_j)}\right].
$$
在 $c_j>0$ 和实根范围内，此下根对 $c_j$ 与 x 均递增，可直接求导，根号为零时用连续性。故表内下界为 $L(x_0,C)$ 的向下舍入。若 J 有严格上界低于表中值，则 $c_j<C-\epsilon$，从而 r 充分大，原有号式给正结论。若 $x\to\infty$，(1) 给 $r\to0$，(2) 给 $c_j-J/(1+x)\to0$。主动响应除以 $\chi$ 用 $\|\partial R f\|_{L^2}/\chi\le1/(2\sqrt x)$ 和 $\|P|\nabla X|^2\|_{L^2}=O(1)$ 即得 (3)。

[check_lag_current.py](check_lag_current.py) 复核全部表值及有旋转的二维过程。指数窗与无折扣静态量的消磁是两个不同条件。未访问确认集或新增积分。

