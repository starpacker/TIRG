# 固定深负质量的全频加强及真实未来预测检验

**主动响应若退到次阶，未来零模的不可预测部分就必须足够大，或者真实隐电流必须留下有号贡献。** 对一个由实际两时刻协方差唯一确定的指数时间窗，若其时间尺度至多为 $\chi$ 且对应主动响应为 $o(\chi)$，则 $\beta=.234$ 时隐电流至少贡献 $.214\chi$，$\beta=.15625$ 时至少贡献 $.289\chi$。时间窗的选择不需要施加外场，也不需要协方差单调。

原 M1、零外场、$a=.18\sqrt3$、物理尖球。取 $f_0=q-Eq,\ s_q^2=E f_0^2,\ D=1/V,\ \chi=V s_q^2$。先在每个有限盒用真实稳态和真实原半群，再沿任意大盒序列取极限。第 1 节将[混合梯度证书](../joint_flow/MIXED_ZH.md)推广到时间输入。第 2–4 节给出实际测量所需的预测量。

## 1　一个适用于任意梯度输入的二次型

记 $M=I-K/4,\ B=Db$ 为真实漂移 Jacobian，$\mathcal A=L+B^*$。对任意实梯度场 $v$ 定义
$$
 F=E\int v,\quad A=E\int|\nabla X|^2 v,\quad N^2=E\|v\|^2,\quad
 Q(v)=-E\langle Mv,\mathcal A v\rangle,\qquad
 H(v)=-E\int\mathcal A v=\tfrac16 E\int X^2 v-\beta F .
$$
这里先用有充分矩的光滑测试即可，也可将 $Q$ 的生成元部分用稳态平方恒等式写成 $D E\|\partial v\|_{M,{\rm HS}}^2$。混合梯度证书式 (8) 的 $\ell,\omega,h$ 以 $\ell,W,h$ 表示。存在定值 $c$ 满足下表，每行均有 $W>0,\ h<0$。

| 固定 $\beta$ | $c/W$ 严格下界 $\mathfrak B$ | $W$ 上界 | $h$ 下界 |
|---|---:|---:|---:|
| .234 | 3.06 | .084582 | −.211087 |
| .15625 | 5.65 | .041235 | −.158307 |

对所有充分大盒有
$$
 AF\ge c F^2-WN^2+(h+\ell/2) F H(v)-(\ell/2)Q(v).             \tag{1}
$$
这是对完整二次型的断言。为说明适用范围，取 $F\ne0$ 将 [混合证明](../joint_flow/MIXED_ZH.md) 中的 $v$ 换成此处的 $v/F$。该文仅两步用到静态方程。

1. 真实常平移关系改为 $E\int X^2v/F=6\beta+6H(v)/F$。因此该文式 (3) 的源项是 $-3\eta\theta H(v)/F$。
2. 该文式 (2) 先配方再平移，源项从 $(1-12Cf)/R_F$ 换为 $Q(v)/F^2-12CfH(v)/F$，其中 $C=1/8$，此处公式内的 $f$ 指该文的常数平移参数。

其余矩和对偶代价均保持不变。乘以 $F^2$ 后两项合成 (1)，因为 $h+\ell/2=6\ell Cf-3\eta\theta$。对 $F=0$ 时先加任意小的常量方向再取极限。$c$ 可取为该文 $B_* W$ 加介于目标附加量 $(\mathfrak B-B_*)W$ 与其严格证得的 $c_*$ 之间的常数，故无须由表中舍入的 $.005$ 推出更大的比率。原 [check_mixed.py](../joint_flow/check_mixed.py) 单独检查了这项严格余量。对于复值 v，实虚两部分相加即可，乘积取共轭实部。

由 (1)，对任意 $\dot v=\mathcal A v+\zeta(t)$ 立即得到
$$
 \Re(\bar F A)\ge c|F|^2-WN^2+
 (h+\ell/2)\Re\left(\bar F E\int\zeta\right)
 -\tfrac\ell2\Re E\langle Mv,\zeta\rangle+\dot{\mathcal D}_v,\qquad
 \mathcal D_v=\tfrac\ell4(E\langle v,Mv\rangle-|F|^2)-\tfrac h2|F|^2\ge0.  \tag{2}
$$
这也适用于依赖状态的输入，例如 $\zeta=\partial g(X)$ 的有限时间积分。若 $\zeta=\xi(t)e_0$，两项源合为 $h\Re(\bar F\xi)$。因此 [DYNAMIC_ZH](DYNAMIC_ZH.md) 式 (1)、(3) 和 [CROSSING_ZH](CROSSING_ZH.md) 式 (5)、(8) 在两个固定点均可用本表的 $c,W,h$。具体地，脉冲初值 $\mathcal D_{e_0}=-h/2$，谐波解的 $\mathcal D$ 为常数，阶跃解有 $\dot{\mathcal D}=o(\chi^2)$ 在 $T=O(\chi),\chi\to\infty$ 下成立。有限时间截断及固定盒极限按上述两文处理。于是有如下加强值。

| $\beta$ | 脉冲响应时间内积为 $o(\chi)$ 时状态变化能量比例至少 | 首次半衰且阶跃主动响应为 $o(\chi)$，$\limsup T/\chi\le1$ 时 $\liminf E J_T/s_q^2$ 至少 | 同一半衰及消磁下若 $\limsup E J_T/s_q^2\le0$，则 $\liminf T/\chi$ 至少 |
|---|---:|---:|---:|
| .234 | 67.32% | .149 | 2.04 |
| .15625 | 82.30% | .242 | 3.766 |

全部使用 $\chi\to\infty$。三列依次由 $1-1/\mathfrak B,\ \tfrac12-\sqrt{3/(8\mathfrak B)},\ 2\mathfrak B/3$ 得出。

## 2　正实折扣与实际零模的预测误差

取 $\lambda>0$，
$$
 \psi_\lambda=(\lambda-L)^{-1} f_0,\quad v=\partial\psi_\lambda,\quad
 F_\lambda=E\int v,\quad A_\lambda=E\int|\nabla X|^2 v,\quad
 J_\lambda(q)=E[j_0\psi_\lambda\mid q].
$$
设 $\rho(t)=E[f_0(X_t)f_0(X_0)]/s_q^2$。用真实未来而非单变量代理，定义
$$
 Y_\lambda=\lambda\int_0^\infty e^{-\lambda t} f_0(X_t)\,dt,\quad
 d_\lambda=1-\lambda\int_0^\infty e^{-\lambda t}\rho(t)dt,\qquad
 e_\lambda=\frac{E\operatorname{Var}(Y_\lambda\mid X_0)}{s_q^2}.
$$
有限时通量取指数时间混合即得
$$
 F_\lambda/\chi=d_\lambda-E J_\lambda/s_q^2.                   \tag{3}
$$
事实上 $\psi_\lambda=\int_0^\infty\lambda e^{-\lambda T}\psi_T\,dT$，因而正载荷也按同样权重混合。这个混合只用于有号的一阶量。

原稳态协方差和完整 Markov 性给
$$
 \frac{\operatorname{Var}Y_\lambda}{s_q^2}=1-d_\lambda,\quad
 E[Y_\lambda\mid X_0]=\lambda\psi_\lambda(X_0),\quad
 E[f_0(X_0)Y_\lambda]=s_q^2(1-d_\lambda).
$$
第一式将时间双积分按时差拆成两半。由 $\lambda E\psi_\lambda^2+D E\|v\|^2=E[f_0\psi_\lambda]$，
$$
 \boxed{\qquad e_\lambda=\lambda N^2/\chi
     \ \le\ d_\lambda(1-d_\lambda).\qquad}                    \tag{4}
$$
最后的不等式只用 $f_0(X_0)$ 线性预测 $Y_\lambda$。若有更多过去的标量数据，任意以 $\{q_t:t\le0\}$ 为输入的平方可积预测器 $\widehat Y$ 都给
$$
 e_\lambda\le E(Y_\lambda-\widehat Y)^2/s_q^2.
$$
因为给定完整 $X_0$，过去和未来条件独立。特别地，取 $t_i\ge0$，定义 $G_{ij}=\rho(|t_i-t_j|),\ b_i=\lambda\int_0^\infty e^{-\lambda t}\rho(t_i+t)\,dt$。用任意有限个过去时刻作最佳线性预测，得到
$$
 e_\lambda\le 1-d_\lambda-b^T G^+ b .                            \tag{5}
$$
$G^+$ 是 Moore–Penrose 逆，$b$ 正交于 $G$ 的核，因为零方差线性组合与任何中心化量的协方差都为零。包含 $t_i=0$ 即不会弱于 (4)。只需双时刻真实零模协方差，无需得分、噪声标签或额外施力试验。

末端噪声的解释也可以直接核对。令
$Z_\lambda=\sqrt{2\lambda}\int_0^\infty e^{-\lambda t}dW_{t,0}$，它有单位方差。真实 Itô 公式给
$$
 Y_\lambda-\lambda\psi_\lambda(X_0)=
 \lambda\sqrt{2D}\int_0^\infty e^{-\lambda t}
          v(X_t)\cdot dW_t,\qquad
 E[Y_\lambda Z_\lambda]=\sqrt{D\lambda}\, F_\lambda .
$$
因此 $F_\lambda^2/N^2$ 是使用匹配折扣零模白噪声预测真实未来创新的相关系数平方，不能用 $1-d_\lambda$ 代替它。

## 3　指数时间的联合有号区间

令 $x=\lambda\chi$。在 (1) 代入 $\mathcal A v=\lambda v-e_0$，
$$
 F_\lambda A_\lambda
 \ge cF_\lambda^2-WN^2+h F_\lambda+2\lambda\mathcal D_v
 \ \ge\ c F_\lambda^2-W\chi e_\lambda/\lambda+h F_\lambda .     \tag{6}
$$
这也直接连接 [R116](https://github.com/starpacker/TIRG/blob/200ac43962dae65b4bf9b95ed1f93533788ba455/final_20261231/ROUND_116_JOINT_SCHUR_MULTIPLE_WARDS/REPORT_ZH.md) 的真实静态反馈。零折扣在固定盒恢复原静态量，(4)–(5) 含 $\lambda$ 的比值不能未经极限直接设为零。

令 $\chi\to\infty$，$A_\lambda=o(\chi)$。先考虑 $1/x=O(1)$，由 (4) 及 $|F_\lambda|\le N$ 知 $F_\lambda/\chi$ 有界。由 (3)、(6) 有
$$
 \boxed{\qquad
 \left|d_\lambda-E J_\lambda/s_q^2\right|^2
 \le \frac{e_\lambda}{\mathfrak B x}+o(1)
 \le\frac{1-d_\lambda-b^T G^+ b}{\mathfrak B x}+o(1).
 \qquad}                                                     \tag{7}
$$
因此预测越准确，消磁要求的隐电流越接近完整的 $d_\lambda$。若 $E J_\lambda/s_q^2\le o(1)$ 且 $d_\lambda$ 有正下界，(4) 还给出
$$
 1/x\ \ge\ \mathfrak B\,d_\lambda/(1-d_\lambda)-o(1)
$$
在 $1/x$ 有界的子列上成立，此时 (7) 自动使 $1-d_\lambda$ 有正下界。若只知道 $|F_\lambda|\to\infty,\ A_\lambda/F_\lambda\to0$，(6) 也已强制 $\limsup F_\lambda^2/N^2\le1/\mathfrak B$，不需要 $1/x$ 有界。

## 4　由真实谱唯一决定的半值时间

按归一化平稳协方差的谱测度 $\nu$，有
$$
 d_\lambda=\int \frac{\omega^2}{\lambda^2+\omega^2}\,\nu(d\omega).
$$
固定盒的指数混合保证 $\nu(\{0\})=0$，因此 $d_\lambda$ 随 $\lambda$ 从零到无穷严格连续地从 1 降到 0。唯一取 $d_{\lambda_*}=1/2$，定义 $T_E=1/\lambda_*$。它与第一次 $\rho(t)=1/2$ 的时刻、静态有号积分时钟是不同的量。由 (7) 得下列结果。

| $\beta$ | 若 $\limsup T_E/\chi\le1$，则 $\liminf E J_{\lambda_*}/s_q^2$ 至少 | 若 $\limsup E J_{\lambda_*}/s_q^2\le0$，则 $\liminf T_E/\chi$ 至少 |
|---|---:|---:|
| .234 | .214 | 3.06 |
| .15625 | .289 | 5.65 |

两列均假设 $A_{\lambda_*}=o(\chi)$、$\chi\to\infty$。下界分别是 $\tfrac12-1/(2\sqrt{\mathfrak B})$ 和 $\mathfrak B$。第二列沿 $T_E/\chi$ 有界子列推得，下极限无穷时自动成立。若过去多个时刻的预测进一步降低 (5)，表中相应条件还会收紧。反过来，当 $\limsup E J_{\lambda_*}/s_q^2\le0$ 且 $\limsup T_E/\chi<\mathfrak B$ 时，(6) 直接给 $\liminf A_{\lambda_*}/\chi>0$，不需要先假设它趋零。

对整个质量窗也可采用 [DYNAMIC_ZH](DYNAMIC_ZH.md) 已核验的常数，在 (2) 取 $\zeta=\xi e_0$，在第 2–4 节以 $\mathfrak B=B_*+1/170$ 替换即可。核验顺序为 check_residual.py、check_dynamic.py、相邻 joint_flow 目录 check_mixed.py 和本目录 [check_forecast.py](check_forecast.py)。后者只查源分离、端点和表内数值。没有新增物理积分或访问确认集。不同滤波器的消磁条件并不等价，表内的有限时滞结论不能直接改成静态结论。
