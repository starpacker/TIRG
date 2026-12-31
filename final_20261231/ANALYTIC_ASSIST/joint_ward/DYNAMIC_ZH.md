# 全频及因果时间窗的两类真实响应联合下界

原 M1、三维尖球、真实固定驱动 $a=.18\sqrt3$、零外场。若涨落易感度发散，而主动响应与外场响应的时间内积相对易感度消失，则**超过一半的时间积分灵敏度平方必须来自随状态变化的部分**。在 $\beta=.15625$ 时这个比例至少为 $69.2\%$。这里是两个真实响应的有号内积，未假设两个通道的响应曲线处处同号。

## 1　物理量及定理

$V=R^3,\ D=1/V,\ K=-\Delta,\ \beta=-\tau,\ q=\int X,\ \chi=V{\rm Var}(q)$。空间积分为单位 Haar 平均，$\mu$ 是完整真稳态。按 [R115](https://github.com/starpacker/TIRG/blob/aba10671a8fbf7422c9c4874fd83311060b83908/final_20261231/ROUND_115_TRUE_CLOCK_HIDDEN_FLUX_ENERGY/REPORT_ZH.md) 保留真实相关函数的符号。设
$$
 u_t=\partial_X P_t q,\quad F_t=E_\mu\int u_t,\quad A_t=E_\mu\int|\nabla X|^2 u_t,
 \quad N_t^2=E_\mu\|u_t\|^2 .
$$
$F_t,A_t$ 是对外场与主动参数的实际脉冲响应。时间积分给静态 $R_F,R_a$，而 $\int_0^\infty N_t^2\,dt=\chi/2$。取各段对应的 $B_*$。在重叠处用满足条件的最强一行。

| $\beta$ | $B_*$ | 若两通道时间内积为 $o(\chi)$，状态变化能量比例的下极限至少 |
|---|---:|---:|
| $[0,.234]$ | 2 | 50.14% |
| $[0,.20]$ | 2.4 | 58.43% |
| $[0,.15625]$ | 3.25 | 69.28% |
| $[0,.10]$ | 5.8 | 82.77% |
| $[0,.06]$ | 11 | 90.91% |
| $[0,.04]$ | 17 | 94.11% |
| $[0,.02]$ | 38 | 97.36% |

比例列使用 $\chi\to\infty$。下文常数 $0<W<.17,\ -.39<h<0$ 只依赖 $\beta$，在每个固定质量处不随体积、频率或时间窗改变。定义 $c=.001+B_* W$。对全部充分大盒和任意 $T\ge0$，
$$
 \boxed{\quad
 \int_0^T F_t A_t\,dt
 \ge c\int_0^T F_t^2\,dt-W\int_0^T N_t^2\,dt+h/2 .
 \quad}                                                     \tag{1}
$$
把三个积分同时乘以任意非增非负权（即在积分号内乘权）也成立，最后一项改为 $h/2$ 乘权在零的右极限，要求该值有限。由 (1) 对时间长度混合即可。取 $T\to\infty$，若 $\limsup \int F_t A_t\,dt/\chi\le0$，则
$$
 \liminf\frac{\int_0^\infty E\|u_t-E u_t\|^2dt}{\chi/2}
 \ge 1-\frac{1}{B_*+.001/.17}.                                 \tag{2}
$$
这是因为 $E u_t=F_t e_0$，由空间平移不变性得到。状态变化分量包含零模本身的随机涨落。该结论与[无条件 7.96%](../fixed_bias/CLOCK_GAP_ZH.md)的前提不同。

**全频。** 取单侧变换 $\widehat u(\omega)=\int_0^\infty e^{-i\omega t}u_tdt$，$\widehat A,\widehat F$ 同理。完整稳态双侧功率谱为
$$
 S_q(\omega)=2\Re\int_0^\infty e^{-i\omega t}{\rm Cov}(q(X_0),q(X_t))dt .
$$
对每个实频率有
$$
 \boxed{\quad
 \Re(\overline{\widehat F}\widehat A)
 \ge c|\widehat F|^2-W\,V S_q(\omega)/2+h\Re\widehat F .
 \quad}                                                     \tag{3}
$$
由真实 Poisson 平方恒等式，$V S_q(\omega)/2=E\|\widehat u\|^2$。特别地，$\omega=0$ 时 $V S_q(0)/2=\chi T_q$ 为真实 Green–Kubo 时钟乘易感度。因而若 $|\widehat F|\to\infty$ 且 $\limsup V S_q(\omega)/(2|\widehat F|^2)\le B_*$，则 $\liminf\Re(\widehat A/\widehat F)\ge .001$。允许频率随盒长改变。这项约束包含真实非零频相位，不从零频结果外推。

## 2　带输入及时间导数的精确能量式

用 $\partial$ 表示场坐标梯度，$\nabla$ 仅为空间梯度。下文 $P$ 是保留模投影，$b=-9KX+\beta X-PX^3/18+aP|\nabla X|^2$，$L$ 为真实生成元，$Db$ 为 Jacobian。统一考虑
$$
 \dot u=(L+Db^*)u+\xi(t)e_0,\quad
 F=E\int u,\quad A=E\int |\nabla X|^2u,\quad N^2=E\|u\|^2 .
$$
(1) 取 $\xi=0,u(0)=e_0$。(3) 取 $\xi=e^{i\omega t}, u=e^{i\omega t}\widehat u(\omega)$。也可取有限时间光滑输入的 Duhamel 解。$M=I-K/4,\ M_u=E\langle u,Mu\rangle,\ H=\xi-\dot F$。直接取零模真平均得到
$$
 E\int X^2 u=6(\beta F+H).                                      \tag{4}
$$
固定盒内，脉冲解、任意频率的积分和所需导数可按[固定盒指数衰减](../fixed_test/RESPONSE_WARD_ZH.md)与[张量界](../fixed_bias/TENSOR_ZH.md)处理。更明确地，频域可先在有限时截断变换，代入方程多 $-e^{i\omega(t-T)}u_T$。它在二范数下趋零，相关配对均可取极限，能量下界取下半连续极限。故不需要假设体积一致的混合速度。对 $(i\omega-L)^{-1}(q-Eq)$ 与自身配对取实部即得 (3) 的功率谱恒等式。

取 $A_0=1/24-\delta>0,\ p=\frac34(9-a^2/\delta)>0,\ C=1/8$。令 $T_X=Xu,\ Z_u=u\nabla X,\ P_u=D E\|\partial u\|_{M,{\rm HS}}^2$，最后的度量作用在空间输出端。用真稳态平方恒等式配对 $M u$，得
$$
 P_u+A_0 E\|Z_u\|^2+C E\|P T_X\|^2+p E\|\nabla u\|^2
 \le \beta N^2+\Re(\bar F\xi)-\dot M_u/2 .                       \tag{5}
$$
确实，三次势给
$$
 \tfrac1{24}\{4\|T_X\|^2-\|\nabla T_X\|^2+\|Z_u\|^2\}.
$$
乘积带宽至多 2，所以前两项的差至少为 $3\|P T_X\|^2$。主动项以 $\delta\|Z_u\|^2+(a^2/\delta)\|\nabla M u\|^2$ 支付，再用 $M^2\le M,\ M\ge3I/4$。此处保留了乘积在原球内的部分。

取实参数 $0<f,\theta<1,\ 0<y<1/2$。令 $z=E\int X^2,\ G=E\int|\nabla X|^2,\ d=E\int X^4-z^2$。将 (5) 的 $P T_X$ 换成 $P(T_X-fF X)$，右端加
$$
 C[(f^2z-12f\beta)|F|^2-12f\Re(\bar F H)] .
$$
再将梯度项换成 $\frac{p}{1-2y}E\|(K-y)(u-F e_0)\|^2$，右端加 $b_y(N^2-|F|^2),\ b_y=p y^2/(1-2y)$。这是由于 $K^2\le K$。记换完后的左端为 $\mathcal E$。

## 3　两种空间分部共用原场的同一个得分

令 $U,g,J_2,J_4$ 采用[误差证书](RESIDUAL_ZH.md)，再记
$J_6=D\sum_i k_i^3 d_i^2,\ W_X=X-U$。有 $E[U_i B]=D d_i E[\partial_i B]$。实际主动项既可保留 $|\nabla X|^2$，也可写为 $X KX-K(X^2)/2$。以 $1-\theta,\theta$ 混合后分解得
$$
\begin{aligned}
 A={}&[(1-\theta f)g+\theta fG+\theta y(z-6\beta)/2]F-3\theta yH\\
 &+(1-\theta) E\int \nabla W_X\cdot Z_u
 +\theta E\int K W_X\, P(T_X-fF X)\\
 &-\tfrac{\theta}2 E\int (X^2-z)(K-y)(u-F e_0)
 +D\sum_i d_i E\int B_i\partial_i u,\\
 B_i={}&(1-\theta)\nabla X\cdot\nabla e_i+\theta k_i X e_i .
\end{aligned}                                                \tag{6}
$$
$fF X$ 的移动使用 $E\int KW_X X=G-g$。含 $y$ 项使用 (4)，包括时间导数。光滑截断后移除截断即可对实际得分作分部，固定盒的多项式矩与响应导数二矩足够。

最后一项的平方至多为 $P_u(c_G G+c_z z)$，其中
$$
 c_G=\frac{4(1-\theta)^2J_2+(1-6\theta+8\theta^2)_+ J_4}{9},
 \qquad c_z=\theta^2(J_4+J_6/3).
$$
关键是保留导数交叉项。由保留球上的 $(1-k/4)^{-1}\le1+k/3$，只需上界 $D\sum_i d_i^2 E(\|B_i\|^2+\|\nabla B_i\|^2/3)$。第一项为 $(1-\theta)^2 J_2 G/3+\theta^2 J_4 z$。第二项在除以 3 前为
$$
 \tfrac{(1-\theta)^2}{3}
 (J_2 E\|KX\|^2+J_4G)+\theta^2(J_4G+J_6z)
 -\tfrac43\theta(1-\theta)J_4G .
$$
按等波数实基求和，用 $\sum e_i\nabla e_i=0$ 与二阶方向矩为迹的三分之一。混合项来自 $\nabla^2 X\,\nabla e_i$ 同 $X\nabla e_i$、$\nabla^2 e_i\,\nabla X$ 同 $e_i\nabla X$ 两对，分别用 $\int X\Delta X=-\int|\nabla X|^2$ 及 $\sum e_i\nabla^2 e_i=-\sum\nabla e_i\otimes\nabla e_i$。最后用 $E\|KX\|^2\le G$。

因此 (6) 四项余量的和的模平方至多为 $\mathcal E\,\mathcal L$，其中
$$
 \mathcal L=\left(\frac{(1-\theta)^2}{A_0}+\frac{\theta^2}C\right)
 E\|\nabla W_X\|^2+\frac{\theta^2(1-2y)}{4p}d+c_G G+c_z z.
$$
该步是四项联合 Cauchy，不要求它们统计独立。

## 4　非负端点和静态算术

对 $|F|\sqrt{\mathcal E\mathcal L}$ 用 $\ell\mathcal E/2+\mathcal L|F|^2/(2\ell)$。写
$$
 W=\ell(\beta+b_y)/2,\qquad h=6\ell C f-3\theta y-\ell/2,\qquad
 \mathcal D_u=\ell(M_u-|F|^2)/4-h |F|^2/2 .
$$
代入 $\mathcal E$ 的右端，得
$$
 \Re(\bar F A)\ge c_0 |F|^2-W N^2+h\Re(\bar F\xi)+\dot{\mathcal D}_u,
$$
$$
 c_0=(1-\theta f)g+\theta fG+\theta y(z-6\beta)/2
       +\ell(12Cf\beta+b_y-C f^2 z)/2-\mathcal L/(2\ell).         \tag{7}
$$
时间导数来自 $\ell\dot M_u/4-(6\ell Cf-3\theta y)\Re(\bar F\dot F)$。因 $M_u\ge|F|^2$ 且 $h<0$，$\mathcal D_u\ge0$。脉冲情形初值恰为 $-h/2$，谐波情形 $\mathcal D_u$ 为常数。由此只需核验 $c_0\ge .001+B_*W$。

按误差证书第 3 节，在极限中 $E\|\nabla W_X\|^2\le h_X,\ G=e_0'+e_1' z+e_2'(z^2+d)+\alpha h_X$，这里 $e_i'$ 为该文的三个标量系数，不是基函数。令
$$
 q_*=2\ell\theta f-c_G,\quad
 u_*=(1-\theta)^2/A_0+\theta^2/C-q_*\alpha,\quad
 v_*=\theta^2(1-2y)/(4p)-q_*e_2'.
$$
脚本逐行核验 $u_*,v_*>0$。将证书式 (3) 用于 $\delta_{\rm res}=v_*/u_*$，正好支付 (7) 中的 $u_*h_X+v_*d$。余下关于 $z$ 的下界为严格凸二次式，在全实轴取最小值。$J_6$ 用同一壳的九次原函数。固定选权行，$\alpha,e_2',u_*,v_*$ 及证书乘数均不随 $\beta$ 改变；对端点外包作线性内插后，固定 $z\ge0$ 时下界对 $\beta$ 凹。具体地，证书 (3) 用到的正部乘以 $.75+z/3\ge0$ 后以负号进入 (7)。因此整段只需核验两端。脚本逐段留严格余量，返回大而有限的盒子时，仅需静态矩的极限，无须响应或频率一致有界。

复核依次执行 python3 -B joint_ward/check_residual.py 与 python3 -B joint_ward/check_dynamic.py。上述结论同时允许真实时钟比更大、响应符号随时滞或频率改变。没有证明两种响应必然同号、$R_F/\chi$ 不退化或临界点存在与否。没有新增物理积分或访问确认集。
