# 可移动薄壳、真实得分和跨历史均值

补足 [协作者的可移动薄壳条件](../../TIRG_Phase03_BOUNTIES_20261229/integration/B06_MOVABLE_SHELL_THERMAL_VARIANCE.md)，并把热项、主动项、真实得分修正三者在同一壳上处理。以下是在原零场固定驱动单臂的真稳态上选数学条件信息。不改原掩码或物理截止，不增加观测。

## 1　统一的适用范围

用 [增长壳文](shell.md) 的物理归一、质量窗 $-1\le\tau\le C$ 以及 $V=R^3$。把外壳替换为
$$
 P\ \text{支撑在}\ r-w\le |k|\le r,\qquad
 (1-1/25000)R\le r-w,\quad r\le R,\quad
 1\le w\le R^{1/4}\log^{-6}(eR).
$$
允许取其中任意对称子集。记 $\mathcal L_P$ 为全部截至当前时刻的互补场真实连续历史。下文条件均值写成 $\pi_P$，同一时刻的 $q$ 总在 $\mathcal L_P$ 中。增长壳定理 (2)、(12) 的常数可**统一**取用。理由如下。

1. [原雅可比收缩](../../fn_field_B10_explicit_shell_scope/REPORT_ZH.md) 对整个固定比例环带上的向量同时成立，故对任意这样的子空间也成立。保留耗散时可用 $\kappa=.05$，实际 $P$ 若有更强的一致收缩也可在终端二范估计中使用。无需把内部小球当成动力学的截止。
2. 按各自球半径 $r$ 计数，秩仍至多 $C R^2 w$。同卦限两频之和的模至少 $\sqrt2(r-w)$，故增长壳 (3) 的交体积和四范界不变。空间采样网覆盖的是总球，外侧未隐藏的模已经进入互补历史。Parseval 的噪声迹只用隐藏秩。
3. 漂移截帽、四次势、换测度及网格使用全场维数。其余壳依赖只经过上述秩、四范和收缩。增长壳 (4) 仍用同一互补路径预测，(5)–(11) 的双线性变差和三线性变差继续由 $B d_*$ 控制。故同样得到 (12) 与超多项式小的单边坏集。至多多项式多个指定壳还可以并界。没有取随机方向或连续半径的无条件上确界。

## 2　保留局部梯度的条件方差

设 $Y$ 为末态实标量，值、梯度和 Hessian 在全场上以 $R$ 和全场二范的固定多项式为上界，具有连续二阶导。还允许有限个这样的量取有界线性组合。则
$$
 V E\operatorname{Var}(Y\mid\mathcal L_P)
 \le\frac{1+O(1/\log R)}{\kappa} E\|P\nabla Y\|^2+O(R^{-\infty}).       \tag{1}
$$
这里保留了真梯度的期望平方。公式并不对任意依赖 $R$ 的可测谱投影函数声称全局 Poincaré 常数。

**证明。** 先用全场二范的光滑截断，半径 $R$ 内不变，$2R$ 外为零，令截断后的值、梯度、Hessian 全局上端为 $K\le C R^m$，可令 $K\ge1$。真律下恢复截断由径向尾支付。沿增长壳文的网格使用辅助律 $\mathbb Q$，取
$$
 f=1+\theta(Y-\pi_P^{\mathbb Q}Y),\qquad
 \theta=R^{-m-4},\quad
 M=E_{\mathbb Q}\|P\nabla Y\|^2 .
$$
因此 $f=1+O(R^{-4})$ 且给定低历史的归一常数为 1。按 [D-B02 第二轮 §7、§9](https://github.com/starpacker/TIRG/blob/6352a3cbe4609d9a0279da88e6df473e10a11847/reports/TIRG_BOUNTY_D-B02_worker/ROUND2_ZH.md) 的同步辅助扩散，让两轨道 $y,z$ 的边际分别为 $f\,d\mathbb Q,d\mathbb Q$，初高态分别按各自后验抽取。令 $X$ 是两个壳端点差的二次矩在辅助时间长平均的任一极限点。写 $\gamma=2\kappa(1-C/\log(eR))$，$q_{\rm noise}=2/V$。由增长壳 (12) 与该文 (21) 的等式行，
$$
 \gamma X\le q_{\rm noise}\theta
 (1+O(R^{-4}))\sqrt{XM}+O(R^{-\infty}).
$$
因为在倾斜边际下 $\|\nabla\log f\|^2$ 的期望为 $\theta^2 E_{\mathbb Q}[\|P\nabla Y\|^2/f]$。这里仅在终端隐藏坐标求导。坏集仍由边际估计吸收。故 $\sqrt X\le(q_{\rm noise}/\gamma)\theta(1+O(R^{-4}))\sqrt M+O(R^{-\infty})$。

另一侧以未倾斜的 $z$ 为展开点，对相同互补场用 Taylor 公式，
$$
 \theta E_{\mathbb Q}\operatorname{Var}_{\mathbb Q}(Y\mid\mathcal L_P)
 = E_*[Y(y)-Y(z)]
 \le\sqrt{MX}+K X/2 .
$$
不需要轨道之间的整段都在好集，因为展开的是截断测试。代入上界再除以 $\theta$，二次余项相对至多 $O(K\theta/V)$，可忽略的误差仍超多项式小。用辅助中心作真条件均值的比较，停下的似然及其逆除超多项式小的例外外在 $1\pm O(1/R)$ 内。截断值、梯度均有多项式上端，所以辅助方差估计和 $M$ 都可换回真律，得到 (1)。

## 3　为什么可用在实际负得分上

令 $N=\#B_R=O(R^3)$，$\rho$ 为全场光滑严格正稳态密度，$\phi=\log\rho$。对任意中心 $x$，以下多项式指 $R,1+\|x\|$ 的固定多项式。漂移 $b$ 在半径 5 的球内连同任意固定阶导有多项式界，由带限和有限维多项式直接得到。稳态方程为
$$
 \Delta\phi=V\operatorname{div} b+V b\cdot\nabla\phi-|\nabla\phi|^2 .
$$
此处是场坐标 Laplacian。置 $p=|\nabla\phi|^2$。Bochner 求导和 $\|\nabla^2\phi\|_{\rm HS}^2\ge(\Delta\phi)^2/N$ 给
$$
 [\Delta+(2\nabla\phi-Vb)\cdot\nabla]p
 \ge p^2/N-C_x(1+p)
$$
其中 $C_x$ 为多项式上端。对右端平方使用 $(p-v)^2\ge p^2/2-v^2$，$v=V\operatorname{div}b+V b\cdot\nabla\phi$。其余两项来自 $2V\nabla\phi\cdot\nabla\operatorname{div} b$ 和 $2V(\nabla\phi)^*b'\nabla\phi$。在以 $x$ 为中心的单位球内取 $\chi(y)=(1-\|y-x\|^2)^2$。$\chi p$ 若有非零最大值 $M$，在该点 $\nabla p=-p\nabla\chi/\chi$。用 $|\nabla\chi|\le4\sqrt\chi, |\Delta\chi|\le C(N+1)$，将乘积最大值不等式再乘 $\chi$，得到
$$
 M^2/N\le C_x'(1+M+M^{3/2}).
$$
故 $|\nabla\phi(x)|$ 至多多项式大。所有球心均可用，单位邻域内界亦同。

若光滑 $u$ 在闭单位球满足 $\Delta u=A\cdot\nabla u+B$，$u,A,B$ 上确界均至多 $K$，则中心梯度有 $N,K$ 的多项式界。事实上在任意内部半径 $r$ 小球中心 $y$，
$$
 |\nabla u(y)|\le N\|u\|_\infty/r+2r\|\Delta u\|_\infty ,
$$
右侧范数只在小球上取。第一项由球 Poisson 核中心导数，第二项由 Green 核在中心的导数绝对值积分得到，径向主核和镜像项分别至多 $r$。记 $d(y)$ 为到单位球边界距离，$M_1=\sup d|\nabla u|$，取 $r=d/(16(1+K))$，小球中 $|\nabla u|\le2M_1/d$。乘上 $d$ 后梯度项至多 $M_1/4$，可吸收。对 $\phi$ 的任一一阶偏导应用此估计，$A=Vb-2\nabla\phi$，再对二阶偏导应用，新增项只含已经估计的低阶导数。求全范数最多多乘 $N$ 的固定次幂。由此真实 $f_q=-\partial_q\phi$ 的值、梯度及 Hessian 满足 (1) 的正则性，不需要统一密度下界或全局混合率。

更重要的是，[方向 Fisher 梯度恒等式](https://github.com/starpacker/TIRG/blob/082b81ba566886b5daee9e1b5816a83697e78449/reports/TIRG_BOUNTY_D-B06_worker/round3/xi/FEEDBACK_ZH.md) 另给
$$
 E\|\nabla(f_q/V)\|^2\le E\|\partial_q b\|^2\le\Lambda^2+Y_{\rm field}/36=O(1),
 \qquad Y_{\rm field}=E\int(\psi^2-E\|\psi\|^2)^2 .
$$
上一段的粗多项式只用于去截断和小倾斜，这里才给出实际阶数。

## 4　一次选择，同时控制热项、主动项和相对得分

使用 [条件 Poisson 文](poisson.md) 的记号，$J=q\int\eta^2/6+\int\eta^3/18$ 为热项，$G=\int|D\eta|^2$，$F=a_g(G-EG)-J+q E\int\eta^2/6$，$R_q=f_q/V-U_q$。对 $J,G,F,f_q/V,R_q$ 五项，均有 $E\|\nabla Y\|^2=O(1)$。前三项和 $U_q$ 由四次势、径向矩及 $\|D\|_{\rm op}\le1$，最后的得分用上一节。

在第 1 节的环带内取 $N_s\asymp R/w$ 个互不重叠的宽 $w$ 壳，端点只交给一方。对每一 $Y$，由 (1) 和正交性
$$
 \sum_{j=1}^{N_s} V E\operatorname{Var}(Y\mid\mathcal L_{P_j})\le C .
$$
故至少一半的壳同时满足五个量的上端 $C'/N_s$，将五项先加总再作 Markov。任选其中一条确定壳，记 $\pi$ 为其条件期望。则
$$
 \begin{split}
 V E\operatorname{Var}(J-a_g G/2\mid\mathcal L_P)&=O(w/R),\\
 V E|\operatorname{Cov}(F,R_q\mid\mathcal L_P)|
 + E|\operatorname{Cov}(F,h\mid\mathcal L_P)|&=O(w/R).
 \end{split}                                                       \tag{2}
$$
其中 $h=f_q-f_m$，后式因 $q$ 在历史内可知而直接对 $f_q/V$ 作条件 Cauchy。由此**包括真实相对得分修正**的整个有号反馈有
$$
 \Lambda-I_m/V
 =-E[(\pi F-E[F\mid q])\,\pi h]+O(w/R).
$$
若 $\tau\ge-.25,\ I_m=o(V)$，那么该跨历史均值配对取负后的下极限大于 $.076$，且 $V E\operatorname{Var}(\pi F\mid q)$ 的下极限大于 $.0190$。两项下端都来自 [恢复力检验](recovery.md)。这里在可移动壳上不再要求另证该文的 $B_P H_P=o(1)$。不要求 $VS$ 发散，只在使用该形状推论时需要边缘得分前提。

对指定的原最外壳，仍有 (1) 因而
$$
 |E\operatorname{Cov}(F,h\mid\mathcal L_P)|
 \le\frac{1+O(1/\log R)}{\kappa}
 \sqrt{ E\|P\nabla F\|^2\,E\|P\nabla(f_q/V)\|^2 }+O(R^{-\infty}) .
$$
这是同一固定壳上两个真实方向能量的检验。它没有把移动壳的平均界移给几何边界，也没有把各条壳上不同的历史条件方差视为可相加的正交贡献。

## 5　接入冻结隐藏动力学的真实电流校正

按 [冻结隐藏电流恒等式](../../B06_FROZEN_HIDDEN_CURRENT_TRANSFER.md)，$v_q=b_0+f_q/V$，$E[v_q\mid q]=0$。取 $A=\int\eta^2$ 与 [显式试探](poisson.md) $u=-a_g A/18$。此时 $u_q=0$（固定 $\eta$ 求导），真实生成元 $L$ 与冻结隐藏生成元 $L_H(q)$ 对 $u$ 的作用完全相同。因而对实多项式 $p(q)$，
$$
 E[p(q)b_0]=E[p(q) r_A]+\frac{a_g}{18}E[p'(q)v_q A] .               \tag{3}
$$
从 $b_0=r_A+L_H u$ 和 $E[p L_Hu]=-E[p' v_q u]$ 得到，亦可直接对 $p A$ 用全生成元平稳式核对。这里只消去了 $r_A$ 中单独的梯度平方，保留了包含三次和四次力的全残差。若比较冻结不变律，则 $\nu_q r_A=\nu_q b_0$，前提是该律存在且可用 $u$ 检验。未把 $E[r_A\mid q]$ 换成 $\nu_q r_A$。

同一批壳还可以同时满足
$$
 E[p'v_q A]
 =E[(\pi v_q)\,p'(\pi A-E[A\mid q])]+
 \begin{cases}
 O(w/(RV)),&p=q-Eq,\\
 O(S w/(RV)),&p=P_3 .
 \end{cases}
$$
第二行取 [三次形状条件](README.md) 且 $VS\to\infty$。证明是将 $v_q$、$A$、$P_3'(q) A/S$ 加入第 4 节的有限清单。$v_q$ 的梯度由全漂移零分量梯度及 §3 控制。最后一项在壳上求导不打到 $q$，故对各壳的梯度平方求和至多 $4 E[|P_3'|^2 A]/S^2=O(1)$，利用 $E|P_3'|^2=O(S^2)$、固定径向球和指数尾。这里 $1/S\le V$ 充分大时成立，故截断和 (1) 的多项式条件均满足。再作条件 Cauchy，并用 $E[\pi v_q\mid q]=0$。得到的是壳内电流校正的阶，旧条件均值配对和 $r_A$ 仍须共同保留。

## 6　同一移动壳上的原电影方向平方项

对 [四荷回返](../critical.md) 第 4 节的任一项，写 $A_{\rm wt}=W(|L_1|^2+|L_2|^2)$，仍用 $P_*=E A_{\rm wt}\ge R^{-M}$，不要求 $W$ 在当前互补历史已知。$G_{il}$ 的实部或虚部为 $R\, B(x)$，$B(x)=x^\top Kx$，$K$ 是实对称有界矩阵，$x=\psi_0$。固定有限多组相机、标记、荷线和任何此类矩阵。可同时选择至少一半的移动壳，使
$$
 |E[A_{il}(G_{il}-\pi G_{il})]|
 \lesssim P_*\,\frac{\sqrt w}{R}\log^2(eR) .                           \tag{4}
$$
这里第 4、5 节的清单和本节的清单一起选择，固定增大常数即可。

**证明。** 把每个 $E[A_{\rm wt}\|P K x\|^2]/P_*$ 加入选壳的和，跨壳求和由 $E[A_{\rm wt}\|x\|^2]/P_*\lesssim1$ 控制。故所选各项至多 $Cw/R$。写 $\delta=x-\pi x$，由增长壳 (2) 对方向及逐坐标的尾计算，$\|\delta\|\lesssim\sqrt{w/R}\ell$，$\ell=\log(eR)$，例外超多项式小。以 $\pi x$ 作中心，线性项用互补历史已知的 $P K\pi x$ 方向，二次项将 $\delta$ 投影回上述球再用一次 (2)，最后真实径向矩去例外。于是除同阶例外，
$$
 |B(x)-\pi B(x)|
 \lesssim V^{-1/2}\ell\big(\|P K x\|+\sqrt{w/R}\ell\big).
$$
按 $A_{\rm wt}$ 加权用 Cauchy 并乘回 $R$ 即得 (4)。同样给出 $|E[(A_{il}-\pi A_{il}) G_{il}]|$ 的界。全权先取联合条件均值，不把低腿和后验标记分开。对方向平方权 $EW\le J_B^2$，有 $P_*\lesssim R J_B^2+O(R^{-\infty})$，精确比较 $p_B J_B$ 时须保留真实 $P_*$。

(4) 没有对固定最外壳给出 $R^{-1}$ 的改进，也未控制 $\pi G_{il}$ 的跨历史回返。若 $K$ 本身仅支撑在原边界，让移动壳避开它会给零误差而不产生任何边界消除。因此对原边界仍使用 [固定两线转移](route.md) 和 [有号旧标记](../critical.md) 的独立结果。
