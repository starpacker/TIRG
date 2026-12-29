# D-B02 　从真实后验的方向界到普通二次量与均值增益

在 ROUND2_ZH.md 的薄壳结论和质量适用域内，二次量中的均值方向也受控。这里给出独立的推论和核算，并明确它需要的方向界。推导只用固定符号、连续低历史的真实滤波。原相机不具备这段完整历史。即使下式成立，也没有给出两份低历史之间的控制。

## 1　输入及单位

沿用 REPORT_ZH.md 的物理时间 $s=R^2 t$，$x=P\psi$，$\mu=\pi x$，$\delta=x-\mu$，$T=\pi\delta\delta^*$，$\nu=L+\mu$。工程变量 $H=\sqrt R x,m=\sqrt R\mu,\Sigma=RT$。$q=2/R^3$，$n=\operatorname{rank}P=O(R^2)$，$f=P b(\psi)$，$g=(I-P)b(\psi)$。$M$ 自伴，算子范一致有界。漂移计算取固定矩阵，可含原固定移位和两侧锐投影的自伴实化。下标 $p$ 表概率范，空间范数另写。$O_*(R^a)$ 指每个固定有限概率矩的范至多 $C_{p,\epsilon}R^{a+\epsilon}$，任意 $\epsilon>0$。

实际使用的输入如下。

1. 壳上方向结论。对任意低历史可测的单位向量 $v$，$\langle v,\delta\rangle=O_*(R^{-3/2})$，常数一致。增强项还使用壳变量上一致 1-Lipschitz 函数的同一中心界，函数允许依赖低历史。
2. 径向矩 $\|\psi\|_4=O_*(1)$ 和 $\|b(\psi)\|_2=O_*(1)$。后者可用上游《硬球投影三次力的逐时控制与内界面三阶条件矩》式 (1)，坏集用带限粗界和径向高阶矩。也可对固定时刻用凸四次势梯度的能量估计。整个推导不要求 $\|\psi\|_\infty$ 次幂。
3. 保留原有的质量有界、薄壳收缩窗。真实临界调谐若离开此窗，下面的幂没有保证。物理 $\lambda>0$ 固定。

## 2　无峰值前提的方向控制

取 $v$ 为条件矩阵的可测首特征向量，由 Jensen 得
$$
 \|T\|_{\rm op}=O_*(R^{-3}),\qquad
 \operatorname{tr}T=O_*(R^{-1}),\qquad
 m^*M\Sigma M m=O_*(R^{-1}).
 \tag{1}
$$
选取决于历史的 $v$ 是必要步骤。对每个空间点，壳和缩放导数的评价泛函范至多 $C\sqrt n$。在 $O(R^3)$ 点网格上用任意高固定阶矩并界，再用带限 Bernstein 吸收网格误差，给
$$
 \|\delta\|_\infty+\|D\delta\|_\infty=O_*(R^{-1/2}).
$$
这是给定低历史后的剩余场。写 $b=b(\nu)+b'(\nu)\delta+r$，余项仅有 $\Pi(\nu\delta^2),\Pi\delta^3,\Pi|D\delta|^2$ 的固定倍数。于是
$$
 \|r\|_2=O_*(R^{-1}),\quad
 \|b'(\nu)\delta\|_2=O_*(R^{-1/2}),\quad
 \|b(\nu)\|_2=O_*(1).
$$
中式用 $\|\nu^2\delta\|_2\le\|\nu\|_4^2\|\delta\|_\infty$，末式用 $\pi b=b(\nu)+\pi r$。尤其
$$
 \pi(\|f-\pi f\|^2+\|g-\pi g\|^2)=O_*(R^{-1}).
 \tag{2}
$$
另记 $A=P b'(\nu)P$。用 REPORT_ZH.md 式 (8) 将壳输入输出各收一个 $R^{1/4+o(1)}$，例如 $|\langle u,\nu^2v\rangle|\le\|\nu\|_4^2\|u\|_4\|v\|_4$，得 $\|A\|_{\rm op}=O_*(R^{1/2})$。

对 $h=x^*Mx,F=2x^*Mf+q\operatorname{tr}M$，条件方差满足
$$
 \operatorname{Var}_\pi F=O_*(R^{-2}),\qquad
 \operatorname{Var}_\pi h=O_*(R^{-3}),\qquad
 V_c=\operatorname{Var}_\pi(\delta^*M\delta)=O_*(R^{-4}).
 \tag{3}
$$
第一式展开 $x^*Mf$。$\mu^*M A\delta$ 用 (1) 和 $\|A\|_{\rm op}^2$，$\delta^*M P b(\nu)$ 用 (1)，$\delta^*M A\delta$ 和 $x^*MP r$ 用上面的二范。后两式先将 $\delta$ 径向投影到半径 $R^{-1/2+\epsilon}$ 的球，投影后二次中心函数的 Lipschitz 常数至多 $2\|M\|R^{-1/2+\epsilon}$，超球部分由全阶矩付任意小幂。对 $h$ 再加线性项即可。若只调用方向界，最后两式均可取 $O_*(R^{-2})$，仍足以达成悬赏原目标。

对归一时间核、$|u|\le1,\ E u^2\lesssim p_B^2$，有
$$
 \int k_R E[u^2 m^*M\Sigma M m]\le C_{p,\epsilon}p_B^{2-2/p}R^{-1+\epsilon}.
 \tag{4}
$$
$p_B$ 有任意固定有限幂下端时，价为 $p_B^2R^{-1+o(1)}$。无下端时亦有 $C_{\epsilon,N}(p_B^2R^{-1+\epsilon}+R^{-N})$，由截去 (1) 的超阈事件得。两有界标记的乘积用加权 Cauchy。若 $E W^2\lesssim J_B^2$，则
$$
 E|u\,\operatorname{Cov}_\pi(h,W)|
 \le (E u^2\operatorname{Var}_\pi h)^{1/2}(E W^2)^{1/2}
 \lesssim_{p,\epsilon} p_B^{1-1/p} J_B R^{-3/2+\epsilon}.
$$
此处 $u$ 在条件协方差之外。两种标记或 $W$ 必须与所用滤波和定价相匹配。


## 3　停止时刻的可预测增益

令
$$
 G_x=\operatorname{Cov}_\pi(x,g)/\sqrt q,\quad
 a_h=\operatorname{Cov}_\pi(h,g)/\sqrt q,\quad
 a_c=\operatorname{Cov}_\pi(\delta^*M\delta,g)/\sqrt q .
$$
$a_h-a_c=2\mu^*M G_x$，取行列转置约定使等式相容。对 (1)–(3)、$\pi\|x\|^2$ 和 $\pi\|\delta\|^4$ 监测，后两量指数取 $0,-2$。每个阈值取该幂加任意小 $\eta>0$，首次越界为 $\tau_*$。在任意固定多项式窗，提前停止概率小于任何固定逆幂。具体地，标量多项式滤波矩及 $T$ 的每个元素都有 Itô 分解，漂移与扩散项每阶概率范至多 $C_p R^K$，$K$ 独立于 $p$，因次数固定、系数及求和项数多项式。算子范的增量由矩阵元素增量最大值乘 $n$ 支付。用 $R^{-2K-24}$ 网格、BDG 和足够高的固定阶并界即可。系数的粗界只用带限和径向矩，没有假定滤波混合。

写 $k=e^{2\lambda s}$，记 $\mathcal I_\tau(Y)=E_\tau\int_\tau^{0\wedge\tau_*} k Y\,ds$，只取未停止的起点。条件期望关于实际低滤过。真实 KS 方程给漂移
$$
 \begin{aligned}
 \mathcal D\operatorname{Var}_\pi h
 &=2\operatorname{Cov}_\pi(h,F)+4q\pi\|Mx\|^2-\|a_h\|^2,\\
 \mathcal D\operatorname{tr}T
 &=2\pi\delta^*f+qn-\|G_x\|_{\rm HS}^2.
 \end{aligned}
$$
利用非负终值和 $k'=2\lambda k$，
$$
 \mathcal I_\tau(\|a_h\|^2)\lesssim R^{-5/2+\eta},\qquad
 \mathcal I_\tau(\|G_x\|_{\rm HS}^2)\lesssim R^{-1+\eta}.
 \tag{5}
$$

还可在中心项中额外省一幂。令 $c=\pi(\delta^*M\delta), z=\delta^*M\delta-c$。保留随机中心的二次变差，有
$$
\begin{aligned}
 \mathcal D V_c={}&4\pi[z\delta^*M(f-\pi f)]
 +4\operatorname{tr}(M T M(qI+G_xG_x^*))-\|a_c\|^2\\
 &-\frac4{\sqrt q}\pi[z\delta^*M G_x(g-\pi g)].
\end{aligned} \tag{6}
$$
推导可先在全滤过写 $d\delta=(f-\pi f-G_x(g-\pi g)/\sqrt q)ds+\sqrt q\,dW_H-G_x\,dW_L$。对 $(\delta^*M\delta)^2$ 用 Itô，漂移条件投影后减去 $c^2$ 的漂移。$c$ 的创新系数为 $a_c$，$\pi\delta=0$，所有 $c$ 乘迹项随即消去。末行不可扔掉。

第一项用 $\pi[z^2]^{1/2}\pi[\|\delta\|^2\|f-\pi f\|^2]^{1/2}$，补监测后一个混合矩，阈值 $R^{-2+\eta}$ 由第 2 节全阶界给出。迹项由 $q\operatorname{tr}T$ 和 $\|T\|_{\rm op}\|G_x\|_{\rm HS}^2$ 支付。末行绝对值至多
$$
 C q^{-1/2}\|G_x\|_{\rm HS}\|T\|_{\rm op}^{1/2}
      \{\pi[z^2\|g-\pi g\|^2]\}^{1/2}.
$$
将花括号内混合矩也纳入停止，阈值 $R^{-5+\eta}$。这是因为 Lipschitz 结论经球截断给出 $z=O_*(R^{-2})$，(2) 之前的估计给出 $\|g-\pi g\|=O_*(R^{-1/2})$。对时间和条件概率一起 Cauchy，利用 (5)，此项积分不超过 $C R^{-3+2\eta}$。从 (6) 得
$$
 \mathcal I_\tau(\|a_c\|^2)\lesssim R^{-3+2\eta}.
$$

工程漂移为 $R^{5/2}g$，故 $G=R^3\sqrt q\,G_x$，$m^*M G=\sqrt 2 R^2\mu^*M G_x$。换回工程时间 $dt=ds/R^2$ 得
$$
 \boxed{\displaystyle
 \sup_\tau E_\tau\int_\tau^{0\wedge\tau_*}e^{2\lambda R^2 t}
     \|m^*M G\|^2dt\ \lesssim_{\eta,\lambda} R^{-1/2+2\eta}.}
 \tag{7}
$$
积分上、下端在此均按工程时间计。若只取线性方向输入，(5) 第一项换为 $R^{-2+\eta}$，$a_c$ 沿用 REPORT_ZH.md 第 8 节对 $c^2$ 的计算，得到 (7) 右端 $C R^{2\eta}$。因此即使不用 (6) 的增强，原始两项指标也都满足。

这些估计只支付普通二次量进入同一真实低历史的部分。若使用同片 $H^1$ 与 BMO 配对，(7) 对应均值线性部分的 BMO 范为 $O(R^{-1/4+\eta})$。去停止和相对误差仍应保留标记下端条件。没有用它替代真实相机的放映后验、稳态初值误差或时钟匹配。

## 4　应用口径与投影三次力的自足弱版

$k_R$ 是确定的非负归一核。实际应用可取 $u_s=E[U_{\rm film}|\mathcal L_s]$。先把四臂混合的平方价传给待用的一臂（各臂密度相对混合至多 4），再条件 Jensen。若在两臂中用正号方向标记，需按该两臂的混合支配相应真臂。不能把 $E[\sigma\epsilon|Y_B]$ 与已知正号的 $E[\epsilon|Y_B,+]$ 当同一标记，见同批 D-B06 的 EXCLUSIVE_ZH.md。$u$ 在条件协方差外，公式没有覆盖 $\operatorname{Cov}_\pi(h,u W)$ 的任意扩张。实际同片配对若用上游 $H^1$ 估计，应保留 $p_BJ_B[1+\log(1/(p_BJ_B))]$ 等上游因子。开窗取有限多项式区间 $[-T_R,0]$，从左端监测，已越界的起点取零积分。去停止时坏集收任意逆幂加法费用。除非另证有限幂下端，不能将其视为相对误差。

给出只用 ROUND2_ZH 第 2 节的固定时刻力范弱证明，以减少对既有证书的依赖。沿归档 advance/field/force.md 的凸势等式，置 $A=c\Pi\psi^3=\nabla\Phi$，$\Phi=c\int\psi^4/4$，$b=F_0-A$，$dZ=\sqrt q\,dW$，$\mathcal M=\int A^*dZ$。设 $K(s)=s^{-1}\int_{-s}^0\|A\|^2$，$T_0=3cN\|\psi\|^2/V$，$0<s\le1$。$F_0$ 的二范和 $\Phi,T_0$ 有一致的各阶矩。由 Itô 对 $\Phi$ 积分、Young 和 BDG 吸收 $C_p\sqrt{q}[K(1)^{1/2}]_p$，得 $[K(1)]_p=O_p(1)$，这里 $O_p$ 的下标指固定矩阶。将两端凸性余量和平方项丢去，得
$$
 sK'(s)\ge-\overline{\|F_0\|^2+2T_0}
 -\frac2s\{\mathcal M_0-\mathcal M_{-s}-A_{-s}^*(Z_0-Z_{-s})\}.
$$
直接验证可用 $sK'=\|A_{-s}\|^2-K$，把 $\Phi_0-\Phi_{-s}$ 从下界为 $A_{-s}^*(\psi_0-\psi_{-s})$，完成 $\overline{\|A-A_{-s}-F_0\|^2}$ 的平方。花括号对每个固定 $s$ 的 $p$ 范由 BDG 不超过 $C_p\sqrt{qs}[\|A_0\|]_p$。故
$$
 [K(s)]_p\lesssim_p 1+\log(1/s)+\sqrt{q/s}[\|A_0\|]_p .
$$
取 $s=R^{-5/2}$。由带限 $\|\psi\|_\infty\lesssim R^{3/4}\|\psi\|_4$ 得粗界 $[\|A\|_2]_p\lesssim_p R^{3/4}$。于是对 $-s\le t\le0$，$[\|\psi_0-\psi_t\|_\infty]_p\lesssim_p sR^{3/2+3/4}+\sqrt{s\log R}\lesssim R^{-1/4}$，噪声用 $O(R^3)$ 点网格高斯最大值。立方差用该增量的上确界乘两端四范平方，所以 $[\|A_0-A_t\|_2]_p\lesssim_p R^{-1/4}$。代入 $[\|A_0\|_2]_{2p}^2\le2[K(s)]_p+O_p(R^{-1/2})$ 并吸收右边的一次项，得 $[\|A_0\|_2]_{2p}\lesssim_p\sqrt{\log R}$。这已足以推出第二节的全部 $O_*$ 界。此弱版不替换 D-B04 所用的上游高概率路径强界。

运行 gain_check.py 用原始标量矩的滤波方程独立验证三个 Itô 漂移及工程幂次。向量估计依靠正文的分析证明。

## 5　接回同一臂原标记

按 [Agent 3 的同片归一](https://github.com/starpacker/TIRG/commit/ed10262df24c6ea52a0500a7d024f94d85387eb2)，令 $w=U_{\rm film}W_{\rm film}$，$|w|\le1$，$a=E|w|\lesssim p_B J_B$。在当前时间窗写 $\bar Q_t=E[w|\mathcal L_t]$ 的创新部分为 $G_Q\,dI/\sqrt2$。也可仅用与创新的括号密度定义 $G_Q$。先对读出噪声求条件平均时须对乘积一起做。令 $v=m^*M G$，或令 $v=\operatorname{Cov}_\pi(H^*MH,b_L^{\rm eng})=\sqrt2 R^2 a_h$。由 (5)、(7)，
$$
 E\int_{-T_R}^0 e^{\lambda R^2 t}\|v\|\|G_Q\|dt
 \le C_\eta R^{-1/4+\eta}a[1+\log(1/a)]+O_N(R^{-N}).
$$
若 $a=0$ 则取零。证明令 $N_t$ 为积分至停止点、被积向量 $e^{\lambda R^2t}\|v\|G_Q/\|G_Q\|$ 的创新积分，零分母取零。其后续条件二次变差期望至多 $B^2=C_\eta R^{-1/2+2\eta}$。每次离上次停点达到 $2B$ 即再停，条件二阶最大概率界给再达到概率至多 $1/4$。由连续性 $P(|N_0|>2kB)\le4^{-k}$。括号给停止前左端等于 $\sqrt2 E[w N_0]$，对 $\min(a,P(|N_0|>s))$ 积分即得。去停止时，$E\int\|G_Q\|^2dt\le2$，对 $v$ 的粗高阶矩和任意逆幂坏集用 Cauchy 即可。此处 $M$ 为一个固定矩阵，和 Agent 3 对按创新方向变化的矩阵界作用范围不同。没有在导数穿过不同低历史时套用此定理。
