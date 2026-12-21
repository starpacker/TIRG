# B 相机原五帧见证的同向鞅分解

在一个固定三维连续稳态盒中，原 B 相机有条件可见时间方向。对[同一方向奇见证](../edge_review/PROOF.md)和[原冷复算均值](../../goal03r3/cold/REPORT.md)，本次上包和下包分别为
$$
 E O^2\le0.00002782606752919002772,\quad
 I_B\ge0.00000012703214416558727\ {\rm nat}.
$$
此前 [channel](../channel/edge.json) 的二矩上包为 .000088719，下包为 $3.98427\,10^{-8}$ nat。主要改进来自把正反鞅的乘积改写成两个方向各自可预测的随机积分和带衰减的漂移余项。没有改变物理漂移、相机或统计量。没有从这个盒推出三维指数。

从仓库根运行 python -B -X utf8 goal03_dynamic/b_floor/bound.py，核对 [checked.json](checked.json)。程序复用边权区间、噪声、尾核与对数上包，并对路径恒等式作符号检验。所有根式及最终方向均按有理比较向外舍入。

## 1　哪种耦合可用

取 [Stein 的共同扩散耦合](../stein/PROOF.md)，$Z=.824 e_0+G$，$q_i=K_i+2.974$，$W=X-Z$，$w=\|W_\perp\|$，$T=\langle W,KW\rangle$。对同一联合律作有符号坐标置换平均。记 $n_i=6,12,24$ 对应原三腿 $(1,0,0),(1,1,0),(-2,-1,0)$ 的 $K_i=9,18,45$。正负方向各计一个 Fourier 坐标。

[edge2 的分位数](../edge2/PROOF.md)确实可令同一个标量 $F$ 的所有凸幂距离同时最小，故可在该证明的同一个标量矩展开内分别取不同来源的最小上端。不过这不保证不同 F 或两条原始复腿的最优耦合相同。这里直接对同一 Stein 耦合内的两条腿作联合展开，不混入历史的逐阶最优位移或另一共同扩散。原二矩上包 $P_i$ 来自 [03R.14](../../goal03r14/physics.py)，只在得到单个物理边缘矩后使用。导入旧脚本时读取的旧位移表不进入本次价格。

对偶数 $R=2,\ldots,24$ 取 $W_R\ge E w^R,\ B_R\ge E w^{R-2}T$，由 [径向二阶](../stein_diss/block.json)、[非零混合](../stein_perp/PROOF.md)、[场矩延拓](../grad_y_ext/PROOF.md)、[单模及径向投影](../stein_leg/PROOF.md) 给出。因 $w\le\|W\|$ 可以用后者的 $E\|W\|^{R-4}w^2 T$ 上包，$R\ge4$。并用 $W_R\le B_R/9$ 的可选上端。单模矩价格取
$$
 E|W_i|^R\le\frac{\min(W_R,B_R/K_i)}{n_i 2^{R/2-1}},
$$
在 $4\le R\le14$ 再与已证明的单模直接价格取小。

求 $E |X_j|^m |X_l|^n$ 时，对 $(|G_j|+|W_j|)^m(|G_l|+|W_l|)^n$ 逐项上包。位移槽数记为 $u,v$，$d=u+v>0$。取 $R\ge d$，高斯幂非零则要 $R>d$。位移按 $R/d$ 范，高斯用共轭阶。两条高斯腿相互独立，模长 t 阶矩为 $\Gamma(1+t/2)q_i^{-t/2}$，非整数按相邻整数矩的对数凸性。没有假设高斯与位移独立。

位移部分可用 $\|W_j\|_R^u\|W_l\|_R^v$。两条都出现时另取
$$
 \| |W_j|^u |W_l|^v\|_{R/d}
 \le \sqrt{\frac{(u/d)^u(v/d)^v}{2^d}}\,
 \min\left\{(\omega W_R)^{d/R},
 (\omega B_R)^{d/R} K_j^{-u/R} K_l^{-v/R}\right\}.
$$
为证此式，记 $s_i$ 为对应壳的实长度，$z_i=\sqrt2|W_i|/s_i\in[0,1]$，零壳时置零。群平均 $\overline{z_i^2}=2/n_i$，所以 $\overline{z_j^{uR/d} z_l^{vR/d}}\le\omega$，可取 1 或取幂次至少二的任一腿的 $2/n_i$。两幂均至少二时，程序穷举检验两条无向腿组成的对有 12 个等重位置。各壳所有无向腿的 $z_i^2$ 和为 1，两壳不同，故还可取 $1/12$。剩下的壳长用加权几何平均，梯度版本对 $K_i^{1/R}s_i$ 使用该平均，再由幂凹性 $\sum_i K_i^{2/R}s_i^2\le w^{2-4/R}T^{2/R}$。只有非零位移腿的群平均用到上式。

以下用 $B_{ip}\ge\|X_i\|_p$，$U_{i,2m}\ge\|X_j X_l\|_m$。回执 pairs 的下标为 $2m$。第 10 阶行上端为 .105429、.132877、.192546，较此前 .169574、.205930、.263606 小。三阶单模和若干低阶配对反有升高，公式均用本次表，未择优拼接。

## 2　用完整旋度谱限制真实速度

设 $v=B-\nabla\log\mu$，$s=\|v\|$，$D_v=\partial v$，$\mathcal C=D_v-D_v^\top$，$\mathcal S=(D_v+D_v^\top)/2$。沿用 [159 的实坐标及正则性](../../research159/proof.md)、[edge2 的旋度分部](../edge2/PROOF.md)。其第 p 阶支付项为 $(p/8) E[s^{p-2}\|\mathcal C(X)\|_F^2]$。此处保留完整系数
$$
 \|\mathcal C(X)\|_F^2=\sum_k c_k |X_k|^2,\qquad
 c_k=.0016\sum_{r:r,r+k\ {\rm 在球内}}(K_r-K_{r+k})^2.
$$
零模系数为零。设 $E s^{p-2}\le H$，$E s^p\le L$。对 $Z$ 以 $s^{p-2}/m$ 倾斜，$m=E s^{p-2}$。该密度的相对熵由 Jensen 至多 $\log(L^{p/2-1}/m^{p/2})$。因此对所有 $2t c_k<q_k$、
$t>0$，
$$
 E s^{p-2}\|\mathcal C(Z)\|_F^2
 \le\frac{H}{t}\max\left\{\frac p2,
 -\tfrac12\sum_k\log(1-2t c_k/q_k)+\log(L^{p/2-1}/H^{p/2})\right\}=G_t .
$$
先用熵不等式在真实 m 处求得第二项，再将 $x(a-(p/2)\log x)$ 在 $0\le x\le H$ 上取最大即可。位移则由三因子 Hölder，
$$
 E s^{p-2}\|\mathcal C(W)\|_F^2\le
 (\max c_k)W_R^{2/R}H^{1-p/R} L^{(p-2)/R}=D_R,\quad R\ge p.
$$
所以价格为 $C_p=(p/8)(\sqrt{\min G_t}+\sqrt{\min D_R})^2$。

取 $j=460,510$ 分别用于 $p=4,6$。令 $a=1-.03058\sqrt j,\ c=a-.0004 j$，尾价 $b_p(j)$ 沿用 [edge2](../edge2/check.py) 对 $E[A s^p 1_{A>j}]$ 的完整上端，$A=\langle X,KX\rangle$。按该文第一节代入新的旋度价，
$$
 E s^p\le\frac{C_p+.008 b_p(j)}{1-.0004 j/a},\qquad
 E s^{p-2}\sum_{k\ne0}(1+c K_k)|v_k|^2
 \le C_p+\frac{.008 b_p(j)}{1-c}=:H_p^* .
$$
二阶上端取[全流](../channel/rescale.json) 1.171432，四阶、六阶初始 L 先按原递推核对 3912、28863258，然后分别反馈十次。每步都是独立有效的上包，无收敛假定。四阶、六阶的 $H_p^*$ 上端从 1871、10227069 降至 487.870、791034。倒数第一列 cn 作为耗散系数向下显示，其余矩向上显示。

## 3　三条可见腿的联合角向限制

定义 $c_{ip}=[H_p^*/(2^{p/2-1}n_i(1+c K_i))]^{1/p}$，$p=2$ 时 $c=0$。这次使用
$$
 \left\|\left(\sum_{i=1}^3 |v_i/c_{ip}|^2\right)^{1/2}\right\|_p\le1 . \tag{1}
$$
对某一帧写 $q_i'=n_i(1+c K_i)$。离散 Hölder 给
$$
 2^{p/2-1}\left(\sum_i (q_i')^{2/p}|v_i|^2\right)^{p/2}
 \le(2\sum_i|v_i|^2)^{p/2-1}\sum_i q_i'|v_i|^2
 \le s^{p-2}\sum_i q_i'|v_i|^2 .
$$
三条腿不同且不互为共轭。对右侧取期望，按群对称性得到三壳之和，不超过 $H_p^*$。中间阶用倒数指数插值，系数 $c_{ip}$ 按对应几何平均。于是对同一时间的速度向量和任意路径系数 $A_i$，在 $1/p+1/r=1/2$ 时
$$
 \left\|\sum_i v_i A_i\right\|_2
 \le\left(\sum_i c_{ip}^2\|A_i\|_r^2\right)^{1/2}.
$$
依次按逐点 Cauchy、概率 Hölder、平方和三角不等式。这比在每一腿分别取范数后使用 $\ell^{p/(p-1)}$ 更紧。

## 4　混合鞅的消去

记 $h=.004$，$x,y$ 为一边的前后清洁帧，$\Delta_i=y_i-x_i$，$V_i=x_jx_l$，$V_i'=y_j y_l$。权 $w_i$ 与 $\lambda_i=w_i-\sum w_j/2$ 按[原边](../edge_review/PROOF.md)。每边的复值为 $F=\sum_i w_i(V_i y_i-x_i V_i')$。以 $M_i^\pm$ 记各自时间方向的布朗增量，含扩散系数 $\sqrt2$。$a_i=\int_{\rm edge} v_i(X_s)ds$，则 $\Delta_i=(M_i^+-M_i^-)/2+a_i$。设
$$
 T_i^+=\lambda_j M_j^+ x_l+\lambda_l M_l^+ x_j,\qquad
 T_i^-=\lambda_j M_j^- y_l+\lambda_l M_l^- y_j .
$$
由多项式恒等式直接得到
$$
 F=\sum_i\lambda_i[V_i M_i^+-V_i'M_i^-+a_i(V_i+V_i'-\Delta_j\Delta_l)]
 +\tfrac12\sum_i\Delta_i(T_i^++T_i^-).
$$
关键是对最后一项的两个 $\Delta_i$ 采用不同方向的精确变常数公式。置 $d_i(s)=e^{-q_i(h-s)}$，$\rho_i=e^{-q_i h}$，$b_i=h^{-1}\int_0^h d_i(s)ds$，$r_i=h^{-1}\int_0^h d_i(s)^2ds$。记 $\widehat M_i^\pm$ 为各自方向以 $d_i$ 加权的鞅，$\mathcal D_i^\pm$ 为相同方向加权的 $D_i=B_i+q_i X_i$ 的时间积分，$\widehat a_i^-$ 为反向加权的 $v_i$ 的积分。则
$$
 \begin{aligned}
 \Delta_i&=(\rho_i-1)x_i+\widehat M_i^++\mathcal D_i^+,\\
 -\Delta_i&=(\rho_i-1)y_i+\widehat M_i^-+\mathcal D_i^--2\widehat a_i^- .
 \end{aligned}
$$
正反方向相互依赖不妨碍分别代入。合并后精确得
$$
 \begin{aligned}
 F={}&\sum_i \lambda_i\frac{\rho_j+\rho_l}{2}(V_i M_i^+-V_i'M_i^-)
 +\tfrac12\sum_i(\widehat M_i^+T_i^+-\widehat M_i^-T_i^-)\\
 &+\tfrac12\sum_i(\mathcal D_i^+T_i^+-\mathcal D_i^-T_i^-)
 +\sum_i\widehat a_i^-T_i^-\\
 &+\sum_i\lambda_i a_i(V_i+V_i'-\Delta_j\Delta_l).
 \end{aligned} \tag{2}
$$
程序令 $\rho_i$ 是独立符号、用原始前后帧和鞅核验等式。$D_i$ 在原三维主动稳态下定价，这个分解无需假定物理漂移为线性。

**首行。** 在各自滤过内，分边正交，线性与二次鞅互相正交，给定该方向的出发端各腿独立。每腿有
$E|M_i|^2=2h,\ E|\widehat M_i|^2=2hr_i,\ E\widehat M_i\overline M_i=2h b_i$。按同一乘积中两条鞅腿分组，二次矩系数为
$$
 Q_i=\lambda_j^2 r_l+\lambda_l^2 r_j+2\lambda_j\lambda_l b_j b_l .
$$
每个方向取实部给二矩一半，四边均值再给四分之一，正反方向按 RMS 三角。所以首行上端平方为
$$
 L^2=h\sum_i [\lambda_i(\rho_j+\rho_l)U_{i,4}/2]^2
      +\tfrac{h^2}2\sum_i P_i Q_i .
$$
$Q_i$ 对权重是半正定二次型，故最大值由权重长方体顶点覆盖。逐顶点再以 $b_i,r_i$ 的外包区间计算。指数及积分用 14、15 阶交错多项式给端点。

**次行。** 写 $m_p=\sqrt{2h}\,\Gamma(1+p/2)^{1/p}$，
$t_{ip}=m_p(\lambda_j^2 B_{lp}^2+\lambda_l^2 B_{jp}^2)^{1/2}$。由条件圆复高斯和方差的三角不等式，$\|T_i^\pm\|_p\le t_{ip}$。由 [D 的幂矩](../force_review/high2.json) 得两方向合计的 $D$ 余项，以及按 (1) 处理的反向速度余项分别为
$$
 E_D=h\sum_i b_i\min(\|D_i\|_4 t_{i4},\|D_i\|_3 t_{i6}),
 \qquad E_T=h\left(\sum_i r_i c_{i4}^2 t_{i4}^2\right)^{1/2}.
$$
第二式先在每个积分时刻使用 (1)，再对时间作 Cauchy。各腿的衰减核不相同，故这里使用平方积分 $r_i$，没有把 $\sqrt{r_i}$ 换成 $b_i$。

**末行。** 令 $z_{i6}=m_6+h c_{i6}$。取 $m=3,\dots,8$，$p=2m/(m-2)$。按 (1) 和同一时刻的双腿范数，先对两个端点分别上包，再对两增量项取六范，
$$
 R_m=2h\left(\sum_i\lambda_i^2 c_{ip}^2 U_{i,2m}^2\right)^{1/2},\qquad
 C=h\left(\sum_i\lambda_i^2 c_{i6}^2 z_{j6}^2 z_{l6}^2\right)^{1/2}.
$$
另外 $V_i+V_i'-\Delta_j\Delta_l=x_j y_l+y_j x_l$。将 $R_m$ 的 $U_{i,2m}$ 换为 $B_{j,2m}B_{l,2m}$ 得 $\widetilde R_m$，这一版无需 C。回执 angular、mixed 依次为这两列，$R=\min(\min_m R_m+C,\min_m\widetilde R_m)$。选中 $m=5$ 的同刻版本。

|四边清洁平均的 RMS 项|上端|
|---|---:|
|同向鞅 L|.002733900|
|正向力残差 $E_D$|.000697578|
|反向速度 $E_T$|.000194949|
|速度和两场腿 R|.001317097|

## 5　对照、噪声与局限

旧路径分解单独换入新矩得到 static_M 小于 .000068554。第二个对照 score_M 小于 .000050195。后者只需把 (2) 的衰减率置零，此时两个方向的力分别为 $\sigma+v,\sigma-v$，$\sigma=\nabla\log\mu$。记 $g_i\ge\|\sigma_i\|_4$。用两方向的四范平均和
$$
 (E|\sigma_i+v_i|^4+E|\sigma_i-v_i|^4)/2
 \le g_i^4+6g_i^2 c_{i4}^2+c_{i4}^4
$$
即可覆盖 trial_T 第二项。第一项按 $h\sum_i g_i t_{i4}$ 再加原速度项。两对照沿用较弱的逐腿联合 $\ell^p$ 限制，最终 (2) 的数值无需这一路径得分界。

为复核对照，沿 [159](../../research159/proof.md) 的截断和第 2 节分部取 $p=2$，有
$$
 E\|\mathcal S\|_F^2\le E\|\mathcal C(X)\|_F^2/4+.008 b_2(460).
$$
旋度用高斯二矩和位移二矩的三角不等式。令 $P$ 为第 i 对共轭模的二维实投影，$z=P\sigma$，$J=P(\partial\sigma)P$，则
$E\|z\|^4=-E[\|z\|^2\operatorname{tr}J+2z^\top Jz]$。由 $J=P(\mathrm{sym}\,\partial B-\mathcal S)P$ 得
$$
 2\|\sigma_i\|_4^2\le4(1+K_i)+3\|\|X\|^2\|_2+
 .04 K_{2i}\|X_{2i}\|_2+\sqrt{20E\|\mathcal S\|_F^2/n_i}.
$$
其中 $2i$ 球外时该项置零。证明中 $\|z\|^2=2|\sigma_i|^2$，同一共轭对实单位场的空间平方为 $1+\cos(2i\cdot x+\phi)$。势项的压缩迹为 $-\|X\|^2$，其二次型绝对值至多 $\|X\|^2$。驱动压缩迹为零，二次型只涉及 $2i$。矩阵 $I+2zz^\top/\|z\|^2$ 的二维 Frobenius 范为 $\sqrt{10}$，利用群平均 $E\|P\mathcal SP\|_F^2\le 2 E\|\mathcal S\|_F^2/n_i$。得分四矩和所需分部可由 159 的多项式增长与导数可积性取截断极限。

传感器保留 [edge2 的位置收缩](../edge2/PROOF.md)，每腿复方差上包 .001。程序重新符号检查噪声系数。不同非空噪声集合和清洁项正交，故
$$
 E O^2\le(L+E_D+E_T+R)^2+
  (3.350893\,10^{-6}+3.644129\,10^{-8}+3.101493\,10^{-10})
$$
上式展示值向上舍入，总上端按未展示的有理数计算。由反演奇性和对称混合测度上的 Cauchy，
$I_B\ge 2(E O)^2/E O^2$，均值保留[原 guard](../../goal03r3/cold/checked.json) 的 $1.329436915\,10^{-6}$ 下端。本次没有新增样本，沿用原均值计算、真实二矩和速度二矩等输入的统计与数值条件。辅助统计风险必须按相应上游事件取并集，不能据复用回执声称独立确认。无额外轨迹截断或时间离散，未支付原启动律与真实稳态之间的转移、离散协议的时间步误差。没有 A 的正下端，不能由 B 单独满足重开条件。
