# 原 M1 的非零模历史能以自然噪声精度确定零模

**结论。** 在 $-1\le\tau\le0$ 的原三维零外场真稳态，给定全体非零模在末端前一个固定时间单位的连续路径，零模剩余均方误差恰为 $\Theta(1/V)$。这甚至在总零模方差比 $1/V$ 大得多时仍成立。这里用的是理论上可条件化的隐藏场，实际五帧相机没有获得这些额外观测。

本定理不需要平均恢复力为正，不预设零模边缘形状。核心是原 M1 的三次顶点可从非零模漂移中投出一条对零模严格线性的响应。以下在真实随机轨迹上证明该投影以高概率保持非退化。

## 1　定理与依赖

沿用同轮 conditional/CONDITIONAL_ZH.md。$q=\int\psi,\ \eta=\psi-q,\ P=\Pi-1\otimes1$，$V=R^3$，时间 $s=9t_{\rm phys}$。令 $\mathscr H_1=\sigma(\eta_s:-1\le s\le0)$，$\mathscr H_\infty$ 再包括所有更早的非零模。对充分大 $R$，
$$
 \boxed{\quad
 c/V\le E\,{\rm Var}(q_0\mid\mathscr H_\infty)
 \le E\,{\rm Var}(q_0\mid\mathscr H_1)\le C/V .
 \quad} \tag{1}
$$
常数与质量窗内的调谐无关。条件篇第 7 节的下尾和第 4 节的路径得分给出以下输入，$\|\cdot\|$ 是归一空间二范，$A=\|\eta\|^2$。

- 对任意固定 $M$，除概率 $O_M(V^{-M})$ 外，$A\ge.464$、$\|\psi\|_4^4\le800$，故 $A\le C_0$，$\|\eta\|_4\le C_0$。这里和下文可放宽任意严格余量。
- 对所有非零实模，存在同一向量 $\mathsf S$ 使 $E[f\mathsf S_i]=V^{-1/2} E\partial_i f$，且 $\|\mathsf S\|\le C_0\sqrt V$ 除任意逆幂小事件外。此处只用该式测试同一时刻的场，非零模空间的梯度保持 $q$ 固定。取条件篇式 (7) 的恒等矩阵即可。坏事件上的固定高矩最多为 $V$ 的某个固定幂，可按 Hölder 任意降阶。这一输入用到前轮 D-B04 局部引理和原投影三次力界，不能仅从总 Fisher 迹推出。

## 2　非零模的二次方向不会退化

令 $Z=P\eta^2$，定义
$$
 R_\eta=Z-\eta\,\langle\eta,Z\rangle/A .
$$
此篇内积只为空间积分。$A=0$ 时可任意置零。下证存在固定 $b>0$ 使
$$
 \Pr(\|R_\eta\|<b)=O_M(V^{-M})\qquad(\forall M).
 \tag{2}
$$
这个结论要求使用原球投影，不能把 $\|P\eta^2\|$ 直接换成未投影四次矩。

给定实数 $c$，定义 $Z_c=P\eta^2-c\eta$，$K_f=P M_f P$ 在非零模实空间上作用。$M_f$ 为乘法。其导数矩阵为 $D_\eta Z_c=2K_\eta-cI$。在复 Fourier 基取迹等于实迹，
$$
 {\rm tr}\,K_\eta^2=\sum_{0<|p|\le R} N_p|\hat\eta_p|^2,\quad
 N_p=\#\{k:k,k+p\in B_R\setminus\{0\}\}.
$$
两个球相交含半径 $R/2$、中心 $-p/2$ 的球。向内缩 $\sqrt3/2$ 作单位胞下界再减去两个可能的零点，故 $N_p\ge .4V$ 对充分大盒一致成立。又 $\|K_f\|_{\rm HS}^2\le N\|f\|^2$。

直接用 $K_\eta$ 的算子范会遇到峰值。取固定大 $B$，光滑截断函数 $h$ 在 $[-B,B]$ 等于恒等，$|h|\le 2B,\ |h'|\le2$。记 $u=h(\eta)-\int h(\eta)$。在上述好事件上 $\|u-\eta\|\le C/B$，由 Hilbert–Schmidt Cauchy，取 $B$ 大到
$$
 {\rm tr}(K_u K_\eta)\ge .4VA-C V/B\ge c_* V,\qquad {\rm tr}K_u=0 .
$$
令 $T_c=K_u Z_c$。在该事件上
$$
 \|T_c\|\le4B\|Z_c\|,\quad
 {\rm div}_\eta T_c\ge2c_* V-CV\|Z_c\| .
 \tag{3}
$$
确实，微分 $Z_c$ 的项给 $2{\rm tr}(K_uK_\eta)$，含 $c$ 的迹严格为零。微分 $u$ 的项为
$\sum_i\int e_i Z_c [h'(\eta)e_i-\int h'(\eta)e_i]$。
第一部分由 $\sum e_i^2=N-1$ 控制，第二部分用两组 Fourier 系数的 Cauchy，故绝对值至多 $CV\|Z_c\|$。

对固定有界 $c$，取 $0<r<s$ 充分小，用光滑权 $w(\|Z_c\|^2)$ 在 $\|Z_c\|\le r$ 为一，$\|Z_c\|\ge s$ 为零，介于零一。对 $w T_c$ 按坐标用路径得分恒等式，
$$
 E[w\,{\rm div}T_c]=\sqrt V E[w\langle T_c,\mathsf S\rangle]-E\langle T_c,\nabla_\eta w\rangle .
$$
好事件上第一项绝对值至多 $C B s V Ew$，取 $s$ 小到被 (3) 吸收。第二项在过渡层至多 $C_{r,s} V^{1/4}$ 乘该层概率，因 $\|\eta\|_\infty\le C V^{1/4}\|\eta\|_4$。坏事件用多项式粗界。因此
$$
 \Pr(\|Z_c\|\le r)\le C_{r,s} V^{-3/4}\Pr(\|Z_c\|\le s)+O_M(V^{-M}).
$$
在固定小区间内插入任意有限多级阈值，即可得到任意逆幂上界。最后好事件上最优系数 $|\langle\eta,Z\rangle/A|\le C$，且 $c\mapsto Z_c$ 的 Lipschitz 常数至多 $\sqrt{C_0}$。取固定有限网即可统一，得到 (2)。

## 3　从真实路径中消去 $q^2$

将长度一的窗口平移到 $[0,1]$，以下 $q_1$ 对应定理时刻。原漂移逐项展开为
$$
 d\eta=\left[B(\eta)-q Z/6-q^2\eta/6\right]ds+\sqrt{2/V}\,dB^\perp_s,
 \quad
 B(\eta)=9D^2\eta-\tau\eta-P\eta^3/18+aP|D\eta|^2 .
$$
令 $I=1_{\{\|R_\eta\|\ge b\}}$，$v=-6 I R_\eta/\|R_\eta\|^2$，坏点取零。则只由非零模构造的适应读数满足
$$
 dY_s=\langle v_s,d\eta_s-B(\eta_s)ds\rangle
     =I_s q_s ds+\sqrt{2/V}\langle v_s,dB^\perp_s\rangle,\qquad
 \|v_s\|\le6/b .
$$
因为 $R_\eta\perp\eta$，二次 $q^2$ 项路径上精确消失。此为 Itô 积分，权在当前增量之前算出。用有界连续近似及概率极限也可定义为非零模路径的可测函数。

记 $b_0(x,\eta)=aG-C/18-(\tau+A/6)x-x^3/18$，其中 $C=\int\eta^3$。取 $\epsilon=1/V$，从 $\hat q_\epsilon=0$ 开始，
$$
 d\hat q_s=b_0(\hat q_s,\eta_s)ds+\gamma_s(dY_s-\hat q_s ds),
 \qquad\gamma_s=2+2/s,\quad\epsilon\le s\le1 .
$$
每个盒子上增益有限，三次负漂移保证全局解。误差 $e_s=\hat q_s-q_s$ 满足
$$
 e_s(b_0(\hat q_s,\eta_s)-b_0(q_s,\eta_s))\le e_s^2 .
$$
观察布朗只在非零模，故与零模布朗的括号为零。以 $u(s)=Ee_s^2$，由 (2)、稳态矩和 $2|e|\gamma(1-I)|q|\le e^2+\gamma^2(1-I)q^2$，
$$
 u'\le(3-2\gamma_s)u+C(1+\gamma_s^2)/V\le-2u/s+C/(Vs^2).
$$
乘 $s^2$ 得 $u(1)\le \epsilon^2 E q^2+C/V$。条件期望至少和该估计一样精确，故得 (1) 右端。这里没有假定真实初态本身收缩，也没有用 $q$ 或其总体均值初始化。

## 4　自然噪声地板不可突破

在末端前长度一的窗，用确定方向 $h(s)=s\,e_0$，$s\in[0,1]$，$e_0=1$，窗前取零。适应控制
$$
 u_s=\sqrt{V/2}\,[e_0-s\,b'(\psi_s)e_0],\qquad
 b'(\psi_s)e_0=-\tau e_0-\Pi\psi_s^2/6
$$
使全路径变分恰为 $h$。对任意非零模过去的光滑柱函数 $f$，该变分不改变 $f$，末端 $q_1$ 的变分为 1。布朗分部积分给
$$
 E[(q_1-f)\int_0^1 u_s\cdot dB_s]=1,\qquad
 E\left|\int_0^1u_s\cdot dB_s\right|^2\le CV
$$
由径向四次矩即得。先给定窗前历史，再在乘积空间用适应积分对偶，有限时导数存在性同 conditional 第 4 节。柱函数在路径二范中稠密，取最优预测并用 Cauchy 即得 (1) 左端。该证法适用于全部更早的非零模路径。

## 5　可直接转用的静态和动力学检验

将上述显式非零模估计滑动到任一末端，记为 $\widehat q(s)$。这给出
$$
 |\sqrt{\chi}-\sqrt{V\,{\rm Var}(\hat q)}|\le C,\qquad
 c\chi\le 1+V{\rm Var}(\hat q)\le C'\chi .
$$
第一式只用二范三角不等式。第二式还用 (1) 左端。于是整个 $[-1,0]$ 上，磁化率发散等价于**只依赖非零模路径的固定窗函数**的归一化方差发散，估计器不使用未知的 $\chi,\Lambda,m$。**实现时不需要知道 (2) 的常数。** 直接在第 3 节将阈值换成 $V^{-1}$。对充分大盒，$V^{-1}<b$。在 $\|R_\eta\|\ge b$ 上控制仍为 $6/b$，在其余事件上至多 $6V$，故 $E\|v\|^2\le36/b^2+36 V^2 O_M(V^{-M})=O(1)$，这正是误差微分不等式所需的平均括号界。弃用事件仍为任意逆幂小。因此完全显式的版本也有同一阶误差。

若 $\chi\to\infty$，任意真实时间频带 $I$ 上有
$$
 \sup_I|\nu_{q}(I)-\nu_{\hat q}(I)|/S=O(\chi^{-1/2}).
$$
证明同 RETURN_ZH 第 5 节，取中心量后用时间平移的谱投影。任何时滞的归一化自相关误差也至多 $C/\sqrt\chi$。换用条件最优估计，静态剩余误差与 $\chi$ 的相对比值甚至是 $\Theta(1/\chi)$。

这是一项隐藏场可辨识性结果。给它的输入是连续、随盒增多的所有非零模。**不能把它作为原 A、B 三复模五帧的判别器**，也不能将其方差称作 $p_B$ 或 $J_B$。它排除一种具体解释，即零模可能独自变得临界，同时整个非零模历史对它没有同阶信息。要排除真实临界性，仍需一致上界来控制这项隐藏预测的方差。

## 6　怎样将判据接到冻结的二阶矩长度

设 $\chi_e=V E|\widehat\psi_e|^2$ 为同号首壳单模功率，$\hat\chi=V{\rm Var}(\hat q)$，$L_{\rm box}=2\pi R/9$。则
$$
 \left|\sqrt{\hat\chi/\chi_e}-\sqrt{\chi/\chi_e}\right|\le C/\sqrt{\chi_e},\qquad
 \chi/\chi_e=1+(2\pi\xi_{\rm 2nd}/L_{\rm box})^2
$$
第二式只在原根号合法时使用。故对任何固定 $0<b<\infty$，
$$
 \left[\chi\to\infty,\ \xi_{\rm 2nd}/L_{\rm box}\to b\right]
 \quad\Longleftrightarrow\quad
 \left[\chi_e\to\infty,\ \hat\chi/\chi_e\to1+(2\pi b)^2\right].
$$
左推右时首壳发散由比值有界得到，右推左时最终根号严格为正。这将一类匹配静态临界候选的判定转到非零模自身的实际历史。它与上一轮快速弛豫区的 $\chi_e=O(1)$ 和 $\xi/L_{\rm box}\to0$ 相容。上述等价性不需要假设 M1 的静态临界指数，但也没有证明右侧存在。原时间方向检验、首壳弛豫时钟和微观实现仍须各自独立验证。

对所有盒还可避免用 $\hat\chi$ 作小分母，取 $M=(1+\hat\chi)^{-1}$。则
$$
 M\asymp\Lambda-\mathcal B_0,\qquad
 M=(\Lambda-\mathcal B_0)\left[1+O(\chi^{-1/2})\right]\quad(\chi\to\infty).
$$
由 $|\sqrt{\hat\chi}-\sqrt\chi|\le C$ 直接展开即得。因而可在不将两个量级为一的恢复和反馈分别相减的情况下，检验两者剩余量的阶。它依然需要控制或测得实际非零模统计，不能由谱几何或得分下端直接给 $M$ 赋值。
