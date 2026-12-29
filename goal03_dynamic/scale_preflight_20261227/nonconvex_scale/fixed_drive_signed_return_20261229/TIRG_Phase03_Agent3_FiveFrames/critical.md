# 固定驱动下，旧历史与差荷低谱的联合限制

以下结论只针对原连续稳态，$s=R^2t_{\rm eng}=9t_{\rm phys}$，$-1\le\tau\le C$，$V=R^3$，原零外场，真实正臂 $a_g=.18\sqrt3$。负臂由反场得到。使用 [增长壳](feedback/shell.md) 与 [历史集中](feedback/README.md) 的条件。横线以下用 $\mathcal P$ 表示旧前缀条件期望，复共轭仍用横线。取当前时刻 0，旧前缀只含截至 $-T$ 的去增长壳场。$a_T=\sqrt{2/V}e^{C_0T}$，$\ell=\log(eR)$。不把快时间 $T$ 换成固定工程帧距。

## 1　两个投影可以前后用，无需交换

在真实平稳路径的二范空间上，将当前状态函数视作闭子空间。用 [D-B04 第三轮 SLOW](https://github.com/starpacker/TIRG/blob/dc057f6f987d95a9ef60f6a4f0bbab1b53bb0df0/reports/TIRG_BOUNTY_D-B04_worker/round3/mask/SLOW_ZH.md) 的对称形式
$\mathcal E(X)=V^{-1}E\|\nabla X\|^2$ 和算子 $\mathcal S$，设 $D_\lambda$ 是**当前状态**上 $(0,\lambda]$ 谱空间的正交投影，在路径正交补上延为零。真实前向半群写作 $P_t$，辅助可逆半群写作 $Q_t=e^{-t\mathcal S}$。两者不作等同。

令 $X,Y$ 为中心化当前状态函数，$d_X=\|(I-\mathcal P)X\|_2$，$h_X=\sqrt{\mathcal E(X)/\lambda}$。内积第一项取共轭，则
$$
 |\langle X,Y\rangle-\langle D_\lambda\mathcal P X,D_\lambda\mathcal P Y\rangle|
 \le d_Xd_Y+(d_X+h_X)(d_Y+h_Y).                                    \tag{1}
$$
先分解 $\mathcal P$ 的两个正交分量，再分解 $D_\lambda$ 的两个正交分量。谱定理给 $\|(I-D_\lambda)X\|\le h_X$，对 $\mathcal P X$ 则用三角不等式。这个顺序保留了两个条件残差的乘积。若只把一个因子换成旧历史，直接估二范会损失一阶。

## 2　零荷的线性、三次反馈必须在哪里发生

令 $Z=\int\psi^2,\ z=EZ,\ q=\int\psi,\ S=\operatorname{Var}q,\ \Lambda=\tau+z/6$，并写
$$
 F_\Lambda=\int [a_g|D\psi|^2-(\psi^3-3z\psi)/18].
$$
这里 $D$ 无下标时为缩放空间导数。以下各因子在投影前均减期望。$q,F_\Lambda$ 在固定四范球上统一 Lipschitz，真实梯度二矩有界，由 [径向、四次势尾](competition/README.md) 和 $D$ 的二范界即得。故 $d\lesssim a_T,\ \mathcal E\lesssim1/V$。代入 [D-B06 的恢复力恒等式](https://github.com/starpacker/TIRG/blob/082b81ba566886b5daee9e1b5816a83697e78449/reports/TIRG_BOUNTY_D-B06_worker/round3/xi/FEEDBACK_ZH.md) 得
$$
 \frac{\langle D_\lambda\mathcal P q,D_\lambda\mathcal P F_\Lambda\rangle}{S}
 =\Lambda-\frac1{VS}
 +O\!\left(\frac{e^{2C_0T}+1/\lambda}{VS}\right).                      \tag{2}
$$
若 $VS\to\infty$，取 $T=\zeta\log(VS)/(2C_0)$，$0<\zeta<1$，$\lambda=L_R/(VS)$，$1\ll L_R\ll VS$。则 $\tau\ge-.25$ 时左端的下极限必须大于协作证书的 $.050$，按 [保留均值符号的改进](feedback/recovery.md) 进一步得到 **大于 $.076$**。同理可逐行使用改进表。从旧历史中删掉所有高于该窗的当前状态对称谱之后仍需有此反馈。

再按 [历史文 §5](feedback/README.md) 的形状条件与记号，用其 $F$、$P_3,M_3$，此 $F$ 已扣去显式的零模三次项。$d_{P_3}\lesssim S a_T$，且 $\mathcal E(P_3)\lesssim S^2/V$，后式由对 $q$ 的一元求导和四阶矩界。由 (1) 和精确三次稳态式，
$$
 \frac{\langle D_\lambda\mathcal P P_3,D_\lambda\mathcal P F\rangle}{M_3}
 =\frac1{18}+O\!\left(\frac{e^{2C_0T}+1/\lambda}{VS^2}\right).
$$
若 $VS^2\to\infty$，同一选法把 $VS$ 改成 $VS^2$ 即得限值。这里 $VS^2$ 指 $V$ 乘方差的平方。另对中心化的 $q$ 一至三次正交多项式，各自除本身标准差，在其三维张成空间单位球上一致有 $d\lesssim a_T/\sqrt S,\ \mathcal E\lesssim 1/(VS)$。二次情形用 $(q-Eq)^2$ 与条件一阶矩平方比较，低阶系数由标准化 Gram 给出。故在 (2) 的窗内 $D_\lambda\mathcal P$ 趋于等距，零荷低谱空间至少三维。这里后一个结论仅需 $VS\to\infty$ 和所述形状条件。

上述均为实际驱动下的平稳反馈。不能据此给 [零被动场切片的三次得分](../TIRG_Phase03_BOUNTIES_20261229/integration/B06_CRITICAL_FIELD_TRANSVERSALITY.md) 定号，后者是另一项参数导数。

## 3　跨线需要的两倍荷，何时必然有低谱

对固定非零 $k$ 令 $u=\widehat\psi_k$，$S_k=E|u|^2$，取任意固定正整数 $n$。平移不变性给 $Eu^n=0$，它具有荷 $nk$。实正交坐标下 $u=(x+\mathrm i y)/\sqrt2$（共轭约定无影响）。于是
$$
 \frac{\mathcal E(u^n)}{\|u^n\|_2^2}
 =\frac{n^2 E|u|^{2n-2}}{V E|u|^{2n}}\le\frac{n^2}{V S_k},\qquad
 \frac{d_{u^n}}{\|u^n\|_2}\le\frac{C_n a_T}{\sqrt{S_k}} .             \tag{3}
$$
第一式用正变量幂的正相关，第二式以 $(\mathcal P u)^n$ 作预测，幂差分解后用 $2n$ 范 Hölder、历史文 (3) 与 $\|u\|_{2n}\ge\sqrt{S_k}$。无需标准化高矩上界。旧前缀在平移下封闭，两投影都保荷。因此 $V S_k\to\infty$ 时，在 (2) 中将 $S$ 换成 $S_k$，$D_\lambda\mathcal P u^n$ 保留 $1-o(1)$ 的相对二范。对每个固定 $n$ 都成立。

特别在原长度匹配 $\xi/L=O(1)$ 且 $VS\to\infty$ 时，$S/S_a=1+(2\pi\xi/L)^2$ 有界，$a=(1,0,0)$。故两相机共同需要的 **$\pm2a$ 差荷一定有对称低谱**。若 $VS_a\gg R/\ell^3$，谱底已经低于下一节的通用 $\ell^3/R$ 窗。对 $\pm2c$ 可用 $V S_c$ 独立检验。单靠零模的匹配还不能假定 $S_c\asymp S$。即使差荷上有低谱，特定回返与该谱的重叠仍可为零。

还有一个涉及真实驱动力的有号检验。设 $F_k$ 为 $F_\Lambda$ 的被积场的第 $k$ 个 Fourier 系数，$h_k=9|k|^2/R^2$。模漂移为 $-(\Lambda+h_k)u+F_k$，故由 $|u|^{2n}$ 的平稳式，
$$
 \frac{\Re\langle u^n,u^{n-1} F_k\rangle}{E|u|^{2n}}
 =\Lambda+h_k-\frac{n E|u|^{2n-2}}{V E|u|^{2n}} .
$$
取 $n=2$，令 $m=(E|u|^4)^{1/4}$。$d_{uF_k}\lesssim a_T$，$\mathcal E(uF_k)\lesssim1/V$，仍由固定四范球上的 Lipschitz 估计及真实矩。$d_{u^2}\lesssim m a_T$，$\mathcal E(u^2)\le4m^2/V$。由 (1)
$$
 \frac{\Re\langle D_\lambda\mathcal P u^2,D_\lambda\mathcal P(u F_k)\rangle}{E|u|^4}
 = \Lambda+h_k+O\!\left(\frac{e^{2C_0T}+1/\lambda}{V m^3}\right).      \tag{4}
$$
故 $V S_k^{3/2}\to\infty$ 时可用 $V S_k^{3/2}$ 代入选窗公式。此处 $uF_k$ 是真实总力的非线性部分与低模的乘积，不能用它代替特定掩码的高频二次型。

## 4　未中心化四荷回返只留一个旧前缀配对

采用专项 [MASS §2](https://github.com/starpacker/TIRG/blob/dc057f6f987d95a9ef60f6a4f0bbab1b53bb0df0/reports/TIRG_BOUNTY_D-B04_worker/round3/mask/MASS_ZH.md) 的有限四荷与原非恒定乘子，可包含整条非零内带，沿用其 $m_R$ 及立方不变选区条件。外权 $0\le W\le1$ 可用完整带噪电影。固定实际前向驱动和播放臂，逆放换回前向时间。令
$$
 \begin{aligned}
 L_i&=X_{r_i},\quad (r_1,r_2,r_3,r_4)=(c+a,c-a,-c-a,-c+a),\\
 A_{il}&=W\bar L_i L_l,\quad A=W(|L_1|^2+|L_2|^2),\quad P_*=EA,\quad
 P_d=\tfrac12\sum_i d_i E[W|L_i|^2],\\
 G_{il}&=\sum_{x,y=x+r_l-r_i} d_i^R(x-r_i) X_x\bar X_y,\qquad F_{il}=G_{il}-EG_{il},\\
 T_R&=\tfrac12\Re\sum_{i,l}E[A_{il}G_{il}],\qquad
 B_{il}^-=E[\mathcal P A_{il}\mid\psi_{-T}].
 \end{aligned}
$$
两指标 $x,y$ 均在选区内。按 [JOINT 的行权](https://github.com/starpacker/TIRG/blob/dc057f6f987d95a9ef60f6a4f0bbab1b53bb0df0/reports/TIRG_BOUNTY_D-B04_worker/round3/mask/JOINT_ZH.md)，$d_i^R=d_i D_{r_i}^f/m_{\rm abs}$，$EG_{il}=\delta_{il}d_i\mu_R$，公共 $\mu_R$ 如 SLOW §1，未定号。$T_R$ 保留条件均值平方和协方差的和。最后的物理因子为 $m_{\rm abs}/1250$。

实化 $G_{il}$ 的实部或虚部为 $R\psi^*K\psi$，取对称部分，$\|K\|_{\rm op}\lesssim1$。记
$$
 D_*=\max_K E[A R\psi^*|K|\psi]/P_*,\qquad
 b_T=R^{-1/2}e^{C_0 T}\ell .
$$
设 $P_*\ge R^{-M}$，取 $T\ge0$ 使 $b_T=o(1)$。设 $l_R\to\infty$，$t=R^2/((1+D_*)\ell\,l_R)$，$\lambda=(M+5)\ell/t$。则
$$
 \boxed{\displaystyle
 \frac{T_R-\mu_R P_d}{P_*}
 =\frac1{2P_*}\Re\sum_{i,l}E_\nu[B_{il}^-\, P_T D_\lambda Q_t F_{il}]
  +O_M(b_T+l_R^{-1/2}+R^{-3}).}                                    \tag{5}
$$
$\nu$ 是实际单臂稳态。此处积分对两个函数直接相乘，不加复共轭。**输入是旧前缀对整项 $W\bar L_i L_l$ 的条件均值，随后由真实动力学跨过末窗。** 未把 $P_T$ 与对称谱投影交换。$D_*\lesssim R$，故取 $l_R=\ell$ 并用相应常数放宽，通用谱窗仅需 $O(\ell^3/R)$，若 $D_*=O(1)$ 则为 $O(\ell^3/R^2)$。也能取任意更慢发散的 $l_R$。加宽谱窗时保留 $Q_t$，对新截断重新计高谱误差即可。

**证明。** $G_{il}$ 和 $R\psi^*|K|\psi$ 在固定径向球内为 $CR$-Lipschitz。[历史集中 (3)](feedback/README.md) 使其减去 $\mathcal P$ 的尾超多项式小，阈值 $C b_T$。故
$$
 E[A_{il}G_{il}]-E[(\mathcal P A_{il})G_{il}]
 = E[A_{il}(G_{il}-\mathcal P G_{il})]=O(P_* b_T).
$$
这里和下文使用 $|A_{il}|\le A\le CR Z$ 以及 $P_*$ 的下端，故小例外可以吸收。相同估计说明将 $D_*$ 中 $A$ 换成 $\mathcal P A$ 只差 $O(b_T)$。径向尾给 $D_*\lesssim R$。旧信息只含 $-T$ 以前的路径，Markov 性给 $E[(\mathcal P A_{il})F_{il}]=E_\nu[B_{il}^- P_T F_{il}]$。

把 $P_T$ 移给标记得到 $(P_T)^* B_{il}^-$，其模由 $E[\mathcal P A\mid \psi_0]$ 控制，后者一范 $P_*$，二范 $O(R)$。因而 [SLOW §3](https://github.com/starpacker/TIRG/blob/dc057f6f987d95a9ef60f6a4f0bbab1b53bb0df0/reports/TIRG_BOUNTY_D-B04_worker/round3/mask/SLOW_ZH.md) 的可逆双鞅估计在此权下适用。具体地，分别对 $\sqrt R\|K_\pm^{1/2}\psi\|$ 作正反鞅，增量尾尺度 $\sqrt t/R$。用上述归一权二范的多项式上端积分，增量平方付 $C_M t\ell/R^2$。再由平方差和带权 Cauchy，将 $F_{il}$ 换成 $Q_tF_{il}$，相对费用为
$$
 O_M(\sqrt{(D_*+O(b_T))t\ell}/R+t\ell/R^2)=O_M(l_R^{-1/2}).
$$
零均值的 $F_{il}$ 二范为 $O(R)$，截去高谱后的费用至多 $C R^{2+M}e^{-\lambda t}\le C R^{-3}$。合并即证。若取有限混合，可将臂标签并入旧信息，在直和空间应用同一证明，用混合总 $P_*$ 计价，无需每个臂有独立下端。

若某个非对角项有 $|E A_{il}G_{il}|\ge\eta P_*$，$q'=r_i-r_l$，则
$$
 \|D_{\lambda,-q'} P_T^* B_{il}^-\|_2\,
 \|D_{\lambda,q'} F_{il}\|_2\ge(\eta-o(1))P_* .
$$
因真实前向与对称半群各自保荷，真正跨线只取 $\pm2a,\pm2c$。对两台相机原等权，归一后 $\mu_R$ 消失，剩下两个旧标记配对的有号差。没有用立方对称性替换实际条件权。式 (3) 说明在软化序列上直接假定第一因子所需的谱空间为空可能失败。式 (4) 所强制的总力配对也不保证这里的两因子同号。

## 5　带真实方向平方权的竞争和小概率情形

按 [固定臂约定](../TIRG_Phase03_BOUNTIES_20261229/integration/FIXED_ARM_JB_CONVENTION.md) 取 $W=w_+^2$ 则 $EW=J_B^2$，四臂交叉标记平方只用 $EW\le J_B^2$。这里可用正臂随机播放混合，保留全部条件权。对上节的完整有限四荷子和，**无需 $P_*$ 或 $J_B$ 的幂下端**，有
$$
 |T_R|\le C R^2 J_B^2
       (1+V^{-1}\log(1/J_B))^2,\qquad
 |T_R|\le C R P_*+O(R^{-\infty}).                                   \tag{6}
$$
零权按连续延拓。事实上 $|G_{il}|\lesssim R Z$，$A\lesssim R W Z$。径向指数估计给 $P(Z>x)\le C e^{-cV(x-C')}$ 对所有 $x>C'$，与 $EW$ 取小，分层积分 $E[W Z^2]$ 即得第一式。第二式在固定径向球内直接用 $A$，球外按指数尾付。固定有界个这样的子和也有同样的绝对界。若一项得到独立的 $D_*$ 上端，也可直接用 $|T_R|\lesssim P_* D_*$，因 $\pm K\preceq |K|$。

于是有以下三个后果。

* 若 $p_B\ge R^{-M_p}$，而某列上 $J_B>0$ 且 $|T_R|\ge\eta p_B J_B$，则必有 $J_B\gtrsim p_B/R^2$、$P_*\gtrsim p_B J_B/R$，(5) 自动适用。确实第一式先排除 $J_B< e^{-V}$，因 $x(1+V^{-1}\log(1/x))^2$ 随 $x$ 增加，再用括号有界和第二式。接入 [CLOCK (2)](https://github.com/starpacker/TIRG/blob/082b81ba566886b5daee9e1b5816a83697e78449/reports/TIRG_BOUNTY_D-B06_worker/round3/surface/CLOCK_ZH.md)，真实全态预测半衰时间必须满足
$$
 \mathcal T_R\ge \frac{.004R^2}{(8M_p+16+9/2)\log_2 R+O(1)} .
$$
这里用 $H_B=J_B^2\gtrsim R^{-2M_p-4}$，常数仅改变分母有界项。这给出排除整类有限竞争的充分条件 $\mathcal T_R=o(R^2/\log R)$，只要求符号有幂下端。
* 若有独立的 $P_*=O(p_B J_B)$ 且满足 (5) 的前提，(5) 的相对小量可直接转成 $o(p_BJ_B)$。特别当 $P_*\asymp p_BJ_B$，原等权 $T_R=o(p_BJ_B)$ 等价于旧配对除以 $P_*$ 后加上公共项 $\mu_R$ 趋零。若 $P_*/(p_B J_B)$ 无界，即便证明了相对消失还须保留这个比值。
* 在 [FILM](https://github.com/starpacker/TIRG/blob/082b81ba566886b5daee9e1b5816a83697e78449/reports/TIRG_BOUNTY_D-B06_worker/round3/surface/FILM_ZH.md) 的充分大固定正质量区和该文的探测器归一条件下，$p_B\asymp R^{-3/2}$，$J_B^2\le C V e^{-cR^2}$。由 (6) 得 $|T_R|\le C'e^{-c'R^2}p_BJ_B$，取较小 $c'>0$，也覆盖 $J_B=0$。这避免把稀有权代入需要多项式下端的回返公式。该区即使二阶矩长度增长，也不提供真实临界匹配。

这些结论排除了一些竞争机制，没有给出原临界质量、全频逆、完整时间路由或 $p_B,J_B$ 的临界律。特别没有证明未中心化总回返与主物理方向项之比趋零。
