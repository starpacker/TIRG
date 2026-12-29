# 增长外壳上的真实后验集中

证明所依赖的固定宽度原文是专项协作 [6352a3c 的第二轮](https://github.com/starpacker/TIRG/blob/6352a3cbe4609d9a0279da88e6df473e10a11847/reports/TIRG_BOUNTY_D-B02_worker/ROUND2_ZH.md)，下称 R2。另用 [上次的有界指数倾斜](../../TIRG_Phase03_Agent3_Joint/mean/tilt.md)。本节给出宽度增长后需替换的估计。尤其不能直接沿用 R2 的固定宽度噪声算子界。

## 1　定理

快时间 $s=R^2 t_{\rm eng}$，$\psi=X/\sqrt R$，$V=R^3$，$\sigma^2=2/V$，$D=\partial/R$，归一化空间积分。取任一驱动号的真实连续前向稳态
$$
 d\psi=b(\psi)ds+\sigma\,dW,\quad
 b(z)=9D^2 z-\tau z-c\Pi z^3+g\Pi |Dz|^2,\qquad
 c=1/18,\quad g=\pm9\cdot.02\sqrt3 .
$$
这里 $D^2$ 表示缩放 Laplacian，$\Pi$ 是含零模的原球，$\tau=r_R/R^2$ 一致有界。下文 $\|\cdot\|$ 指空间二范，即实正交模坐标的欧氏范数。设 $\ell=\log(eR)$，$P$ 是外层 $R-w\le |k|\le R$ 内成对模的任一确定性正交 Fourier 投影，
$$
 1\le w\le R^{1/4}\ell^{-6},\qquad
 \langle v,b'(z)v\rangle\le-\kappa\|v\|^2\quad(Pv=v)
 \tag{1}
$$
对任意全场 $z$ 有效，$\kappa>0$ 与 $R$ 无关。按 [D-B10](../../fn_field_B10_explicit_shell_scope/REPORT_ZH.md)，$\tau\ge-1$ 且 $w/R\le1/25000$ 足够。仅讨论充分大 $R$。记 $\mathcal G$ 为截至零时的 $(I-P)\psi$ 全部连续历史。

对任意 $\mathcal G$ 可测选定的实标量 $F(x)$，在末端 $x=P\psi_0$ 上一致 1-Lipschitz，先减去 $F(0)$。写 $Z=F(x)-E[F(x)\mid\mathcal G]$。则对每个固定 $1\le p<\infty$ 及 $A>0$，
$$
 \|Z\|_{L^p(\mathbb P)}\le C_p\sigma,\qquad
 \mathbb P(|Z|>C_A\sigma\ell)\le e^{-A\ell^2}.                  \tag{2}
$$
每一项指定的测试都适用。不同测试的常数相同，不对看到 $x$ 后选的方向同时取上确界。该结论允许约 $R^2 w$ 个隐藏模。物理径向宽度 $w/R$ 仍趋于零。

## 2　尺度和好事件

置
$$
 n=\operatorname{rank}P,\quad B=R^{1/4}w^{1/2},\quad
 d_*=(w/R)^{1/2},\quad l=B^{-2}.
$$
有 $n\le C R^2 w,\ \sigma\sqrt n\le C d_*$。对每个壳向量 $v$，
$$
 \|v\|_4+\|Dv\|_4\le C B\|v\|,\qquad
 \|v\|_\infty\le C\sqrt n\|v\|.                                \tag{3}
$$
把频率按八个卦限分开，每块两个频率的和 $k$ 满足 $|k|\gtrsim R$。同一和的有序分解数至多 $C R w^2$，因为单位格加厚后两定心球壳交的体元为 $2\pi rs\,dr\,ds/|k|$，两半径的区间长度皆为 $O(w)$。对每块平方卷积逐和用 Cauchy 即得第一式。第二式用 Fourier 基平方和。

采用 R2 §3 的辅助律。$T=\ell^4,\ J=\lceil TR^{64}\rceil,\ h=T/J,\ t_j=-T+jh,\ \omega_j=e^{t_j/\ell}$。辅助路径在每格用左端点截帽漂移 $b_R$，保留原初态、更早历史以及连续噪声。这里 $h$ 仅为证明网格。单条轨道全场记为 $z_j$，噪声增量为 $Z_j=z_{j+1}-z_j-h b_R(z_j)$。分节点为长度在 $[l/2,2l]$ 的不重叠时间段，段端点记为 $[a,b]$。

以下单轨道好事件在辅助律下失败概率至多 $e^{-c_1\ell^4}$，固定 $c_1>0$。所有节点满足 $\|z_j\|_4\le C$，漂移截帽不触发。对两条共用低历史的好轨道 $y,z$，
$$
 \max_j\|y_j-z_j\|\le C d_* .                                   \tag{4}
$$
具体地，真律四次势尾和 R2 §3 的停止换测度不依赖 $P$，见上次倾斜文 §2。对同一低路径 $L$ 从 $-2T$ 零值启动 $\dot a=P b(L+a)$，真滤波误差 $e=P\psi-a$ 按同文式 (9) 的证明有
$$
 (E\|e_s\|^p)^{2/p}
 \le e^{-2\kappa(s+2T)}(E\|e_{-2T}\|^p)^{2/p}
    +\sigma^2(n+p-2)/(2\kappa).
$$
取 $p=2\lceil\ell^6\rceil$，径向尾控制初矩，$s\ge-T$ 时右端至多 $C d_*^2$。在充分大常数倍 $d_*$ 处 Markov，节点并界并用停下的似然二矩转至辅助律。两条都满足该界即有 (4)。其余好事件在下一节构造。

## 3　单条轨道的噪声，保留二次变差和四范

令 $C_z(v,u)=-3c\,zvu+g\,Dv\cdot Du$。对各段每一前缀 $a\le k\le b$ 定义
$$
 U_k(v,u)=\sum_{a\le j<k}\langle Z_j,C_{z_j}(v,u)\rangle,\qquad
 N_k(v,u,r)=\sum_{a\le j<k}\langle Z_j,vur\rangle .
$$
配对中自动使用原球投影。下式对全部壳向量同时成立，故容许事后代入轨道差：
$$
\begin{split}
 |U_k(v,v)| &\le C\ell^3 d_*\,\|v\|
    \left(l\|v\|^2+\sum_{a\le j<k}h\|z_jv\|^2\right)^{1/2},\\
 |N_k(v,v,v)| &\le C\ell^3 d_* \sqrt l\,\|v\|\|v\|_4^2.         \tag{5}
\end{split}
$$

**带自身方差的矩阵界。** 把 $U$ 写为对称矩阵鞅，在格内以相同系数连续插值。四范超出规定常数时该步系数置零。设 $M_{ji}$ 在实正交基 $e_i$ 上由 $\langle u,M_{ji}v\rangle=\sigma\langle e_i,C_{z_j}(v,u)\rangle$ 给出，$A_k=\sum_{a\le j<k}h\sum_i M_{ji}^2$。沿 R2 (11) 的 Parseval 计算有
$$
 v^\top A_k v\le C d_*^2
 \left(l\|v\|^2+\sum_{a\le j<k}h\|z_j v\|^2\right).
$$
此步只在四范好集去掉置零。对确定 $\theta>0$ 和两个符号，
$$
 E\operatorname{tr}\exp(\pm\theta U_k-\theta^2 A_k/2)\le n .
$$
事实上在指数内矩阵的当前本征基计算迹指数的 Itô 漂移，二阶差商 $\int_0^1e^{(1-r)x_i+rx_j}dr\le(e^{x_i}+e^{x_j})/2$，恰被 $-\theta^2\,dA/2$ 的项控制。先局部化，再用非负性。故
$\pm U_k\preceq \theta A_k/2+\ell^6 I/\theta$
的失败概率至多 $n e^{-\ell^6}$。在 $[R^{-10},R^{10}]$ 取二倍网并界。对每单位 $v$，上括号在 $[l,C lB^2]$ 内，由 (3) 与轨道好事件即得。于是可事后选与 $\ell^3$ 除以 $d_*$ 和括号平方根同阶的网点，得到 (5) 第一式。

**按四范半径分层。** 取 $m$ 为从 1 到不小于 $CB$ 的首个二次幂之间各二次幂。在 $\|v\|\le1,\|v\|_4\le m$ 上，高斯过程 $N_k(v,v,v)$ 在点 $v,u$ 的增量标准差至多 $C\sigma\sqrt l\,m^2\|v-u\|_\infty$。空间上确界半径 $t$ 的网可取在该集合内，且
$$
 \log \mathcal N(t)\le C+C n\ell/t^2 .
$$
确实在壳上取标准高斯向量，按 $O(R^3)$ 个空间网点与 Bernstein，其空间上确界中位数至多 $C\sqrt{n\ell}$。缩放到半径 $t/3$ 球质量至少一半，用对称性平移到任一二范单位球中点，质量至少为 $\frac12 e^{-C n\ell/t^2}$。极大分离集的小球互不相交。空壳情形直接略过。

从 $t_0=C\sqrt n$ 的零点网二分到 $t_K\le R^{-6}$。高斯尾及并界给每层相邻近点差至多
$$
 C\sigma\sqrt l\,m^2 t_{i-1}\left(\ell^3+\sqrt{n\ell}/t_i\right)
$$
除 $O(e^{-c_2\ell^6})$ 异常外。链长 $O(\ell)$，首项几何求和，第二项逐层相加。最后残差用 $\|\sum_{a\le j<k}Z_j\|\le C\sqrt l$ 的全场高斯尾与 $C\sqrt l\,m^2 t_K$ 估计。再对各前缀和各层 $m$ 并界，对单位 $v$ 取 $m\le2\|v\|_4$ 后齐次化，得 (5) 第二式。两条轨道尚未配对，未对已经条件化的噪声使用独立性。

由 (3)、(5)、实对称多线性极化，还得到
$$
 \|U_k\|_{\rm op}\le C\ell^3 d_* \sqrt l B,\qquad
 \|N_k\|_{\rm op}\le C\ell^3 d_* \sqrt l B^2.                     \tag{6}
$$
这里只有在段内变差项才使用 (6)。若连段端点也使用 (6)，下文的增长宽度无法直接得到。

## 4　轨道差和段端点

对共低历史的好轨道对令 $d_j=y_j-z_j=Pd_j,\ \dot d_j=(d_{j+1}-d_j)/h,\ B_j=b(y_j)-b(z_j),\ D_j^0=\dot d_j-B_j$。记
$$
 E_0=\sum_{j<J}h\omega_j\|D_j^0\|^2,\quad E=E_0+\omega_0\|d_0\|^2.
$$
R2 (6) 的割线耗散与 (1) 给出
$$
 \max_j\omega_j\|d_j\|^2+
 \sum_{j<J}h\omega_j(\|d_j\|^2+\|y_jd_j\|^2+\|z_jd_j\|^2)\le CE,\qquad
 \sum_{j<J}h\omega_j\|\dot d_j\|^2\le CB^2E.                    \tag{7}
$$
第一式按 R2 (13)，对 $\|d_j\|^2$ 作差，$O(1/\ell)$ 权误差和 $O(hR^{10})$ 的平方步误差可吸收。第二式用 $\dot d_j=P(D_j^0+B_j)$，壳单位向量配 $B_j$ 的三次差时，(3) 与轨道四范给出 $CB(\|y_jd_j\|+\|z_jd_j\|)$，主动差亦至多 $CB\|d_j\|$，因为全场 $\|Dy_j\|_4\le C\|y_j\|_4$ 可用光滑扩频乘子。由 (7)，加权总变差
$$
 \sum_{j<J}\omega_j(\|d_j\|+\|d_{j+1}\|)\|d_{j+1}-d_j\|
 +\sum_{j<J}(\omega_{j+1}-\omega_j)\|d_{j+1}\|^2\le C B E .       \tag{8}
$$

每段用最后左端点 $v=d_{b-1}$ 代表，$j\in[a,b)$ 时记 $v_j=v$。由段内 Cauchy 和 (7)，各段权相差有界，
$$
 \sum_j h\omega_j\|v_j-d_j\|^2\le C l^2 B^2 E=C B^{-2}E .
$$
于是
$$
 \sum_jh\omega_j(\|v_j\|^2+\|z_j v_j\|^2+\|y_j v_j\|^2+\|v_j\|_4^4)
 \le CE .                                                        \tag{9}
$$
乘场误差由 $CB^2$ 乘上行支付。四范部分先用 $d_j^2=(y_j-z_j)d_j$ 与 (7)，再用
$\|v_j-d_j\|_4^4\le C B^4d_*^2\|v_j-d_j\|^2$
及 $B d_*=R^{-1/4} w\le\ell^{-6}$。这一步同时使用耗散和两条轨道的共同无噪预测。

## 5　恢复后验作用量

令 $S(z)=(2\sigma^2 h)^{-1}\sum_{j<J}\|Z_j(z)\|^2$，导数只对 $Pz_1,\ldots,Pz_J$。定义
$$
 \mathcal D=\sigma^2\sum_{j=1}^J\omega_j
 \langle d_j,\nabla_j S(y)-\nabla_j S(z)\rangle .
$$
R2 (16) 保持原样。暂时补上第 0 点变分，
$$
\begin{split}
 \mathcal D^+={}&E_0+\sum_{j<J}(\omega_{j+1}-\omega_j)
                  \langle D_j^0,d_{j+1}\rangle\\
 &-\sum_{j<J}\omega_j\langle Z_j(y), C_{y_j}(d_j,d_j)+c d_j^3\rangle\\
 &-\sum_{j<J}\omega_j\langle Z_j(z), C_{z_j}(d_j,d_j)-c d_j^3\rangle .
\end{split}                                                     \tag{10}
$$
权差项至多 $CE/\ell$。其余每条噪声和按段 Abel 求和。以双线性为例，单段为
$$
 \omega_{b-1}U_b(v,v)
 -\sum_{j=a}^{b-2}[\omega_{j+1}U_{j+1}(d_{j+1},d_{j+1})
                   -\omega_jU_{j+1}(d_j,d_j)] .
$$
第二组用 (6)、(8)，总费用至多 $C\ell^3d_* \sqrt l\,B^2 E$。三线性变差多一因子 $B d_*$，由 (4)、(6) 逐槽替换得到。

所有段的端点和分别用 (5)，对段作 Cauchy。第一种因子是
$\left(\sum_{\rm 段}\omega_{b-1}\|v\|^2\right)^{1/2}\le C(E/l)^{1/2}$。
第二种因子分别是
$$
 \left(\sum_{\rm 段}\omega_{b-1}
 [l\|v\|^2+\sum_{a\le j<b}h\|z_jv\|^2]\right)^{1/2},
 \qquad
 \left(\sum_{\rm 段}\omega_{b-1}l\|v\|_4^4\right)^{1/2},
$$
均由 (9) 控制在 $C\sqrt E$。故两种端点各至多 $C\ell^3 d_* E/\sqrt l$。代 $l=B^{-2}$，总噪声误差为
$$
 \le C\ell^3 (d_* B+d_*^2 B^2) E\le C\ell^{-3} E .               \tag{11}
$$
删去第 0 点变分至多 $C R^{70} e^{-\ell^3}$，按 R2 §6 的截帽多项式界。最后用原 $\kappa$ 对带权平方差再求和一次，保留
$2\langle d_j,D_j^0\rangle\le2\kappa\|d_j\|^2+\|D_j^0\|^2/(2\kappa)$，
得
$\|d_J\|^2\le(2\kappa)^{-1}E_0+\omega_0\|d_0\|^2+C(hB^2+\ell^{-1})E$。
因此
$$
 \mathcal D\ge 2\kappa(1-C/\ell)\|d_J\|^2-C R^{70}e^{-\ell^3}.
                                                                    \tag{12}
$$

## 6　回到真实低历史

(12) 及单轨道坏概率正是 [有界指数倾斜文](../../TIRG_Phase03_Agent3_Joint/mean/tilt.md) (32) 的输入。其 §3 逐项适用。具体地，给定粗低历史后，对中心在条件中位数、单位为 $\sigma$、截在 $\pm L\ell$ 的变量 $Y$ 作归一化倾斜 $e^{tY}/E_{\mathbb Q}[e^{tY}\mid\mathcal G]$，$|t|\le L'\ell$。按 R2 §7 将两初态各自按后验抽取，再同步耦合内部网格的梯度扩散。因两边际不变，$e^{2LL'\ell^2}$ 乘坏概率仍可忽略，(12) 对任意低事件上乘指标后保留。时间平均给出中心化条件对数矩母函数至多 $t^2/[4\kappa(1-C/\ell)]+1$，对指定 $t$ 只损失 $e^{-c_3\ell^4}$ 的低历史。取 $t=\pm1$ 控制中位数到均值的平移，再取 $\pm C_A\ell$ 并把截断高度取得更大。停下的似然二矩、真场径向尾和条件 Jensen 允许换回真律、换回真条件中心，得 (2) 第二式。

第一式直接用 R2 §§7–8 的多项式倾斜。对辅助条件中心化 $A_0=F-E_{\mathbb Q}[F\mid\mathcal G]$，取 $f=1+(A_{0,+}/\sigma)^r$，$r\ge3$ 为奇数。两边际密度分别是 $f$ 和 $E_{\mathbb Q}[f\mid\mathcal G]$，各固定阶矩至多多项式。辅助梯度扩散的同步差能量导数由 (12) 与 $\|\nabla\log f\|\le r/\sigma$ 界定。时间平均后得到
$E_{\mathbb Q}(A_{0,+}/\sigma)^{r+1}\le C_r E_{\mathbb Q} f$，
吸收低阶项并取负号，得全部固定阶。R2 (8) 换测度使用二倍阶，截帽例外仍可忽略。此处新秩依然至多 $O(R^3)$，所有使用的多项式费用有效。整个推导没有把低历史条件律当作冻结低场的 Gibbs 律。
