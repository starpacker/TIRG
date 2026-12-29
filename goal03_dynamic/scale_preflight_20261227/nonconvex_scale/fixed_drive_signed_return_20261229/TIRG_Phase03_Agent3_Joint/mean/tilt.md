# 接入 6352a3c · 薄壳后验的对数偏差及带噪电影增益

专项分支 [ROUND2_ZH.md](https://github.com/starpacker/TIRG/blob/6352a3cbe4609d9a0279da88e6df473e10a11847/reports/TIRG_BOUNTY_D-B02_worker/ROUND2_ZH.md) 的同步耦合给出了比本包独立脉冲法更强的固定阶方向矩。以下沿用其第 3–7 节的构造，给出**有界指数倾斜**的增强，随后代入 [原带噪电影](noisy.md)。本节明确依赖该分支的两轨道耗散证明，不以本包较弱的各向异性结论替换它。使用专项文的物理时间和物理场坐标，$x=H/\sqrt R,\ q=2/R^3,\ \ell=\log(eR)$。壳为固定宽度最外层的成对 Fourier 模，$n=O(R^2)$，质量有界，物理高 Jacobian 对所有基点有固定收缩裕量 $\kappa>0$。所需真临界质量族仍须独立落窗。

## 1. 结论

给定预设 $A>0$，原物理真稳态前向臂上任意由连续低历史 $\mathcal L$ 选定、对壳端点一致 1-Lipschitz 的实函数 $F$ 都有
$$
 \mathbb P\{|F-E[F\mid\mathcal L]|>C_A\sqrt q\,\ell\}
 \le e^{-A\ell^2}.                                                \tag{31}
$$
约定减去 $F(\mathcal L,0)$。常数不依赖函数。对每一个指定函数可用，不能对看过实际隐藏场才选出的方向同时取上确界。固定阶矩本身不足以推出 (31)，以下把罕见事件费用保留至指数倾斜之后。

## 2. 加强单轨道坏集

取辅助窗 $T=\ell^4$，辅助网格步长 $h=T/\lceil TR^{64}\rceil$，权 $w(t)=e^{t/\ell}$，壳噪声系数 $\sqrt q$。这里 $h$ 只是证明网格。沿用专项文的符号 $\mathbb Q$ 表示网格辅助律，初始以前的低历史和原联合初值一起保留。给出对其中好事件的逐项核查，使单轨道坏概率至多 $e^{-\ell^4}$，在乘 $e^{C\ell^2}$ 及任意固定多项式后仍可用。

1. [公共比较第 5 节](README.md) 给出真实四次势的固定高度指数尾，也给出所有网格点的径向控制。格内 Brownian 坐标和截停漂移的增量在 $h^{1/4}$ 水平的失败概率小于 $e^{-cR^3}$，用分量水平 $h^{1/4}/(C R^{3/2})$ 并界即可。停下的似然对数鞅括号至多 $C T R^{13}h^{1/2}$，故两律的停下密度都有二矩常数界，双向 Cauchy 传递事件，不需要给未截停似然作全局估计。
2. 对专项文式 (9) 的共同低路径无噪预测，从 $-2T$ 零值启动。误差 $e$ 的矩不等式
$$
 (E\|e_s\|^p)^{2/p}\le e^{-2\kappa(s+2T)}
 (E\|e_{-2T}\|^p)^{2/p}+q(n+p-2)/(2\kappa)
$$
取偶数 $p=2\lceil\ell^6\rceil$。由径向尾初矩有界，$s\ge -T$ 时右端 $O(R^{-1})$，在 $R^{-1/2+1/100}$ 上并界得到所需余量。过去的低路径仅作为预测的初始信息。
3. 专项文式 (10) 的双线性矩阵鞅在该阈值已有 $C R^C\exp(-cR^{2/100})$ 上界。三线性链中把每层的额外 $\log R$ 换成 $\ell^3$，每层失败概率降到 $C e^{-c\ell^6}$。因各层尺度 $t_j$ 几何递减且 $t_0=O(R)$，额外求和从对数幂变为另一固定对数幂，仍被式 (10) 的 $R^{1/100}$ 覆盖。前缀高斯向量的二范用 $O(R^3)$ 维标准高斯尾。所有并界只涉及多项式个前缀和 $O(\log R)$ 层。

因此对同低历史、各自好的两轨道，由专项文 (13)–(17)、(24) 有
$$
 \mathcal D\ge\gamma_R\|d_J\|^2-\epsilon_R,\qquad
 \gamma_R=2\kappa(1-C/\ell),\quad
 \epsilon_R\le C R^{C}e^{-\ell^3}.                             \tag{32}
$$
这里 $d_j$ 是两轨道壳差，$\mathcal D=q\sum_{j=1}^J w_j d_j\cdot(\nabla_j S(y)-\nabla_j S(z))$，$S$ 为完整高低转移高斯作用量。初高态不是两侧共享的已知量，首格误差由 $w(-T)$ 付。$T$ 的增加没有改变 (13)–(17) 的幂，各段费用用全段带权能量求和。该下界只在两条各自好的路径上使用。


## 3. 以条件中位数为截断中心

在辅助律下令 $m_*$ 为给定 $\mathcal L$ 后 $F$ 的一个可测中位数，记
$$
 Y=\operatorname{clip}\big((F-m_*)/\sqrt q,\,-L\ell,L\ell\big),\qquad
 f_t=\frac{e^{tY}}{E_{\mathbb Q}[e^{tY}\mid\mathcal L]},\quad |t|\le L'\ell .
$$
$L,L'$ 是任意预先固定常数。$f_t\le e^{2LL'\ell^2}$，末端对数梯度至多 $|t|/\sqrt q$。利用对壳坐标的光滑卷积先证明下式再一致逼近，故不要求中位数随历史光滑。**归一化在每条低历史上做**，这样倾斜和原边际的低历史仍完全相同。

用专项文 (19) 在各自抽取的初高态下作条件同步耦合，第一边际 $f_t\,d\mathbb Q$，第二边际 $d\mathbb Q$。对任意低历史事件 $E$，记 $p=\mathbb Q(E)$，$X_u$ 为该耦合下 $1_E\|d_J\|$ 在辅助时间 $[0,u]$ 上的期望平均。两边际固定，$f_t$ 有上述幅度界，故 (32) 在期望中的坏集费用至多 $\eta_R=e^{-c\ell^4}$。确实辅助过程在原网格时间的各固定矩和 $\mathcal D$ 只花多项式，来自截帽、网格和初值，使用边际 Cauchy 即可。好集的首格误差可乘 $p$。以 $1_E$ 乘专项文 (21) 第一行并积分，令 $\mathcal H_0=(q/2)\sum w_j\|d_j(0)\|^2$，
$$
 \gamma_R X_u^2\le p\left(\sqrt q\,|t|X_u+
        p\epsilon_R+\eta_R+E_* \mathcal H_0/u\right).
$$
令 $u\to\infty$，两边际差测试 $Y$ 得
$$
 \left|E_{\mathbb Q}[1_E(f_t-1)Y]\right|
 \le p\,|t|/\gamma_R+C p\sqrt{\epsilon_R/q}+C\sqrt{\eta_R/q}.
$$
左边是条件对数矩母函数减去线性项后的导数在 $E$ 上的积分。由 0 积分到 $t$，
$$
 E_{\mathbb Q}\!\left[1_E\log E_{\mathbb Q}
  [e^{t(Y-E_{\mathbb Q}[Y\mid\mathcal L])}\mid\mathcal L]\right]
 \le p(t^2/(2\gamma_R)+o(1))+e^{-c'\ell^4}.
$$
此处 $o(1)$ 对上述 $t$ 一致。故对任一指定 $t$，除 $e^{-c''\ell^4}$ 的低历史外，条件对数矩母函数至多 $t^2/(2\gamma_R)+1$，取超界事件自身为 $E$ 即得。

在 $t=\pm1$ 用中位数为零且正负半轴各有至少一半质量，推出 $|E_{\mathbb Q}(Y\mid\mathcal L)|\le C$。再取 $t=\pm\kappa B\ell$，$L>B$，$L'\ge\kappa B$，由 Chernoff 得 $|F-m_*|>B\ell\sqrt q$ 的辅助律概率至多 $2e^{-c_\kappa B^2\ell^2}+C e^{-c''\ell^4}$。截断未改变该事件。依所需 $A$ 预先选大 $B$ 即可。用第 2 节的停下似然二矩转回真实律，将 $m_*$ 截到 $[-R,R]$ 以控制坏集矩，真场 $|F|\le\|x\|$ 超截帽概率可忽略。在真律下对超阈部分的绝对值取低历史条件期望，再用 Markov，付一次 Cauchy 损失即可换成真正的条件中心。这证明 (31)。

## 4. 交给原观测 cut

在 [原观测替换式 (27)–(30)](noisy.md) 的同一记号下，物理量 $Q=x^\top M x+(a/\sqrt R)^\top x$。径向指数尾允许把 $x$ 先投影到大常数球，低历史系数 $a/\sqrt R$ 也先截到大常数球。夹掉的部分在任意固定矩下为指数小，由 Jensen 对条件中心同样成立。截后函数为常数 Lipschitz。于是 (27) 可用
$$
                  b=C_A\ell R^{-3/2}
$$
代替其阈值。对仅有中心二次的 $\delta^\top M\delta$，$\delta=x-\pi x$，由原高阶中心矩先投影到半径 $C R^{-1/2}$ 的球，Lipschitz 常数再小 $R^{-1/2}$，故可用 $b=C_A\ell R^{-2}$。这里的 $b$ 控制减去自身条件均值的涨落。

完全相同的截断、条件收缩和鞅证明给出
$$
 \begin{array}{c|cc}
 & \text{普通二次或低高交叉}&\text{中心二次}\\ \hline
 (28),(30) & O(p_B J_B\,\ell R^{-3/2})&O(p_B J_B\,\ell R^{-2})\\
 (29)&O(J_B^2\,\ell^2 R^{-3})&O(J_B^2\,\ell^2 R^{-4})
 \end{array}
$$
每项另加任意多项式小的绝对误差。可按已知的真实测量曝光次序使用，未对被观测滤波器作 Gaussian 假设。原低历史之间的 $Q_0$ 项没有此界。专项分支 [GAIN_ZH.md](https://github.com/starpacker/TIRG/blob/6352a3cbe4609d9a0279da88e6df473e10a11847/reports/TIRG_BOUNTY_D-B02_worker/GAIN_ZH.md) 的工程停止增益是另一个对象，不能将上表按时间求导得到它。
