# 同时抹掉整个第一壳，固定长度的剩余场历史仍把误差限定在热尺度

原 M1 的**无条件有限窗结果**。保持零外场、真实固定驱动 $a=.18\sqrt3$、尖球、$0\le\beta\le.234$，空间为概率 Haar 测度，$D=1/V=R^{-3}$。任取共轭闭合的模集合 $B\subset\{|k|\le.15\}$，$n=|B|\ge1$ 也是实维数。令 $N=\max(n,|B+B|)\le n^2$，对完整长波球有 $N\le C n$。置
$$
 L=P_B,\quad H=P-L,\qquad x=LX,\quad Y=HX,\qquad
 \mathcal Y_h=\sigma(Y_s:-h\le s\le0).
$$
这里 $P$ 是整个原球，原场 $X$ 由真实不变律启动。**删去所有这些坐标的全部历史**，只看剩余场的连续记录，不给被删初态、驱动噪声或未来。则有绝对常数 $c,c_*,C>0$，对充分大盒，$N\le c_*\log V$，$0<h\le1$，
$$
 \boxed{\qquad
 \frac cV I_B\ \preceq\ E\operatorname{Cov}(x_0\mid\mathcal Y_h)\
        \preceq\frac{e^{CN}}{Vh}I_B .\qquad}                        \tag{1}
$$
左端即使给出剩余场的**双边无限历史**也成立。对任意固定 $n,h$，两侧同阶。特别可一次抹掉零模和六个实第一壳坐标，不再需要在壳内交替保留两列。此处用连续历史，和[单份快照](../collective/ERASURE_ZH.md)的信息不同。这里既没有场的四矩比假设，也没有慢率、谱集中、相唯一或热力学极限假设。以下给出显式因果估计器。

## 1. 把长波写入高频漂移的两个不同位置

记 $S$ 是原球中 $.55<|k|<.65$ 的正交投影。取 $E_B$ 为 $B$ 张成的实空间，$E_2$ 为 $B+B$ 张成的实空间，维数 $m\le n^2$。对 $\alpha\in E_B,\gamma\in E_2$ 定义**由剩余场给定**的实线性算子
$$
 \mathcal A_Y(\alpha,\gamma)
   = S\big[-Y^2\alpha/6-Y\gamma/6+2a\nabla Y\cdot\nabla\alpha\big].
$$
由于 $3\cdot.15<.55$，被删块的三次自乘、梯度平方、线性项在 $S$ 中都严格为零。因此恰有
$$
 dZ_t:=S(dY_t-b(Y_t)dt)
   =\mathcal A_{Y_t}(x_t,x_t^2)dt+\sqrt{2D}\,S dW_t .               \tag{2}
$$
$Z$ 为观测积分，$b(Y)$ 取原全场漂移在被删块置零后的值。$x^2$ 是整个空间乘积，包含全部差频与和频。反演时将这组乘积系数作为单独的未知量，无需分支求根。

### 热浴给出的同时可辨识性

存在 $C_0,c_*>0$，在上述秩和体积范围，任一固定稳态时刻均有
$$
 \Pr_\mu\{\sigma_{\min}(\mathcal A_Y)<e^{-C_0 N}\}
              \le e^{-\sqrt V}.                                  \tag{3}
$$
下界对看完整份场后选择的实系数也同时成立。这里需要处理次数相同而分拆不同的列。只用 $SX^2,SX$ 的两列标量结论不足以证明 (3)。

**证明。** 使用[原热环平移与有限时浓缩](https://github.com/starpacker/TIRG/blob/06673cf582914e4674a14a7e2ea4f3b54862b884/final_20261231/ANALYTIC_ASSIST/new_invariant/THERMAL_GRAM_ZH.md)的两项工具。以下先从任意确定初值运行原系统两单位时间，记终态律为 $\rho$。取 $0\le t\le1$ 为非零光滑实偶径向乘子，紧支撑于 $S$ 内，$T$ 表示此乘子。取径向光滑非负函数 $\xi$ 紧支撑于 $.18<|k|<.96$，在 $.22<|k|<.94$ 严格正。用
$$
 w_y(u)=D\sum_k \xi(k)e^{ik\cdot(u-y)} .
$$
$Hw_y=w_y$。上引平移熵估计对这种 $\xi$ 原样成立，因为只需 $\|w_y\|^2+\|\nabla w_y\|^2\le CD$，场和一阶导数上确界有界，且 $w_y$ 只作空间平移。明确地，
$$
 \int\big[\operatorname{Ent}(\rho_{+,y}\mid\rho)+
           \operatorname{Ent}(\rho_{-,y}\mid\rho)\big]dy\le C,       \tag{4}
$$
$\rho_{\pm,y}$ 是终态加减 $w_y$ 的律。沿末单位时段线性加入位移，漂移代价按 $y$ 平均至多 $C D^{-1}D(1+\int_1^2 E\int X_s^4\,ds)$，正时间矩界一致。另一工具是终态关于初值给定后的热噪声具有 $C\sqrt D$ 的 Cameron–Martin Lipschitz 界。因此终态 $K_0$-Lipschitz 标量函数偏离均值 $\eta$ 的概率至多 $2e^{-cV\eta^2/K_0^2}$。特别地除 $e^{-cV}$ 概率外，$\|X\|\le M$，$M$ 绝对固定。

将 $\mathcal A_Y$ 中 $S$ 换成 $T$，记作 $\mathcal T_Y$。对固定单位 $(\alpha,\gamma)$ 令 $F(X,y)=\mathcal T_Y(\alpha,\gamma)(y)$。对两个移位的二次差分为
$$
 F(X+w_y,y)+F(X-w_y,y)-2F(X,y)=-T(\alpha w_y^2)(y)/3 .
$$
主动项和整个未知平方列都被消去。若只取 $\gamma$ 列，则一次差分恰为 $-T(\gamma w_y)(y)/6$。两者右端去掉常数系数后，分别是作用在 $\alpha,\gamma$ 上的 Fourier 乘子，符号为
$$
 D^2\sum_{k,j}\xi(k)\xi(j)t(k+j+p),\qquad
 D\sum_k\xi(k)t(k+p).
$$
第一式在 $|p|\le.15$、第二式在 $|p|\le.30$ 上一致夹在正的绝对常数间。连续积分严格正，因为第二式的热环平移后半径在 $(.25,.95)$ 内并总有开子集落入 $\xi>0$，第一式可让两个长度约 $.6$ 的向量合成所需的和。紧性及光滑 Riemann 和给一致性。

若第一列输入 $\|\alpha\|>0$，该二次差分的二范数至少为 $c\|\alpha\|$，上确界至多 $C\sqrt n\|\alpha\|$。故在测度至少 $c/n$ 的点上，绝对值至少为 $c\|\alpha\|$。由 (4)，其中至少一半点的平移熵不超过 $Cn$。在每个这样的点，三种终态中的一种有概率至少 $1/3$ 使 $|F|\ge c'\|\alpha\|$。用事件的二点相对熵界还原至 $\rho$，该概率至少 $e^{-Cn}$。于是
$$
 E_\rho\int \min(1,|F|)\,dy\ge e^{-Cn}\|\alpha\|.
$$
对于单独的 $\gamma$ 列，同一论证先给 $e^{-C m}\|\gamma\|$。当 $\|\alpha\|$ 极小时，第一列的期望一范数至多 $C\sqrt n\|\alpha\|$，由 $T$ 的一致一范数核界、$\|\alpha\|_\infty+\|\nabla\alpha\|_\infty\le C\sqrt n\|\alpha\|$ 和场二矩得到。故先用单独的 $\gamma$ 估计处理 $\|\alpha\|\le e^{-C' N}$，其余用二次差分。适当选取 $C'$ 后对整个单位球面均有
$$
 E_\rho\int\min(1,|F|)\,dy\ge e^{-C'' N}.                           \tag{5}
$$

在 $\|X\|\le M$ 球上该截断积分关于 $X$ 是 $C_M\sqrt N$-Lipschitz，关于单位输入也是 $C_M\sqrt N$-Lipschitz。前者对平方场差用空间 Cauchy，后者用同一估计并注意 $\|\gamma\|_\infty\le\sqrt m\|\gamma\|$。用同常数延拓并截到 $[0,1]$，均值只损失 $e^{-cV}$。对输入球面取间距 $e^{-C'''N}$ 的网，网大小至多 $\exp(C N^2)$。取 $C'''$ 充分大，按有限时浓缩和并集界，失败概率至多
$$
 e^{-cV}+\exp(C N^2-cV e^{-C_1 N})\le e^{-\sqrt V}
$$
对充分小的绝对常数 $c_*$ 成立。成功事件上整个输入球面的截断积分都至少为 $e^{-C_0 N}$，而该积分不超过 $\|\mathcal A_Y(\alpha,\gamma)\|$。最后对初态按 $\mu$ 平均即得 (3)。证明只在各固定时刻使用浓缩，不要求整条连续路径每个时刻都良态。

## 2. 有限时因果估计器

把时间平移至 $[0,h]$。记 $g_t$ 为 (3) 中良态的指示函数。令 $J_t$ 在良态取 $\mathcal A_{Y_t}$ 的 Moore–Penrose 左逆的第一块，在其余时刻取零。它只用当前剩余场，$\|J_t\|_{\rm op}\le e^{C_0 N}$，并且
$$
                  J_t dZ_t=g_t x_t\,dt+\sqrt{2D}J_t S\,dW_t .
$$
用连续场的可预测版本作 Itô 积分。可在原滤过中定义，再由可见半鞅积分的简单过程逼近得到其对观测的可测性。取 $\lambda_t=1/(t+D)$，由 $\hat x_0=0$ 启动
$$
 d\hat x_t=L b(Y_t+\hat x_t)\,dt+
               \lambda_t(J_t dZ_t-\hat x_t\,dt).                   \tag{6}
$$
该时间起点的零初值只是估计器的内部变量。稳态 $x_0$ 无需已知。将可见随机积分扣除后是局部 Lipschitz 常微分方程，有限时无爆炸亦由下面的停时估计得到。

设 $e=x-\hat x$，$K=-\Delta$，$M_0=(I-.12K)^{-1}$。由[R153 割线度量](https://github.com/starpacker/TIRG/blob/9d95687a538293ae51cdd1ea1bcab27d576c8dd6/final_20261231/ROUND_153_SIGN_CONTROLLED_LOW_SCHUR/REPORT.md)和 $L$ 与 $M_0$ 对易，逐态
$$
 \langle M_0 e,L[b(X)-b(Y+\hat x)]\rangle\le\beta\|e\|_{M_0}^2 .
$$
这一步保留了全部低频非线性和主动驱动。误差漂移另有 $-\lambda_t e+\lambda_t(1-g_t)x_t$，噪声是 $\sqrt{2D}(L-\lambda_t J_t S)dW_t$。对 $A(t)=E\|e\|_{M_0}^2$ 用 Itô 和 Young，有
$$
 A'(t)\le(2\beta+1-2\lambda_t) A(t)
      + C\lambda_t^2 E[(1-g_t)\|x_t\|^2]
      +CD n(1+\lambda_t^2 e^{2C_0 N}).
$$
由 (3) 及稳态四矩，例外期望至多 $C e^{-\sqrt V/2}$。上式可先在停时前乘下述积分因子再取期望并去停。乘 $(t+D)^2 e^{-(2\beta+1)t}$，用 $A(0)\le C$，得
$$
 A(h)\le C\frac{D^2+D e^{CN}h}{(h+D)^2}
     \le \frac{e^{C' N}D}{h+D}.                                     \tag{7}
$$
由于初态误差乘的因子为 $D^2$，固定窗口就够。条件均方最优性证明 (1) 上界，实际上 (7) 已控制误差迹。取增益时用的是已知体积，没有输入任何真实低频振幅。若只需 $h=1$ 的结果，估计器也可在每个时刻用最近一单位记录重复启动。

## 3. 完整历史也不能消除原热宽度

以下给出略强的下界。对任意确定单位实向量 $v\in E_B$，固定光滑时间函数 $\phi$ 紧支于 $(-1,1)$、$\phi(0)=1$。沿原过程做确定状态变分 $\delta X_t=\phi(t)v$，相应 Brownian 控制和得分为
$$
 p_t=\frac{\phi'(t)v-\phi(t)Db(X_t)v}{\sqrt{2D}},\qquad
 Z_*=\int_{-1}^1\langle p_t,dW_t\rangle .
$$
从 $-1$ 以前到 $1$ 以后变分为零，且所有 $Y$ 的变分全为零。因此对 $F=\langle v,x_0\rangle$ 和任意平方可积的整个 $Y$ 历史函数 $H_*$，
$$
 E[(F-H_*) Z_*]=1 .
$$
先用有限光滑柱函数，按[原热平移分部](https://github.com/starpacker/TIRG/blob/06673cf582914e4674a14a7e2ea4f3b54862b884/final_20261231/ANALYTIC_ASSIST/new_invariant/GRAM_INVERSE_ZH.md)的适应控制公式，再用二范数稠密性。无需给定全历史后的驱动仍为 Brownian。由平移不变性，
$$
 E\|X^2 v\|^2=E\int X^4,\qquad
 E\|\nabla X\cdot\nabla v\|^2\le E\|\nabla X\|^2\|\nabla v\|^2 .
$$
故 $E\|Db(X)v\|^2\le C$，$E Z_*^2\le CV$，常数对 $n,v$ 一致。用 Cauchy 即得 (1) 左端。

## 4. 临界含义

固定 $h\in(0,1]$，对每个时刻平移同一段因果规则，得平稳预测过程 $\hat x$。若 $s^2=\operatorname{Var}\langle v,x\rangle$、$\chi=Vs^2$，则
$$
 \frac{E|\langle v,x-\hat x\rangle|^2}{s^2}\le\frac{e^{CN}}{h\chi}.
$$
对中心化谱，若取条件均值作为估计器，误差与同刻预测正交。对所有时滞不需这种正交性，直接用交叉谱 Cauchy 得
$$
 \frac{\|M_{\langle v,x\rangle}-M_{\langle v,\hat x\rangle}\|_{\rm TV}}{s^2}
 \le 2\sqrt{\frac{e^{CN}}{h\chi}}+\frac{e^{CN}}{h\chi}.
$$
因而若 $\chi\to\infty$，所有固定长波块都可以**同时完全删除**，余下原路径仍可恢复任一这样的发散坐标的归一谱。对完整球壳，还可让实维数 $n=o(\log\chi)$。若改用双边无限记录的条件均值，因与各时滞的误差均正交，上界可直接取 $e^{CN}/(h\chi)$。这里的总变差估计控制任意子带的积分误差，未声称每一频点有点态上界。

这排除了任何仅存在于被删块、无法从其余场短历史恢复的超热集体振幅。剩余场的真实高频漂移可能记录了一个确实存在的临界峰，故重建本身仍不能判定峰是否存在。特别地没有把完整无噪声的 $Y$ 历史替代五帧有噪相机，也没有将前文的因果滤波 $J_k$ 与这里使用高频漂移增量的估计器混同。
