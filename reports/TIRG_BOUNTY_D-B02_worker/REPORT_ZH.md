# D-B02｜薄外壳真实后验的方向涨落与可预测中心

> **第二轮更新**　在薄壳收缩、质量有界的原真实稳态和同一低历史内，主方向与停止增益两项目标均有解析证明。实际质量族、宽带和跨历史转移仍未证。 请先读 ROUND2_ZH.md、GAIN_ZH.md。下文保留第一轮的编号和原界，供交叉引用。

## 第一轮正文

**物理结论。** 真主动稳态下，可用低历史预测薄外壳的普通二次量，比仅用总迹的估计严格省一个正幂。以下给出通往全部目标幂的额外条件，也给出总迹与电荷选择不足的反例。只涉及同一驱动符号的连续低历史。原五帧相机、帧距和协议不变。没有推出临界时间方向指数，Gate D 仍未通过。

**状态为 PARTIAL，另含 COUNTEREXAMPLE。** 用悬赏基准 813cc4a583155d6f5d0238eb9ebed7a07ddd816a 的 B02 记号。使用 B02 所列 e369f4af 的真实中心矩、f1e01d6a 的标记归一化以及充分薄壳切向收缩。质量条件、壳宽属于定理适用域，不预设 B10 的核定结论。没有对 broad high 下结论。

## 1　模型与结果

取 $s=R^2t_{\rm eng},V=R^3,\ \psi=X/\sqrt R$。空间积分归一，$D=\partial/R,\Delta=\operatorname{div}D$。在实 Fourier 球 $\Pi$ 中
$$
 d\psi=b(\psi)ds+\sqrt{2/V}\,dW,\qquad
 b(x)=9\Delta x-\tilde r x-\tfrac{\tilde u}6\Pi x^3+9\tilde g\Pi |Dx|^2.
$$
此处保留原零模。$\tilde u=1/3,\tilde g=\pm .02\sqrt3,\tilde r\ge-1$。令 $P$ 为固定径向厚度的充分薄外壳，$n=\operatorname{rank}P\le CR^2$，$L=(I-P)\psi$，$\pi$ 为给定整个过去到当前的 $L$ 路径的真实滤波。假设对所有全场 $x$ 与壳增量 $v$
$$
 \langle v,b'(x)v\rangle\le-\kappa\|v\|_2^2,\qquad \kappa>0.
 \tag{1}
$$
可在上游薄壳定理的适用域内取 $\kappa=.05$。继承实际稳态径向矩 $\mathbb E\|\psi\|_2^p\lesssim_p1$。定义工程变量 $H=\sqrt R P\psi,m=\pi H,\xi=H-m,\Sigma=\pi\xi\xi^*$。真实中心矩给 $\mathbb E\|\xi\|_2^p\lesssim_p1$，所有 $p$ 均指固定有限阶。空间二范记作 $\|\cdot\|$，随机量的概率 $L^p$ 范记作 $[\cdot]_p$。

对于任意确定性、自伴、算子范一致有界的实矩阵 $M$，下文证明存在 $\alpha>0$，使
$$
 [m^*M\Sigma M m]_p+[\operatorname{Var}_{\pi}(H^*MH)]_p\le C_p R^{1-\alpha+o(1)}.\tag{2}
$$
这里 $\alpha$ 由全空间单侧 Lipschitz 常数 $C$ 给出，$\alpha=\kappa/(C+\kappa)$。不以该保守常数估计实际物理指数。

## 2　全空间单边界

存在与 $R$ 无关的 $C\ge1,c>0$，对 $e=x-y$，
$$
 \langle e,b(x)-b(y)\rangle\le C\|e\|^2-c\int (x^2+y^2)e^2.\tag{3}
$$
此处增量可含低模。给出推导以免误用薄壳收缩。先取任意球中实函数 $v$，$F=xv,q=|Dv|,z=v/q,B=\log_+(1/|z|),N=(Dv/q)^*D^2v(Dv/q)$。常数 $v$ 的主动项为零。其余情形对 $\operatorname{div}(FB Dv)$ 分部积分得
$$
 -\int v Dx\cdot Dv=\int B DF\cdot Dv+
 \int F[(1+B)\Delta v+q(1/z+B')-zB'N].
$$
可先在 $B=A$ 截帽再送 $A\to\infty$，$F/z=xq$ 消去表面奇性，截帽通量在 $q=v=0$ 延拓为零。极限中 $|1/z+B'|,|zB'|\le1$。有 $\|DF\|\le2\|F\|,\|D^2v\|\le\|v\|$，以及
$$
 \int(q^2+|\Delta v|^2)B^2\le C_1\|v\|^2.
$$
为核对最后一式，在缩放坐标 $Rx$ 的周期盒用边长 $[1,2]$ 的立方体分割。每盒将 $v$ 除以其至三阶导数与自身的最大幅值的四倍 $M_j$，零盒略去。局部 $H^5\to C^3$ 和带限给 $\sum M_j^2\lesssim V\|v\|^2$。归一函数 $f$ 满足 $B\le \log_+(1/|f|)$。任意轴向线段上令 $a=\epsilon^{1/7}$，按长至多 $a/2$ 分为 $O(1/a)$ 段。对 $i=1,2$，无 $|f^{(i)}|>a$ 点的段共贡献 $\lesssim a^2$ 到 $\int_{|f|\le\epsilon}|f^{(i)}|^2$。其余段 $|f^{(i)}|\ge a/2$ 且同号，次水平集长度 $\lesssim(\epsilon/a)^{1/i}$。二阶情形可在 $|f'|=\sqrt{\epsilon a}$ 切分。故总和 $\lesssim\epsilon^{2/7}$。轴向求和、逐层积分对数平方即证。

这给 $|\int vDx\cdot Dv|\le C_2\|xv\|\|v\|$。用 $\tilde u/4$ 配方，取 $C=1+(18\tilde g)^2 C_2^2/\tilde u$，再沿线段积分导数，利用 $\int_0^1(y+\lambda e)^2d\lambda\ge (x^2+y^2)/6$，得 (3)。

## 3　删除一段高噪声，只作为证明耦合

在 $[-T,0]$，从真实 $\psi_{-T}$ 出发，让 $Y$ 遵循同一全漂移，使用同一低噪声而删去这一窗内全部高噪声。$Y$ 不必对低历史可测。它对本窗高布朗增量独立。令 $e=\psi-Y$，则
$$
 \left[\sup\|e\|^2+\int_{-T}^0\!\!\int(\psi^2+Y^2)e^2\,ds\right]_p
 \lesssim_p R^{-1}(1+T)e^{2CT}.\tag{4}
$$
由 (3) 对 $e^{-2C(s+T)}\|e_s\|^2$ 用 Itô，迹源至多 $2n/V$，鞅括号至多 $8T/V$ 乘带权平方范上确界。BDG 和 Young 吸收一半上确界即可。局部化可由 (3) 与零比较去除。

引入只用于估计的线性高过程
$$
 dZ=P b'(Y)Z\,ds+\sqrt{2/V}\,P dW,\qquad Z_{-T}=0.
$$
给定 $Y$，$Z_s$ 为中心高斯，协方差算子由 (1) 至多 $I/(\kappa V)$。任意空间点及一阶缩放导数的评价泛函范平方 $\lesssim n$。逐时取 $O(V)$ 个足够密的格点，用高斯尾并界和带限 Bernstein 不等式给
$$
 [\|Z_s\|_\infty+\|DZ_s\|_\infty]_p\lesssim_p R^{-1/2}\sqrt{\log(2R)}.\tag{5}
$$
这里只给定 $Y$，没有将 $Z$ 当成给定真实低历史的高斯。

真正低历史可测的高预测用
$$
 \widehat H_{-T}=m_{-T}/\sqrt R,\qquad
 \dot{\widehat H}=P b(L+\widehat H).
$$
记 $w=P\psi-\widehat H-Z$。则
$$
 \dot w=P[b(\psi-Z)-b(L+\widehat H)]+r,\qquad
 r=P[b(\psi)-b(\psi-Z)-b'(Y)Z].
$$
首项与 $w$ 配对由 (1) 收缩。三次差为 $3(\psi^2-Y^2)Z-3\psi Z^2+Z^3$，主动差为 $2De\cdot DZ-|DZ|^2$。故
$$
 \|r\|\lesssim\|Z\|_\infty\|(\psi+Y)e\|
 +\|Z\|_\infty^2(\|\psi\|+\|Z\|)
 +\|DZ\|_\infty(\|e\|+\|Z\|).
$$
在 $T=O(\log R)$ 上，按时间先用 Cauchy，再用概率 Hölder、(4)、(5)，第一项的时间积分花费至多 $R^{-1+o(1)}e^{CT}$。其余项同价或更低。初误差由实际中心矩控制，得
$$
 [\|w_0\|]_p\lesssim_p R^{-1/2}e^{-\kappa T}+R^{-1+o(1)}e^{CT}.\tag{6}
$$

## 4　方向配对和一个明确的充分前提

取 $T=\log R/[2(C+\kappa)]$。有 $[\|w_0\|]_p\lesssim_p R^{-(1+\alpha)/2+o(1)}$，$[\|Y_0\|]_p+[\|\widehat H_0\|]_p\lesssim_p1$。展开真实二次量与预测值的差，线性主项 $\langle P\psi,MZ\rangle$ 写成 $\langle PY,MZ\rangle+\langle Pe,MZ\rangle$。前者按给定 $Y$ 的高斯界为 $O_p(R^{-3/2})$，后者由 (4),(5) 为 $R^{-1}e^{CT+o(\log R)}$。含 $w$ 的线性项用 (6)，平方余项用 $\|w+Z\|^2$。因此
$$
 [H^*MH/R-\widehat H^*M\widehat H]_p
 \lesssim_p R^{-(1+\alpha)/2+o(1)}.
$$
条件 Jensen 给 (2) 的方差项。再从 $H^*MH-\pi H^*MH$ 扣去 $\xi^*M\xi-\pi(\xi^*M\xi)$，后者任意固定概率矩有界，余下 $2m^*M\xi$，得 (2) 第一项。没有把随机方向 $Mm$ 当成独立向量。

对题定归一化核 $k_R$ 和 $|u|\le1,\ \mathbb E u^2\lesssim p_B^2$，霍尔德给
$$
 \int k_R \mathbb E[u^2 m^*M\Sigma M m]\lesssim_p p_B^{2-2/p}R^{1-\alpha+o(1)}.
$$
若另有 $p_B$ 有限幂下端，可将右端写成 $p_B^2 R^{1-\alpha+o(1)}$，混合有界标记类同。若实际 $W$ 有二矩 $\lesssim J_B^2$，条件 Cauchy 给物理二次量与 $W$ 的带标记协方差价 $p_B J_B R^{-(1+\alpha)/2+o(1)}$。不宣称这包含跨历史项。

**额外前提 A。** 若在 $T=\log R/(2\kappa)$ 时能把 (4) 左端证到 $R^{-1+o(1)}$，所有固定矩，则上面原样推导给 (2) 的目标 $\alpha=1$。这是只涉及两条同起点同步低噪声方程的前向敏感性条件，完全不含 $\pi,\Sigma,M,u$。现有全场单边常数不足以在该时长保证它。

## 5　第二条充分条件，只需验证单时空间局域化

以下给出替代 A 的自举。**额外前提 B** 为
$$
 \left[\sup_{Pv=v,\,\|v\|=1}\|\Pi(\psi v^2)\|^2\right]_p\le R^{1+\gamma+o(1)},\qquad 0\le\gamma<\alpha
 \tag{7}
$$
对每个固定有限概率矩 $p$。另取 $|\tilde r|\lesssim1$。这个条件没有涉及历史解耦，也不要求时间混合或稳定的低动力学。上游的 $\|\Pi\psi^3\|_2$ 界没有自动给出 (7)，不能反向套用正交投影收缩。下证在 (7) 下 (2) 可取 $\alpha=1$。

### 5.1　壳内空间范数

固定宽度壳内有
$$
 \|v\|_4\lesssim R^{1/4}\sqrt{\log(2R)}\|v\|,\quad
 \|v\|_\infty\lesssim R\|v\|,\quad
 \|v\|_6\lesssim R^{1/2}\log^{1/3}(2R)\|v\|.
 \tag{8}
$$
给出带对数损失的初等核证明。用一个实空间乘子 $\chi(x)$ 乘周期 $v$，取 $\chi$ 的傅里叶变换为支撑于充分小固定球的非负光滑函数，使 $|\chi|$ 在基本周期盒上一致有正下界。欧氏延拓 $\chi v$ 的 Fourier 支撑在稍宽固定厚度壳，分离平移给 $\|\chi v\|_2\lesssim\|v\|$。该欧氏壳到周期盒的 Fourier 逆变换用 $TT^*$，卷积核 $K$ 是壳指示函数的逆变换。球平均的正弦公式给 $|K(x)|\lesssim R^2/(1+R|x|)$。分解成 $r=R^{-1}$ 的内芯和 $R^{-1}\lesssim r\lesssim1$ 的光滑二进尺度，最后一层取足够大固定半径覆盖盒差集。每层 $L^1\to L^\infty$ 范 $\lesssim R/r$，$L^2\to L^2$ 范 $\lesssim r$，因为频侧与 $O_N(r^3(1+r|\omega|)^{-N})$ 卷积，任一半径 $\rho\ge1$ 球与定厚壳相交体积 $\lesssim\rho^2$。插值后每层 $L^{4/3}\to L^4$ 范 $\lesssim R^{1/2}$，求和开根给第一式。其余两式由计数和插值。$Dv$ 同样适用。

令 $\delta=P\psi-\pi P\psi=\psi-\pi\psi$，令 $\mathcal P(a)$ 表示有壳内分解 $\delta=Z'+d$，对所有固定 $p$
$$
 [\|Z'\|_\infty+\|DZ'\|_\infty]_p\le R^{-1/2+o(1)},\qquad
 [\|d\|]_p\le R^{-(1+a)/2+o(1)}.\tag{9}
$$
(5),(6) 应用于 $P\psi-\widehat H=Z+w$，再按条件中心化每一项，就有不依赖 (7) 的 $\mathcal P(\alpha)$。尤其 (8) 给实际四次中心
$$
 [\|\delta\|_4^4]_p+[\|D\delta\|_4^4]_p\le R^{o(1)}(R^{-2}+R^{-1-2\alpha}).
$$
若有 $[\|\psi\|_{L^l_x}]_p\le R^{o(1)}$ 对某个固定 $l>6/\alpha$，则 (8) 的四范与无穷范插值给 (7)，取 $\gamma=6/l$。普通的空间六范控制尚不足以这样自举。

### 5.2　自适应线性参考与换测度

固定足够长 $T=D_0\log R$。在相同初始历史、相同初始真高态 $x_{-T}=P\psi_{-T}$，构造全系统参考漂移
$$
 b^{\rm lin}(L,x)= b(L+\mu)+b'(L+\mu)(x-\mu),
 \quad\mu=m/\sqrt R,\quad x=P\psi .
$$
这里 $\mu$ 取**原滤波**的可预测路径泛函。参考漂移对高态仿射，低观测路径可以进入全部系数。记 $A=P b'(L+\mu)P,\ B=(I-P)b'(L+\mu)P,\ q=2/V$。技术上可于系数的算子范或仿射截距超过 $R^K$ 时截断，坏处取 $A=-\kappa I,B=0$ 及零截距，保持 (1)。固定足够大的 $K$ 即可。理由是 $L,\mu$ 的单时二范全阶矩一致有界，Bernstein 给所有系数的任意 $p$ 范 $\lesssim_p R^{K_0}$，$K_0$ 固定，故逐时截断异常的任意阶误差可取任意多项式小。无需对 $\mu$ 的路径连续性作猜想。

记 $\mathbb P$ 为真实法则，$\mathbb Q$ 为此有界系数参考法则。有限维下先给定初始过去及初高态，以低分量为独立参考布朗，再解高线性方程并用低漂移指数倾斜，可构造参考弱解。各漂移在有限窗内局部化后可用 Girsanov，相应的参考解无爆炸，因为截后至多线性增长，真实解由 (3) 无爆炸。用离开大球前相同密度再送半径到无穷，在两者的观测路径与信号的联合律上得
$$
 \log(d\mathbb P/d\mathbb Q)=
 q^{-1/2}\int\langle r,dW\rangle+(2q)^{-1}\int\|r\|^2ds,
 \qquad r=b(\psi)-b^{\rm lin}(L,x)
 \tag{10}
$$
其中 $W$ 是真布朗。系数取可预测的规范版本，先用截后低布朗无漂移法则定义，再做等价的局部变换。初态法则相同，因而 (10) 没有初值熵。

在 $\mathcal P(a)$ 和 (7) 下，三次残差是 $\Pi((\psi+2\pi\psi)\delta^2)$ 乘常数。记 $y=\psi$ 或 $\pi\psi$，二者都满足 (7)，后者由条件 Jensen。还使用上游真实径向四次尾 $[\|\psi\|_4]_p\lesssim_p1$。于是
$$
 \begin{aligned}
 [\|\Pi(y Z'^2)\|^2]_p&\le R^{-2+o(1)},\\
 [\|\Pi(y Z'd)\|^2]_p&\le R^{-3/2-a+o(1)},\\
 [\|\Pi(y d^2)\|^2]_p&\le R^{-1-2a+\gamma+o(1)} .
 \end{aligned}
$$
中项只用了 $\|y\|_4\|Z'\|_\infty\|d\|_4$。主动项平方由 $\|D\delta\|_4^4$ 控制。故若 $\alpha\le a\le1$，取 $b_*=\min(1,2a-\gamma)$，则 $b_*\le a+1/2$，由 (10) 和 BDG，
$$
 [\|r\|^2]_p\le R^{-1-b_*+o(1)},\qquad
 [\log(d\mathbb P/d\mathbb Q)]_p\le R^{2-b_*+o(1)}.\tag{11}
$$

### 5.3　初态遗忘和真后验方向控制

在参考律中把初高态揭示给滤波器。给定此初高态与低历史，参考高态的条件律为高斯。其协方差 $S$ 和条件均值对初值的系数 $U$ 满足
$$
 S'=AS+SA^*+qI-S B^*B S/q,\quad S(-T)=0,\qquad
 U'=(A-SB^*B/q)U,\quad U(-T)=I.
$$
这些式子允许系数依赖此前的观测路径。具体地，把低漂移改为零后，给定整段低路径，高信号为仿射线性高斯。恢复低漂移的密度在高信号上是线性项的指数乘负半正定二次型的指数。随机积分项可用左端非预见简单近似并取子列，给定低路径时仍是高噪声的仿射高斯泛函。有限维高斯配方再取极限得到条件高斯性。更具体地，负平方积分用正权和近似，给定低路径仿射项的 $L^2$ 收敛保证相应指数一致可积，负项指数不超过一。由滤波公式的均值方程
$$
 d\widehat x=(A\widehat x+c_H)ds+(SB^*/q)(dL-(B\widehat x+c_L)ds)
$$
和二阶矩方程相减，中心三阶项为零，即上述 Riccati 方程。$c_H,c_L$ 是截后仿射截距。取零初值解 $z$，则 $\widehat x_0=z_0+U_0 x_{-T}$。$z_0$ 只用低路径，不能让截断系数依赖揭示的初值。

由 (1) 得 $S\le q I/(2\kappa)$。在 $\ell=R^{-2K-2}$ 的首段，以最小特征值的标量比较 $s'\ge q-2R^K s-R^{2K}s^2/q$，有 $S(-T+\ell)\succeq q\ell I/2$，且 $\|U(-T+\ell)\|_{\rm op}\lesssim1$。以后 $S$ 正定，
$$
 (U^*S^{-1}U)'=-U^*(q S^{-2}+B^*B/q)U\preceq-2\kappa U^*S^{-1}U .
$$
故 $\|U_0\|_{\rm op}\lesssim \ell^{-1/2}e^{-\kappa(T-\ell)}$。取固定 $D_0$ 足够大即得 $\|U_0\|_{\rm op}\le R^{-10}$。揭示初态仅用于参考条件高斯论证。

在时刻零，设 $K_R$ 为壳中满足 $\|v\|_\infty+\|Dv\|_\infty\le C\sqrt{\log(2R)/R}$ 的闭凸集。给定初高态及低历史，参考误差 $X=x_0-z_0-U_0x_{-T}$ 落入 $K_R$ 的概率至少一半，由 (5) 的网格论证得。由高斯集中，对任意低历史可测的单位向量 $v$，$t\ge1$，
$$
 \mathbb Q\{\operatorname{dist}_2(X,K_R)+|\langle v,X\rangle|>C t\sqrt q\}
 \le C e^{-c t^2}.
$$
取任意小的固定 $\epsilon>0$，$t^2=R^{2-b_*+\epsilon}$，按 $\log(d\mathbb P/d\mathbb Q)$ 是否超过 $ct^2/2$ 拆分。由 (11) 的任意阶矩，真实异常概率为任意多项式小。阈值的二范量级是 $R^{-(1+b_*)/2+\epsilon/2}$。为免 $z_0$ 有大尾，将其投影至半径 $R$ 的二范球得 $z'_0$。在上述好事件且 $\|x_{-T}\|+\|x_0\|\le R/2$ 时不触发投影。坏集由真实径向矩和截帽保证全部固定阶误差可忽略。

将 $x_0-z'_0$ 投影到 $K_R$ 并对分解两项各自按真实低历史中心化，即得 $\mathcal P(b_*)$。构造本身不依赖 $\epsilon$，可取任意小的概率幂损失。同样，单位向量配对后再条件中心化，得
$$
 [|\langle v,\delta\rangle|]_p\le R^{-(1+b_*)/2+o(1)}.
$$
可取 $v$ 为真实条件协方差最大特征向量的可测选择。因此 $[\|\Sigma\|_{\rm op}]_p\le R^{-b_*+o(1)}$。迭代 $a\mapsto\min(1,2a-\gamma)$，因 $\alpha>\gamma$，有限步即到 1。这证明了在 (7) 下比第一目标更强的工程协方差算子范上界。再用 $[\|m\|^2]_p=O_p(R)$ 得主目标。没有从单时协方差自动推出第二个停止时刻增益界。

## 6　总迹、无条件各向同性与固定电荷并不充分

取固定宽度为 4 的外壳，$M=P\cos(x_1)P$。选 $q=(j,k,\lfloor\sqrt{R^2-j^2-k^2}\rfloor-2)$，$R/8\le j,k\le R/4$，$j$ 为 4 的倍数。则 $q,q+e_1$ 都在壳内，平移电荷不会串到另一对。对每对两支实正交归一的余弦基取归一等权和 $v_i$，得到 $n_0\asymp R^2$ 个正交向量，满足 $\langle v_i,Mv_j\rangle=\delta_{ij}/2$。

只作静态逻辑检验。令 $\zeta$ 在其张成空间上服从 $N(0,R^{-2}I)$，观察 $\zeta\zeta^*$。从观察值取无向直线的单位代表 $v$（首个非零系数为正），定义 $m=\sqrt R v,H=m+\zeta$。给定观察后符号仍等概率，故 $\pi H=m,\Sigma=\zeta\zeta^*$。总迹全阶矩有界，$\mathbb E\Sigma=R^{-2}I$ 在该子空间完全各向同性，然而
$$
 \mathbb E\,m^*M\Sigma M m=\frac R4\,\mathbb E\|\zeta\|^2
 =\frac{n_0}{4R}\asymp R.
$$
这也适用于常标记。失败来自条件下的方向对齐。该构造仅反驳用总迹、均值幅度和电荷代替真实动力学控制的论证，不反驳 M1。

## 7　复算与未闭合项

运行同目录的 `python verify.py`。检验内容为精确有理多项式、阶数递推与反例电荷几何。脚本不验证无限维极限或真实临界质量。未证明前提 A 或 B，未得到第二目标的无条件停止时增益。若独立的 $p_B,J_B$ 有限幂下端缺失，必须保留第 4 节的标记损失。没有生成轨迹或触及确认集。

## 8　附加结果，在全阶空间幅值控制下的原工程增益

若强化 (7) 为 $[\|\psi\|_\infty]_p\le R^{o(1)}$ 对所有固定 $p$，则上文由 (8) 对应 $\gamma=0$。在这个**另需证明**的假设下，第二项的停止时刻界也成立。仍用物理时钟，设 $x=P\psi,\mu=\pi x$, $f=P b(\psi),g=(I-P)b(\psi)$，$G_x=\operatorname{Cov}_\pi(x,g)/\sqrt q$。记
$$
 h=x^*Mx,\quad F=2x^*Mf+q\operatorname{tr}M,\quad
 T=\pi\delta\delta^*,\quad c=\operatorname{tr}MT,\quad
 a_h=\operatorname{Cov}_\pi(h,g)/\sqrt q,\quad
 a_c=\operatorname{Cov}_\pi(\delta^*M\delta,g)/\sqrt q .
$$
已有 $[\|T\|_{\rm op}]_p\le R^{-2+o(1)}$，$[\operatorname{tr}T]_p\lesssim_p R^{-1}$。写 $f=f_0+A\delta+r_H$，$f_0=P b(L+\mu)$，$A=P b'(L+\mu)P$ 此处不截断。强化前提和带限光滑延拓给 $[\|f_0\|+\|A\|_{\rm op}]_p\le R^{o(1)}$，(11) 的余力有 $[\|r_H\|]_p\le R^{-1+o(1)}$。展开 $x^*Mf$，两个线性项由 $T$ 的算子范控制，$\delta^*MA\delta$ 用真实中心四阶矩，$x^*Mr_H$ 用余力。于是
$$
 [\operatorname{Var}_\pi h+\operatorname{Var}_\pi F]_p\le R^{-2+o(1)},\qquad
 [\pi\|f-\pi f\|^2]_p\le R^{-1+o(1)}.
$$

取任意小 $\eta>0$，到以下真滤波量中任一首次超限时停止，记 $\tau_*$。对 $\operatorname{Var}_\pi h+\operatorname{Var}_\pi F$ 取阈值 $R^{-2+\eta}$，对 $\operatorname{tr}T+\pi\|f-\pi f\|^2$ 取 $R^{-1+\eta}$，对 $\pi\|x\|^2$ 取 $R^\eta$。任意固定多项式时窗内提前停止概率任意多项式小。说明如下。所有监测量都是有限次多项式滤波矩的和、积与压缩，含已观测低态时用 $dL=\pi g\,ds+\sqrt q\,dI$。由真实滤波公式及 Itô，每一量的漂移和创新系数二范有每阶 $L^p$ 界 $\lesssim_p R^{K_1}$，其中 $K_1$ 可独立于 $p$，因为坐标项数多项式、次数固定、Bernstein 和径向矩均给此性质。长 $R^{-K_2}$ 网格段上增量上确界的 $L^p$ 由 BDG 至多 $C_pR^{K_1-K_2/2}$。先取 $K_2>2K_1+8$，再取足够大的固定 $p$，对网格值和段内波动并界即可。

以下省略局部鞅项，仅写漂移算子 $\mathcal D$。真实 KS 方程给
$$
 \begin{aligned}
 \mathcal D\operatorname{Var}_\pi h
 &=2\operatorname{Cov}_\pi(h,F)+4q\pi\|Mx\|^2-\|a_h\|^2,\\
 \mathcal D\operatorname{tr}T
 &=2\pi\delta^* f+qn-\|G_x\|_{\rm HS}^2,\\
 \mathcal D c&=2\pi\delta^* M f+q\operatorname{tr}M-\operatorname{tr}(M G_xG_x^*).
 \end{aligned}
$$
$c$ 的创新系数为 $a_c$。从任意停止时刻 $\tau$ 至 $0\wedge\tau_*$，对 $k(s)=e^{2\lambda s}$，$\lambda>0$ 为固定物理率，用前两行乘权并取条件期望。界内有 $|\pi\delta^* M f|\le\|M\|(\operatorname{tr}T\,\pi\|f-\pi f\|^2)^{1/2}$。利用非负端点和 $qn=O(R^{-1})$ 得
$$
 E_\tau\int k\|a_h\|^2\lesssim R^{-2+\eta},\qquad
 E_\tau\int k\|G_x\|_{\rm HS}^2\lesssim R^{-1+\eta}.
$$
对 $kc^2$ 用 Itô，右端点由 $|c|\le C R^{-1+\eta}$ 控制，$2c\mathcal D c$ 用上一行和界内阈值，得 $E_\tau\int k\|a_c\|^2\lesssim R^{-2+2\eta}$。由 $a_h-a_c=2\mu^*M G_x$，转回工程 $G=\operatorname{Cov}_\pi(H,b_L^{\rm eng})$，$b_L^{\rm eng}=R^{5/2}g$，即
$$
 \sup_\tau E_\tau\int^{0\wedge\tau_*}_\tau
 e^{2\lambda R^2 t_{\rm eng}}\|m^*M G\|^2dt_{\rm eng}
 \lesssim R^{2\eta}.
$$
这里 $\eta$ 可任意小，若需统一序列可对阈值作慢速对角化。与原同片乘积标记的 $H^1$ 估计配合，在独立有限幂下端下给条件性的工程 $p_BJ_B R^{o(1)}$ 价，停坏费用按上游方式由任意多项式小概率与有限阶矩去除。此节假设比当前已证明的投影三次力更强，不能把该结果列为无条件增益。

## 9　交叉复核补充。投影三次力和六次矩也不足以推出式 (7)

在各轴取次数 \(N-1\) 的 Fejér 核并除以峰值，\(N=\lfloor R/10\rfloor\)，三维相乘再减空间平均得 \(f_R\)。每个一维因子是 \(|\sum_{j=0}^{N-1}e^{ijx}/N|^2\)，介于 0、1，均值 \(1/N\)。在 \(|x|\le c/R\) 内 \(f_R\ge c_0>0\)，且 \(\|f_R\|_2^2\asymp R^{-3}\)，\(\int |f_R|^6=O(R^{-3})\)。由此 \(\psi=\sqrt R f_R\) 满足 \(\|\psi\|_6^6+\|\Pi\psi^3\|_2^2=O(1)\)，频率全部在原球内。

取宽 4 的固定外壳，令 \(v\) 等于全部壳模同相求和再归一。壳点数 \(\asymp R^2\)，用单位立方体夹住内外球即可。对称求和为实，在同一小球内 \(v\ge cR\)。因 \(f_R\) 在原投影内，
\[
 \|\Pi(\psi v^2)\|^2\ge R\frac{(\int f_R^2 v^2)^2}{\|f_R\|_2^2}\ge c R^2 .
\]
故即使补上空间六次矩，仍不能仅凭这些逐场输入推出任何 \(\gamma<1\) 的 (7)。这里没有把该构造当作真实主动态下有正概率的典型场。证明针对确定性估计链条，实际稳态仍可能靠空间峰的概率或和条件误差方向的负相关取得更好结论。
