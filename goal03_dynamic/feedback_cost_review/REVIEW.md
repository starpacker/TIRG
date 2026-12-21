# 反向隐藏反馈成本的独立复核

原三维连续稳态、原五帧、总时长 .016，在既有静态矩上包成立的前提下，下表给同一组反馈强度的相机方向 KL 上端，单位 nat。没有发现 [cost.py](../feedback/cost.py) 或 [control.py](../feedback/control.py) 的符号、插值、能量或上端回代错误。

|相机|原 512 子格|64 格弦线，原已舍入率|64 格弦线，重新算率|
|---|---:|---:|---:|
|A|.0095070042900|.009497256285848|.009497211041810|
|B|.0094372256188|.009427584948448|.009427539084523|

从仓库根运行 python -B -X utf8 goal03_dynamic/feedback_cost_review/verify.py。程序只读各份 JSON，独立重建静态成本与时间积分，含 12 组多项式强度的逐项检查。输出见 [checked.json](checked.json)。直接计算列利用更精确的高尾概率上包，主要改善来自整格解析积分。

## 路径及方向

沿用 [157](../../research157/proof.md)、[160](../../research160/proof.md)。$O,H=I-O$ 为可见、隐藏正交投影，$X$ 为稳态倒序路径，漂移 $B(X)-2v(X)$，噪声系数 $\sqrt2$。令 $U=U_f$ 为[真实变量的显式二次流](../hodge/PROOF.md)，$A=\|\nabla X\|^2$，$F(X)=\Pi|\nabla X|^2$，$C(X)=-\Pi X^3/6$，$Q=I+K$。置 $Y=X+D,\ D(0)=0$，以 $\Delta$ 表示 Y 减 X 的函数值差，在完整 .016 上令
$$
 D'=H[-QD+\Delta C+.02\,1_{A\le500}\Delta F]+2y HU(X),\qquad 0\le y\le1 .
$$
$D$ 始终隐藏。相对正向漂移多出的控制为 $-2Z$，直接相减得
$$
 OZ=O(v+\Delta B/2),\qquad HZ=H(v-yU+.01\,1_{A>500}\Delta F).
$$
沿原模型的物理时间取正向解。路径给定时开关可测，局部 Lipschitz 常数在紧时间局部有界，所以下述增长界也给出全时解。由 $\langle D,\Delta C\rangle\le-\int D^4/24$，自驱可用 $\int D^4/24+.0486\|\nabla D\|^2$ 支付。交叉驱动用 [090](../../research090/proof.md) 的 $\|\nabla\Pi D^2\|^2\le80\|\nabla D\|^2\|D\|^2$ 和 Young，代价至多 $.9514\|\nabla D\|^2+.008 A\|D\|^2/.9514$。高域删除整个驱动差，直接耗散。因此
$$
 \|D(t)\|_{L^p}\le2g(t)u_p,\qquad
 g'=cg+y,\quad g(0)=0,\quad c=.008\cdot500/.9514-1,\quad
 u_p\ge\|\|U\|\|_{L^p(\mu)} .
$$
这里仅用 Minkowski 与 X 平稳性。计算没有把 Y 的边缘假设为 $\mu$。

下述上包给出 $E\int\|Z\|^2<\infty$。在累计能量达到 n 时改接无控制正向解。对停止后的控制用适应过程 $\sqrt2 Z$ 作 Girsanov，指数鞅因总能量有界而可积，初始分布保持。改测度后受控路径满足正向方程，弱唯一性确定其律。原测度相对新测度的熵为停止前 $E\int\|Z\|^2$，投影到路径只会降低相对熵。令 n 趋于无穷，路径在原测度下以概率趋近 1 与 Y 完全重合，由下半连续性保留上端。$OY=OX$，原相机加噪和取帧都是数据处理。倒序互换 KL 的两个参数，同时把两者作时间反演不变，故即得所求方向。无需 Y 是 Markov，也无需未停止指数满足 Novikov。

## 静态交叉及可见部分

令 $T=v-U$，$t=\|T\|_{2,\mu}\le\tau$，$\tau$ 取 [force_cv](../force_cv/checked.json) 的 norm_upper。由流与梯度正交，$\mu T\cdot U=-t^2$。特别检查了 [rescale.json](../channel/rescale.json) 中的 full.upper 记作 $V_*$，它来自[全场权为 1 的多项式](../current_cv/PROOF.md) $\mu\|U\|^2$ 的上端，因此可用 $u_2=\sqrt{V_*}$。仅有 $\mu\|v\|^2$ 的上端不足以作此替代。

按有符号置换对称性，$f$ 为三壳的平均可见比例 $1/3,1/6,1/12$，其他取零。令 $z_i$ 为 [shell.json](../six_defect/shell.json) 给出的对应壳流平方上包，$P=\sum f_i z_i$。由同一群平均和 Cauchy，对任意 $\lambda$，
$$
 \mu T\cdot OU=\mu T\cdot(f-\lambda)U-\lambda t^2
 \le R_\lambda t-\lambda t^2,\quad
 R_\lambda^2=\lambda^2 V_*+\sum_i [f_i(f_i-2\lambda)]_+z_i .
$$
展开 $\mu\|Ov\|^2$ 时用 $\mu\|OT\|^2\le t^2/3$，给上端
$P+(1/3-2\lambda)t^2+2R_\lambda t$。展开 $\mu\|v-y HU\|^2$ 得上端
$$
 (1-y)^2 V_*+y(2-y)P+[2y(1-\lambda)-1]t^2+2y R_\lambda t .
$$
两式分别先对 $t\in[0,\tau]$ 取最大，再在原 34 个 $\lambda$ 上取小，结果记作 $P_v,L(y)$。对多项式强度试算，真正的主项是 y 的凸函数，因此格内用两端 $L$ 的较大值即可，毋须声称逐点上包 $L$ 本身凸。

## 余项范数及回代

写 $k$ 为[乘法常数平方根](../sensor_row/PROOF.md)，$M_p$ 为 $\|O\,DB(X)H\|_{\mathrm{op}}$ 的概率 p 范上包，$X_p$ 为 $\|X\|_{L^4(\mathrm{space})}$ 的概率 p 范上包。对 $u_r$ 在 $r=2,4,6$ 之间用倒数指数插值。定义 $Z_o=\|O\Delta B/2\|_{L^2}$ 与 $Z_h=\|.01\,1_{A>500}H\Delta F\|_{L^2}$。逐项有
$$
 \begin{aligned}
 Z_o\le{}& g\min_{p=4,6,\ldots,12} M_p u_{2p/(p-2)}
 + k g^2\Big[123^{1/4}\min_{p=6,8,\ldots,24} X_p u_{4p/(p-2)}^2+3.24 u_4^2\Big]\\
 &+\tfrac23 k\sqrt{123}\,g^3u_6^3 ,\\
 Z_h\le{}&.36\sqrt{11\cdot500}\,\pi^{1/4}g u_4+
 3.24\sqrt{11}\,\pi^{1/6}g^2u_6^2,\qquad
 \pi=\exp(95.324-.3\cdot500).
 \end{aligned}
$$
第一行的最小值分别在 $p=4,12$。$X_p$ 由同一比较场的点值非中心高斯矩与位移上包 $s_p+122^{1/4}w_p$ 给出，点值矩在程序中以标量积分分部递推。二次项用 $\|O XD^2\|\le k\|D\|\|X\|_4\|D\|_4$，$\|D\|_4\le123^{1/4}\|D\|$；三次项用 $\|D\|_4^2$。导数保持隐藏空间，所以可见驱动能用 $k\|\nabla D\|^2$。隐藏驱动须改用 [136](../../research136/proof.md) 的全场常数 $\sqrt{11}$ 并极化。[154](../../research154/proof.md) 的指数上端给 $\mu[A^2 1_{A>500}]\le500^2\pi$，因为 $a^2 e^{-.3a}$ 在该区间递减。两项分别按 $4,4$ 和 $6,3$ 的 Hölder 收费。原程序中极小尾概率的向上取整较松，独立版用正项指数级数的 160 项下端取倒数。

投影正交给总瞬时成本上端
$$
 L(y)+2\sqrt{P_v}\,Z_o+2\sqrt{L(y)}\,Z_h+Z_o^2+Z_h^2 .
$$
原程序把每个常强度格分成八份，对 $g$ 用右端上包，因为 $c>0$。独立版直接在每个原格取
$g_1=e^{c\Delta t}g_0+y(e^{c\Delta t}-1)/c$ 的上端，格内按凸性用端点弦线。故任何非负整数 j 阶积分都可用
$$
 \int_{\rm cell}g^j\le
 \frac{\Delta t}{j+1}\sum_{i=0}^j g_0^i g_1^{j-i}.
$$
所有系数非负。指数在 $0\le x\le1$ 用第 16 次 Taylor 加 $2x^{17}/17!$，根式用有理二分向上舍入，最终各项及总价与原回执独立比较。控制离散化仅选择可行连续时间控制，未离散化物理过程。

本次复核将上游静态矩证书作为输入，包括 [二次流矩](../feedback/flow_moments.json) 与其各自的有效性条件，没有重新验证所有上游 Wick 展开或重估历史失准事件。没有新增统计、轨迹或确认集访问。这里仅改进连续稳态上端，初态差、离散步长与 A 的严格正下端仍需另外解决。
