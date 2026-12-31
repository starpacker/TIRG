# 只用两帧，整组被删长波仍可同时恢复

[连续记录定理](OBSERVER_ZH.md)的上界可以只用两次观测实现。第一帧取全部剩余场，第二帧只需一个固定高频环中的少数自适应线性读数。重建使用原模型的短时条件平均，允许精确实数运算。两帧本身不含测量噪声。这不是原五帧有噪相机的可观测性主张。

## 1. 双帧定理

采用前文的 $B,L,H,x,Y,S,T,E_B,E_2,n,m,N$，$N=\max(n,m)$，$m=|B+B|$。有模型常数 $C,c,c_*>0$，对所有充分大盒、$N\le c_*\log V$ 和
$$
                          0<h\le e^{-C N}
$$
有依赖第一帧 $Y_0$ 的 $n$ 个单位范数以内的真实高频环测试 $\eta_j(Y_0)\in\operatorname{Ran} S$，使得令
$$
 \mathcal D=\sigma\big(Y_0,\langle\eta_j(Y_0),Y_h\rangle,\ 1\le j\le n\big),
$$
便有
$$
 \boxed{\qquad \frac cV I_B\preceq E\operatorname{Cov}(x_0\mid\mathcal D)
        \preceq\frac{e^{CN}}{Vh} I_B.\qquad}                        \tag{1}
$$
对末帧 $x_h$ 也成立。上界可控制条件协方差的期望迹。第一帧需要完整 $Y_0$，并用来决定如何在第二帧测量。若记录完整两帧 $Y_0,Y_h$，同样估计自动成立。下界沿用[连续记录第 3 节](OBSERVER_ZH.md)，因这些数据均属于完整双边历史。

**直接推论。** 对任何固定有限长波块，存在与体积无关的正帧距范围，使被删整块的发散坐标能从两份剩余场快照恢复到相对均方误差趋零。若让 $N$ 增长，取 $h=e^{-CN}$，则只要 $N=o(\log\chi)$，也足以恢复易感度为 $\chi\to\infty$ 的坐标。这里的 $C$ 是存在性常数，没有认证 $h=.004$ 落在区间内。

## 2. 选取高频读数，避开尖球的空间上确界问题

写 $\mathcal T_Y$ 为前文用光滑热环 $T$ 得到的算子。前文 (5) 后的网论证实际证明了比奇异值下界更强的
$$
 \|\mathcal T_Y(\alpha,\gamma)\|_1
       \ge e^{-C_0 N}(\|\alpha\|^2+\|\gamma\|^2)^{1/2}               \tag{2}
$$
对所有输入同时成立，例外概率至多 $e^{-\sqrt V}$。本篇以这条一范数不等式定义良态，直接引用原网论证的事件。只知道 $S$ 上的二范数奇异值下界不足以反推此式。这里一范数是归一空间积分。给定 $Y_0=Y$，用正交实基 $e_j$ 表示 $E_B$。在 (2) 的像上，读出 $\langle e_j,\alpha\rangle$ 的线性泛函有一范数对偶界 $e^{C_0 N}$。由 Hahn–Banach 延拓，可取实空间函数 $w_j$，使
$$
 \|w_j\|_\infty\le e^{C_0 N},\qquad
              \langle w_j,\mathcal T_Y(\alpha,\gamma)\rangle
                 =\langle e_j,\alpha\rangle .
$$
令 $\tilde\eta_j=T w_j$。由光滑固定环核及其导数的一范数界，$\|\tilde\eta_j\|_\infty+\|\nabla\tilde\eta_j\|_\infty\le C e^{C_0 N}$。可测性也可直接在有限维解决。所有这类 $Tw$ 的允许集合是固定紧凸集，由有界球的弱星紧性和有限个 Fourier 积分得到。在其上最小化
$$
       \|\eta\|^2+l\|\mathcal A_Y^\top\eta-(e_j,0)\|^2
$$
并令正整数 $l\to\infty$。每个有限 $l$ 的唯一解连续依赖 $Y$，在良态上极限是满足约束的最小二范数解。坏态可取零。实际记录 $\eta_j=e^{-C_0 N}\tilde\eta_j$，因 $T$ 二范数收缩，范数至多 1。计算时再还原尺度。这些测试在第一帧选定，随后冻结。

## 3. 真实短时转移不会抹掉初始的线性差别

记 $Q(Z)=\int Z^4$。取固定充分大 $M$。由[势能尾界](RARE_ZH.md)原稳态中 $Q(X_0)>M$ 的概率指数小。限制实际读出中的可见条件为 (2) 和
$$
             \|Y\|\le M_1,\qquad Q(Y)\le M_1 n
$$
其中 $M_1$ 为充分大的绝对常数。在 $Q(X_0)\le M$ 时两条矩界均成立，且 $\|x_0\|\le M_1$，因为 $Q(x_0)\le n\|x_0\|^4$。因而对所有候选 $z\in E_B,\ \|z\|\le M_1$，$Q(Y+z)\le C n$。本节 $C n^k$ 表示某个固定次多项式上界。

从 $Y+z$ 出发运行真正全场 $X_s^z$，定义 $n$ 维确定函数
$$
 F_Y(z)_j=\frac1h\left\langle\tilde\eta_j,
                    E_{Y+z} X_h-Y\right\rangle .
$$
给任意两个候选 $z,z'$，置 $\delta=z-z'$。由观测恒等式和上节对偶关系，
$$
 \langle\tilde\eta_j,b(Y+z)-b(Y+z')\rangle
 =\langle\tilde\eta_j,\mathcal A_Y(\delta,z^2-z'^2)\rangle
 =\langle e_j,\delta\rangle .                                      \tag{3}
$$
这精确消去了所有未知二次项。关键在于传至有限帧距后的误差也必须正比于 $\|\delta\|$。

把两条候选路径用同一真实噪声耦合，$\Delta_s=X_s^z-X_s^{z'}$。对 $0\le s\le1$ 有
$$
 \begin{aligned}
 E Q(X_s^z)+\int_0^1 E\|b(X_u^z)\|^2du &\le C n^k,\\
 E\|X_s^z-(Y+z)\|^2 &\le C n^k s,\\
 E\|\Delta_s-\delta\|^2 &\le C n^k s^2\|\delta\|^2 .               \tag{4}
 \end{aligned}
$$
第一式由 $\mathcal L\mathcal U\le C-c\|\partial\mathcal U\|^2$ 和初始势能界，第二式由时间 Cauchy 和热浴总迹率 $O(1)$。第三式令 $\bar J_s$ 为两条轨道间逐态线段上的平均漂移导数。$\dot\Delta_s=\bar J_s\Delta_s$，其传播子由原逆度量界至多 $e^{\beta(s-u)}/\sqrt{.88}$。对 $\Delta_s-\delta$ 作常数变易，源为 $\bar J_s\delta$，由 $\|\delta\|_\infty+\|\nabla\delta\|_\infty\le C\sqrt n\|\delta\|$ 和第一式，$E\|\bar J_s\delta\|^2\le C n^k\|\delta\|^2$。故第三式成立。

现在任取带内测试 $\eta$。将两时刻的割线差分拆成
$$
 \bar J_s\Delta_s-\bar J_0\delta
  =\bar J_s(\Delta_s-\delta)+(\bar J_s-\bar J_0)\delta .
$$
第一项与 $\eta$ 配对后取期望绝对值，上界为
$C\|\eta\|_\infty E[(1+\|X_s^z\|_4^2+\|X_s^{z'}\|_4^2)\|\Delta_s-\delta\|]$。这里 $K=-\Delta$ 及空间梯度在带内的二范数算子界不超过 1。第二项中场平方差用两场差的二范数与两场和的二范数之积，梯度差用同一带宽界，$\delta$ 的空间上确界用上面的估计。结合 (4)，两项合计至多
$$
 C n^k\|\eta\|_\infty\sqrt s\|\delta\|.
$$
按 $[0,h]$ 平均，合并全部 $j$，由 (3) 得
$$
 \|F_Y(z)-F_Y(z')-\delta\|\le e^{C_2 N}\sqrt h\|\delta\|.            \tag{5}
$$
将帧距上界取至右侧系数至多 $1/2$，于是 $F_Y$ 在整候选球上具有统一 Lipschitz 逆。全程只用原转移均值，无需未知真实路径的初始漂移或外场补偿。

## 4. 两帧重建

在可见条件成立时，从第二帧构造 $r_j=h^{-1}\langle\tilde\eta_j,Y_h-Y\rangle$。给定真实完整初态，原有限时流导数界和[独立噪声恒等式](MEMORY_ZH.md)的单起点鞅版本给
$$
 E[\|r-F_Y(x_0)\|^2\mid X_0]\le C D h^{-1} n e^{2C_0N}.
$$
具体地，对每个冻结线性读数，条件方差为
$2D\int_0^h E_{X_0}\|\partial P_{h-s}\langle\tilde\eta_j,X\rangle(X_s)\|^2ds
 \le C D h\|\tilde\eta_j\|^2$。取球上使 $\|r-F_Y(z)\|$ 最小的 $\hat z$，在可见条件失败时取零。可用可数稠密网选取误差至多 $\sqrt D$ 的可测近似极小值。若真值在球内，(5) 给
$$
             \|\hat z-x_0\|\le4\|r-F_Y(x_0)\|+2\sqrt D .
$$
例外集用估计器有界、稳态矩与 (2) 的例外概率控制。即得 $E\|\hat z-x_0\|^2\le D e^{CN}/h$。

末帧可用 $\hat z_h=L E_{Y+\hat z} X_h$。第一部分误差 $x_h-L E_{X_0} X_h$ 由每坐标条件方差界合计 $C D n h$。第二部分是两个确定性转移均值的差，由统一流 Lipschitz 界控制为 $C\|\hat z-x_0\|$。尽管 $\hat z$ 依赖第二帧，这里比较的是两个函数值，并未假定其与路径噪声独立。得证。

**与原任务的关系。** 若原稳态真有随体积发散的长波响应，它必须在一对不包含这些坐标的剩余场快照中留下可联合恢复的记录。此结论既适用于方差主要来自罕见事件时，也适用于常规慢峰。它不能区分其余场是临界的起因还是被临界坐标写入的结果，也不能推断仅保留原相机读数后仍具此性质。
