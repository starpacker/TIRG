# 用共同剩余时距合并双漂移边界

原三维连续稳态 A 的六零模传播项中，推动最早端整组场腿到同一时刻后，344 个双传播核只产生三种同刻力乘未来零模的边界。对同一剩余时距的边界先做有符号加法，可以降低误差上界，仍不能确定时间奇信号的方向。

## 固定什么，替换什么

从 [free_mean 的 new](../free_mean/combined.json) 出发，保留其 [控制系数](../free_mean/controls.json)、[静态与双漂移上端](../free_mean/prices.json) 和全部晚端项。只重新计算 344 行、原早端分部力及其梯度、相关有符号中心。下表单位为 $10^{-6}$，显示向上取整到六位小数的整组上端。

| 处理 | 整组 |
|---|---:|
| 原八等分与共同质量消去 | 9.229265 |
| 只对原早端局域计价 | 9.056383 |
| 每个核全部移边界，原整格物理上端 | 8.815943 |
| 逐核选择移边界的比例，原整格物理上端 | 8.535567 |
| 相同比例，并对早端局域计价 | **8.370762** |

## 1　边界的方向与共同函数

沿用 [最早端分部](../late_dual/PROOF.md) 及 [同一三角面的两项控制](../linked_lag/PROOF.md)。四个槽为 $a,c,d,d$，$Y=X_0-.824$，$Z=Y^6$，$q_i=K_i+2.974$，$Q=\sum_i q_i$，$h=1/250$。$\mu$ 下的时间以帧记，半群下标是真实时间。记 $D_i=B_i+q_iX_i$，$D_i^-=\mathcal L^- X_i+q_iX_i$。删去 j 的三腿乘积为 $f_j$。所有核都包含重复槽的正确重数。固定 $y\le t\le x$，最早端标记 i，正向力标记 j，其他两槽 b 的时刻按原行表截入 $[y,t]$，记 $r_b$，并置 $r_i=y$。定义
$$
 L(s)=E_\mu\!\left[D_j(t)Z(x)\prod_{b\ne j} X_b(\max(s,r_b))\right],\qquad y\le s\le t .
$$
令 $S(s)=\{b\ne j:r_b\le s\}$，内点处考虑 $a\in S(s)$。删去 $X_a(s)$ 后其余乘积给定 $X(s)$ 的条件期望为 $H_a$，置 $F_a=\mu(D_aH_a+2\partial_{-a}H_a)$。用 $D_a^-=2q_a X_a-D_a+2\partial_{-a}\log\mu$，得 $A_a^D=\mu D_a^- H_a=2q_aL-F_a$。因四槽无共轭配对，沿反向生成元推动最早的整组得到
$$
 L'=h\sum_{a\in S(s)}(q_aL-A_a^D)
   =h\sum_{a\in S(s)}(F_a-q_aL),\qquad
 W(s)=h\sum_{a\ne j}q_a(s-r_a)_+ .
$$
分段端点连续，积分得
$$
 L(y)=e^{W(t)} B_j^E(x-t)-h\int_y^t e^{W(s)}\sum_{a\in S(s)}F_a(s)\,ds,\qquad
 B_j^E(z)=\mu D_j f_j P_{hz} Z .                                           \tag{1}
$$
这里 $B_j^E$ 是同一标记的早端分部力，**不含**早端梯度。得分分部、切流及去截断条件同 [late_dual](../late_dual/PROOF.md) 和 [early_ibp](../early_ibp/PROOF.md)，没有对反向得分求导。

对 [45 个可移动面](../linked_lag/PROOF.md) 记两核为 $a_0,v_0$，其余 299 行取 $v_0=0$。已知 $V^D=2q_i L(y)-A_i^D=F_i(y)$。故被移动的双漂移部分精确为
$$
 a_0 A_i^D+v_0 V^D=(v_0-a_0)F_i(y)
 +2q_i a_0 e^{W(t)} B_j^E(x-t)
 -2q_i h a_0\int_y^t e^{W(s)}\sum_{a\in S(s)} F_a(s)\,ds.                   \tag{2}
$$
同一行中的未来梯度仍按 $(a_0-v_0)A_i^\nabla+v_0 S_i^\nabla$ 计价，其中 $S_i=A_i+V_i$。第一项使用原 gradient，第二项使用 [linked_lag 单价](../linked_lag/prices.json) 的 parts 末列。前者与 $F_i(y)$ 共用 $a_0-v_0$ 变差，后者只乘 $v_0$ 变差。

[bound.py](bound.py) 经 [inputs.py](../free_mean/inputs.py) 安装新支撑线后，调用 [原四项正向力估计](../late_dual/bound.py)。只将函数 boundary 置零，因为整个边界已在 (2) 单独保留。首四项收费为 $F_i(y)$，第五项恰为 (2) 的积分费用。三角面使用 $\rho$ 的端点凸上包与各自核的 Bernstein 重心。原程序对 $F_a$ 的四项价格使用整格时距上端，积分内的时距 $d=t-y$ 则保留在 $h d(\exp(h R d)-1)/(h R d)$ 中，这里 R 是在 y 的早组频率和。其对 d 凸。中间格沿用原条件指数四分法。没有将边界的变差再付一遍。

## 2　从双传播核投影到同一 z

[project.py](project.py) 按原 [second.py](../collapse/second.py) 的顺序处理。以下只描述 $a_0 e^{W(t)}$，实际再乘 $2q_i$ 与所选比例。

**264 个三角面。** 令 $x-y=p+\lambda,\ t-y=n+\rho$，三角坐标为 $s=\min(\lambda,\rho),r=|\lambda-\rho|$。以 $\eta=1$ 表示 t_high，否则为零。于是 $\rho=s+\eta r$，$z=x-t=p-n+(1-2\eta)r$，$W(t)=hR(n+\rho)$。设 $J=e^{hRn}$，$L_*=e^{hR}$，用弦线 $J[1+(L_*-1)\rho]$ 逼近。对原 18 阶三角 Bernstein 基 $B_{ij}$，
$$
 \int_0^{1-r} B_{ij}(s,r)ds = B^{19}_j(r)/19 .
$$
乘入上述弦线后，向 20 阶的一维索引 $j,j+1$ 分别贡献
$$
 \frac{J}{380}\big[20-j+(L_*-1)(i+1)\big],\qquad
 \frac{J}{380}(j+1)[1+\eta(L_*-1)] .
$$
当 $\eta=1$ 反序，并移到 $p-n-1$ 格。控制修正沿用原面矩阵，另对 $a_0-v_0$ 核验全部系数并沿用双倍截断预算。

记 $\epsilon$ 为原核均匀残差，$S=10^{38}$ 为原指数求值分母。弦线的最大偏差不超过 $J L_* (hR)^2/8$，指数因子各自误差 $2/S$，代码核验其近似均小于 8，取乘积误差 $40/S$。两项乘 $\sum|a_{ij}|/380$，另加 $\epsilon e^{hR(n+1)}/2$。这控制投影余项的绝对积分，无需知道物理相关的符号。

**80 个中间格。** 置 $x=l+p+u,\ t=l+n+w,\ y=l+v$，$u,v\in[0,1]$，$0\le w\le1$，若 $p=n$ 则 $w\le u$。原核的每个指数项可写成
$$
 c\exp\{a+b u-hR v+hB w\}.
$$
R 与 B 分别为 y 和 t 的整组频率和，包含 i 与 j。a 和 b 在代码中以 $250000$ 为分母记整数。先重组未积掉 v、w 的指数，再代回原积分，核验所得 Counter 与原始汇总完全一致。令 $P=Q-B$，正中间腿的相对时刻为 $m_b$。则
$$
 W(t)=h\left[P(n+w)-R v-\sum_{m_b>0}q_bm_b\right].
$$
积分 v 给出 $(1-e^{-2hR})/(2hR)$。置 $u-w=r-\ell$，$r\in[0,1]$，$\ell=0,1$，当 $p=n$ 只取零。剩余因子除常数外为
$$
 e^{hQ(\ell-r)}
 \int_{I_\ell(r)} e^{(b+hQ)u}\,du,\qquad
 I_0=[r,1],\quad I_1=[0,r].
$$
程序核验 $b+hQ>0$，直接写出两端指数，投影到 $p-n-\ell$ 格并按 [原 20 阶一维指数核](../six/kernel.py) 的 powers 逐项收取 Taylor 与定点余项。消去 v、w 的过程中没有对原核预先取绝对值。

每行投影乘 $2q_i$ 后的系数再向下截断到 $10^{-36}$。每个格的误差增加 $10^{-36}$，因为一维基非负且和为一。最终乘以相应格原力的绝对上界，即普通力半径加中心模长。选定参数下投影误差总和不超过 $1.576000\times10^{-9}$，已包含在 pairs_new。

## 3　共用力、梯度和局部区间

每行按一个常数 $\alpha\in[0,1]$ 用 (2)，其余 $1-\alpha$ 保留原估计。对原早端 $R_j^E=B_j^E+G_j^E$ 的控制系数向量 b，只把投影加到 $B_j^E$ 的系数得到 $\widehat b$。梯度 $G_j^E=2\mu f_j\partial_{-j}P_{hz}Z$ 仍只乘 b。按 [共同质量](../common_mass/PROOF.md)，同一时距的 $B_j^E$ 中有一个与 j 无关的加数。设 r、s 分别为 [原力](../free_mean/early.json) 与 [删掉共同项后的力](../common_mass/early.json) 的 force 半径。二者具有同一中心 $c_j$。在八等分后的每个一维控制点重做
$$
 \min_{\sum u_j=0}\sum_j r_j|\widehat b_j-u_j|+s_j |u_j|.
$$
其一维对偶正是 [combine.minimum](../free_mean/combine.py)。中心项为 $\sum_j c_j\int\widehat b_j$，最后单独取模。原早端费用和中心的模均先按未舍入值扣除。没有对同一项使用两次共同质量优惠。[alpha.json](alpha.json) 是有理分子，分母为 $10^{12}$，202 行全转移，9 行部分转移，其余 133 行保持。浮点线性规划仅提议参数。

[local.py](local.py) 对每个子格进一步利用 [终端权衰减](../decay_lag/PROOF.md)。设其正上解为 $\sum_{j=0}^3 a_j U^j$，$U=Y^2+.115\|X_\perp\|^2$，其中 $a_3=T_8(3b_3hz)\in[0,1]$，因 $3b_3hz<1$ 可按交错级数验证。将真实 $P_{hz}Z$ 写成此上解乘一个取值在 $[0,1]$ 的不变乘子。沿用 [有符号纯高斯项](../early_gauss/PROOF.md) 的区间分解，四次幂表中只有最高项携带中心。若 $p_0,\ldots,p_3$ 为相应表的 powers，得到以 $a_3 c_i$ 为中心、$\sum a_j p_j$ 为半径的区间。改回统一中心 $c_i$ 后，半径至多
$$
 |c_i|+\mathcal Q_3(p_0,p_1,p_2,p_3-|c_i|).
$$
末项非负由程序逐表验证。两套力表分别使用此估计。梯度上端按 [原式](../early_ibp/PROOF.md) 对时距显含 $z C_i(hz)$，其余上端保持整格值。每个子格只需取覆盖右端的最小斜率，线性 z 在第 w 个子格第 n 个 20 阶 Bernstein 基下的平均为 $(w+(n+1)/22)/8$。在上一版的两个费用扣减时先各减去 $10^{-20}$ 以保护向上舍入。

## 4　核算与限制

从仓库根运行下列命令，分别对照 [checked.json](checked.json)、[local.json](local.json)、[audit.json](audit.json)。首条命令附加 --propose 可另提议比例，复算无需求解器。

~~~powershell
python -B -X utf8 goal03_dynamic/face_lag/bound.py
python -B -X utf8 goal03_dynamic/face_lag/local.py
python -B -X utf8 goal03_dynamic/face_lag/audit.py
~~~

[audit.py](audit.py) 另用三角形 Dirichlet 一二阶矩核验弦线投影的质量和一阶时距矩，264 行有理数完全相等。中间格直接在原 $u,w$ 区域内对 1 与 $x-t$ 乘指数做 96 位十进制积分，不用折回坐标，80 行最大差 $1.069\times10^{-35}$ 以下。该交叉检查只作诊断，证书使用有理余项。

无新增抽样或物理轨迹。沿用上游静态证书条件，核展开及算术误差已收费。此处只处理原连续稳态 A 的六零模传播项，其他历史、制备与离散时间步偏差仍须分别控制。没有由此取得相机 KL 的正下端，不能重开 Phase 03 或通过 Gate D。
