# 共同多时矩连接早端与晚端

同一原相机六零模传播项的绝对上端从 $11.380469$ 降到 $10.324012$，单位 $10^{-6}$。早晚端确有可利用的有符号约束，但其新增收益只有约 $.008$。主要改进来自保留帧格内的真实时距。两项合用仍不能判定该项符号。

## 1　被一次传播分开的同一场矩

沿用 [早端](../balance/REPORT.md)、[晚端](../late/REPORT.md) 及 [45 个可移动三角面](../collapse/PROOF.md)。$h=1/250$，$0\le t\le z\le4$ 以帧计，P 的下标为真实时距。$H=X_aX_cX_d^2$，$Y=X_0-.824,\ Z=Y^6$。将已标记槽 i、b 删去后的乘积记作 $f_{ib}$，只删 i 记作 $f_i$，重复 d 先按槽区分。$q_i=K_i+2.974,\ Q=\sum_i q_i,\ Q_i=Q-q_i$。$D_i=B_i+q_iX_i,\ D_i^-=L^- X_i+q_i X_i$。以下复坐标最后取实部。

对 $U=X_i$ 或 $D_i^-$，考虑
$$
 B_U(t,z)=\mu\{U P_{ht}[f_i P_{h(z-t)}Z]\}.
$$
在 t 微分，$P_{h(z-t)}Z$ 的自身演化与外层生成元中对应项抵消。原剩余腿无相反动量对，故
$$
 \partial_t B_U=-hQ_i B_U+h\sum_{b\ne i}\mu[U P_{ht}F_{ib}],
 \quad F_{ib}=f_{ib}(D_b P_{h(z-t)}Z+2\partial_{-b}P_{h(z-t)}Z).
$$
这一步不对反向漂移求导。与原传播分解相同，可先截断后利用有限稳态多项式矩、得分矩和切流界去截断。

记 $T_{ib}=\mu[X_iP_{ht}F_{ib}],\ A_{ib}=\mu[D_i^-P_{ht}F_{ib}]$，$V_{ib}=2q_iT_{ib}-A_{ib}$。早端 $M=\mu[H P_{hz}Z],G_i=\mu[D_i^-f_iP_{hz}Z]$，晚端 $M_i=\mu[X_iP_{hz}(f_iZ)],C_i=\mu[D_i^-P_{hz}(f_iZ)]$。两种 U 分别给
$$
 e^{hQ_i z}M_i-M=h\sum_{b\ne i}\int_0^z e^{hQ_i t}T_{ib}\,dt,\qquad
 e^{hQ_i z}C_i-G_i=h\sum_{b\ne i}\int_0^z e^{hQ_i t}A_{ib}\,dt .
$$
以 $R_i^L=2q_i M_i-C_i,\ R_i^E=2q_i M-G_i$ 作差得第三个约束
$$
 e^{hQ_i z}R_i^L-R_i^E
 =h\sum_{b\ne i}\int_0^z e^{hQ_i t}V_{ib}\,dt.                 \tag{1}
$$
这个连接保留同一 t 和 z。没有把正时距的两个场矩强制设成相等。

## 2　同一张三角面上的三种费用

除了原有八阶多项式 $b_i$，再引入八阶 $d_i$，只在 $i=a,d$ 且 $z\in[0,3]$ 使用。把 (1) 左边减右边乘 $d_i(z)$ 加到原式，早端 $R_i^E$ 系数减 $d_i$，晚端 $R_i^L$ 在公共指数内的系数加 $d_i$。故三个晚端系数为
$$
 b_i-c_i,\qquad d_i-c_i-hp_i,\qquad p_i'+hQp_i+2q_i c_i .
$$
这里 $c_i,p_i$ 指原晚端控制。早端 $R_i^E$ 的静态中心仍乘有符号积分。若原合并控制为 O，$\mathcal B$ 是 [原三角面矩阵](../collapse/transport.py) 含标记重数的传输，则同一 Bernstein 系数中要支付
$$
 a A_{ib}+v V_{ib},\qquad
 a=O-\mathcal B b_i,\quad v=-\mathcal B d_i .
$$

分别记 A、V、$A+V=2q_iT$ 的绝对上端为 $p_A,p_V,p_S$。A 沿用 [原价格](../diagonal_force/prices.json) 的漂移与梯度之和。对 F 中只含 $D_b$ 的一项记上标 D，真实稳态分部给
$$
 V_{ib}^{D}=\mu[D_iP_{ht}F^D_{ib}]+2\mu[\partial_{-i} P_{ht}F^D_{ib}] .
$$
它正是 [最早端分部](../late_dual/PROOF.md) 中的四项，不需要再加该处最后一项 $2q_i|L|$。前四项之和用于 V，最后一项用于 S。S 的漂移部分还可由 Cauchy 按
$2q_i[E|X_i(0)|^2 |Y(z)|^8]^{1/2}[E|D_b(t) f_{ib}(t)|^2 |Y(z)|^4]^{1/2}$
取小。这里和下文的随机变量括号内均为帧时刻。

未来导数部分单独计算，避免二阶切流。设 $k,l$ 为剩余两槽，$x_*$ 和 $t_*$ 分别上包 z 和 $z-t$（以帧为单位）。按原 [非零模敏感度](../grad_y_ext/PROOF.md) 及 Hölder 的 $2,6,6,6$ 四指数，令
$$
 [X_a]_{p,3;u}=\mathcal Q_3((\mu|X_a|^p U^m)_{m=0}^3,u,0)^{1/p},\qquad
 U=Y^2+.115\|X_\perp\|^2 .
$$
$\mathcal Q$ 是 [终端 Y 权的真实上界](../decay_lag/PROOF.md)。于是 S 的梯度部分上端为
$$
 24q_i h t_* c_b(ht_*)\,
 [X_i]_{2,3;x_*}[X_k]_{6,3;t_*}[X_l]_{6,3;t_*}.
$$
三条场腿依次承担 $|Y|^3,|Y|,|Y|$，最后的六范用于切流从 b 到零模的投影。V 的梯度部分至多是 S 和 A 梯度上端之和。程序取 [改进的双漂移输入](../tilted_dual/PROOF.md) 并更换正向力二矩为同一基线的 force_rms。

先对三种价格各自与另两项之和取小，记为 $A_*,V_*,S_*$。定义非负数
$$
 x=(A_*+S_*-V_*)/2,\quad y=(V_*+S_*-A_*)/2,\quad
 z_*=(A_*+V_*-S_*)/2 .
$$
所求价格至多为 $x|a|+y|v|+z_*|a-v|$。若 a 和 v 异号即为逐项价格，同号时先以二者模长较小者支付 $A+V$，其余各自支付。程序将其编码为原索引 n、$n+344$、$n+688$ 的三个绝对积分。第三条面使用 $\mathcal B(b_i-d_i)$，矩阵舍入误差按两倍的最大控制量收费。其余 299 行逐项保持。所有 LP 仅提议系数，最终使用有理数回代。

## 3　指数核与格内时距

原晚端统一用每个帧格内的指数最大值。现在写 $r=hQ_i,\ z=p+v,\ 0\le v\le1$。对于 N 次 Bernstein 基 $B_{N,j}$，逐基积分等于
$$
 \int_0^1 e^{r(p+v)}B_{N,j}(v)dv
 =\frac{e^{rp}}{N+1}\sum_{n=0}^\infty
 \frac{r^n}{n!}\frac{(j+1)_n}{(N+2)_n}.
$$
括号为上升阶乘。$rp<2,\ r<.4$，分别保留 35 和 22 阶，尾部各用两倍首个遗漏的指数级数项上包。

固定控制后另将每个帧格等分八份。程序对每整组带符号控制先以 de Casteljau 有理细分，再对各子格取绝对值。早端中心与每格原有符号积分相同。晚端沿用上式，把 p 换成新的左端，局部 r 换成 $r/8$，计入子格长度。此处分别保留 34 和 20 阶，尾法相同。晚端 $C_i,M_i,R_i^L$ 价格在每个区间重新调用原 [晚端梯度公式](../late/REPORT.md)。对实际时距 s 还用 $\|J_{s,t}\|\le e^{-(s-t)}$，得到
$$
 \int_0^s e^{-q_i t-(s-t)}dt
 =e^{-s}\frac{1-e^{-(q_i-1)s}}{q_i-1}.
$$
在 $q_i[1-(q_i-1)s]>1$ 的本题时窗内该式递增。取右端，第一因子用二次 Taylor 上包，余下因子用指数的四次上包积分。列矩覆盖从零到该右端的完整时距范围。每项可与原整格上端取小。更新总费用时先从旧上包减去未舍入的四项旧费用再加入新值。

| 基线与修改 | 无新增连接 | 加上式 (1) |
|---|---:|---:|
| 原整格指数，各自重算控制 | 11.380469 | 11.365897 |
| 逐基积分，使用原基线控制 | 10.658471 | 10.657543 |
| 逐基积分，各自重算控制 | 10.635233 | 10.627288 |
| 上一行固定控制，八等分 | 10.331570 | 10.324012 |

上端单位为 $10^{-6}$。新连接不改变中间帧的价格，在高度重叠的控制间增益有限。数字是已构造的不等式上端，未证明 LP 在任意函数类中最优。这里未新增随机样本、轨迹或时间离散。没有解决初态和时间步误差，不能据此重开 Phase 03。

## 4　复算与后续接入

在新 Python 进程从仓库根依次复算，各命令对应下列文件。

| 命令 | 回执 |
|---|---|
| python -B -X utf8 goal03_dynamic/linked_lag/check.py --prices | [prices.json](prices.json) |
| python -B -X utf8 goal03_dynamic/linked_lag/check.py | [combined.json](combined.json) |
| python -B -X utf8 goal03_dynamic/linked_lag/weight.py --plain | [plain.json](plain.json) |
| python -B -X utf8 goal03_dynamic/linked_lag/weight.py | [weighted.json](weighted.json) |
| python -B -X utf8 goal03_dynamic/linked_lag/subcell.py --plain | [subcell_plain.json](subcell_plain.json) |
| python -B -X utf8 goal03_dynamic/linked_lag/subcell.py | [subcell_weighted.json](subcell_weighted.json) |

前三个控制方案的原始系数在 [params.json](params.json)、[plain_params.json](plain_params.json)、[weighted_params.json](weighted_params.json)，分别用 check.py、weight.py --plain、weight.py 另加 --propose 得到。不同求解器的提议可以不同，无需重新求解来核验上表。运行 python -B -X utf8 goal03_dynamic/linked_lag/audit.py，以更长级数复核 1512 个指数价格、45 个三价面，并以普通幂基独立检查 192 个细分多项式块。

将本目录加入模块路径，在新进程导入 weight 及 subcell。传入与 diagonal_force/prices 同结构的 data，先用 m,pr=weight.configure(data,links=True) 建立表，再以 m.propose(pr) 提议控制或直接读取现有参数 params，使用 result=m.run(pr,params) 有理回代。最后调用 subcell.finish(data,params,result,links=True) 复核格内费用。如使用同一物理过程的新表，原 S、V 界有效，也可通过 configure 的 dual 参数另行传入以三角面原索引作键的 V、S 上端。subcell 可选 fields、cols、more 三项依次替换 tilted/direct、tilted_jac/checked 的 upper 列、tilted/terminal。
