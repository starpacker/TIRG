# 在最早时刻消去反向得分

原三维连续稳态上，六个零模所在的双漂移项可以部分改用前向切流和同刻力矩来控制。固定 [late 的系数](../late/params.json)，该项的上界从 $10.452643$ 降至 $9.538637$，同一分解的整个扇区上界为 $19.676578$。这里单位为 $10^{-6}$。仍未知该扇区的真实符号，无法据此重开 Phase 03。

## 1　早端积分的恒等式

沿用 [collapse](../collapse/PROOF.md) 的帧时间、$h=1/250$、四槽 $acdd$、$q_i=K_i+2.974$、$Z=Y^6$。对固定帧表、$x,t,j$，$\tau_j>t$，令
$$
 L(s)= E\left[\prod_{b\ne j} X_b\big(\min(t,\max(s,\tau_b))\big)\ D_j(X(t)) Z(X(x))\right],\qquad 0\le s\le t .
$$
写 $S(s)=\{b\ne j:\tau_b<s\}$。在 i 属于 S 的开段上，$A_i(s)$ 记将 $L(s)$ 中指定的 $X_i(s)$ 换成 $D_i^-(s)$ 的期望。只取双漂移部分。含 $\partial_{-j}P_{h(x-t)}Z$ 的原梯度项保留以前的费用。

在未来路径固定时反向演化最早的整组场腿。反向生成元对其乘积按 Leibniz 展开，因为各槽没有反向波矢对，重复 d 也无二次变差缩并。随 s 增大，反向演化时长减少。故
$$
 L'(s)=h\sum_{i\in S(s)}(q_i L(s)-A_i(s)),\qquad
 h E_\tau(s)\sum_{i\in S(s)}A_i(s)=-\frac d{ds}\big(E_\tau(s)L(s)\big).
$$
第二式沿 s 积分只留 $L(0)-E_\tau(t)L(t)$。若分段，$\tau_i$ 及中间帧边界左右相消。直接对两端分别取绝对值损失 $O(1)$，而原表达式带小因子 h。另有 [式 (2)](../collapse/PROOF.md) 的 b 转移使部分核发生变化。以下将两个问题一起处理。

记 $H_i(s)$ 为给定 $X(s)$ 的条件期望，内部乘积是 L 的被积函数删掉 $X_i(s)$。令
$$
 F_i(s)=\mu[D_i H_i(s)]+2\mu[\partial_{-i}H_i(s)].
$$
稳态分部积分 $D_i^-=2q_i X_i-D_i+2\partial_{-i}\log\mu$ 给出
$$
 A_i(s)=2q_i L(s)-F_i(s),\qquad L'(s)=h\left(\sum_{i\in S(s)}F_i(s)-Q(s)L(s)\right),\qquad
 Q(s)=\sum_{i\in S(s)}q_i .
$$
导数按实正交坐标的复双线性延拓。平移、反射对称性保证原相关为实。对 $y\le s\le t$ 置 $W(s)=h\int_y^s Q(r)\,dr$。精确得到
$$
 L(y)=e^{W(t)}L(t)-h\int_y^t e^{W(s)}\sum_{i\in S(s)} F_i(s)\,ds .
 \tag{1}
$$
这一步只需对原始核每一行的剩下三条腿作连续推进。给出带 b 修正的行时，两条余腿都在 t，$S(s)$ 只有原 i，直接使用同一式。对中间帧，腿在各自开始移动的时刻加入 S。迭代期间没有对反向速度或得分求导。截断和取极限由 [collapse 第一节](../collapse/PROOF.md) 相同的稳态矩及一阶切流界保障，具体绝对矩见下一节。

端点 L(t) 的非零腿全在 t。使用 [strong_score/early](../strong_score/early.py) 中同刻 force 半径加 center 绝对值，此处无需另加 $\partial_{-j}PZ$。程序也允许直接对 $\mu[D_j f_j U^m]$ 的绝对值以 Cauchy 估计后配 [短时上解](../decay_lag/PROOF.md)。其中 $f_j=\prod_{b\ne j}X_b$，$U=Y^2+.115\|X_\perp\|^2$，$m=0,\ldots,3$。上解用于绝对值 Cauchy 时取 $\mu[|D_j f_j|U^m]$。两种估价取小。

## 2　每个 F 的四个价格

物理时刻为 $hs\le hr_k,hr_l\le ht\le hx$，k,l 是删去 i,j 后的两条腿。$J_{v,u}$ 表示从帧 u 到帧 v 的真实切流，$\|J_{v,u}\|\le1$。以下记 $[A]_{p,m}$ 为 $(E|A|^p|Y(x)|^{2m})^{1/p}$ 的上界。A 是单一时刻函数时，使用 [Q](../decay_lag/price.py) 作用于其同刻绝对 p 次矩乘 $U^0,\ldots,U^m$ 的表，再取 p 次根。帧距一律用上端。以下 p 和 m 满足 $\sum 1/p=1$，$\sum m/p=3$，若只剩 $Y^5$ 就改为 $5/2$。

1. $D_i(s)D_j(t)X_k(r_k)X_l(r_l)$ 直接用 [方向分块](../pair_orbit/PROOF.md) 的前两行。两力都是正向力，可以互换角色。单力平方用 [strong_angular](../strong_angular/force.json) 两列取小，四次与联合力采用 [strong_score](../strong_score/force.json) 和 [joint_forces](../joint_forces/PROOF.md) 取小。仅在同刻时才把一条腿并入力，若两条都并入则用 $[D_i]_{2,4}[D_j X_k X_l]_{2,2}$，或时间互换后的版本。不同角向分块的各上界分别覆盖同一物理期望。

2. 导数打在 $D_j$ 上。置 $M_j=\nabla D_j$ 为行，$C_i=(DB+q_i I)e_{-i}$ 为列。令 $n(i|j)$ 是固定有向 j 后 i 的可能有向数，两个不同标记时为 $24/N_j$，$N_a=6,N_c=24,N_d=12$，重复 d 时为 1。由正交性和切流收缩，
$$
 \sum_{i\mid j}|M_j J_{t,s} e_{-i}|^2\le \|M_j\|^2 .
$$
全立方群平均，先对切流与两条场腿作 Hölder，再在切流平方中使用这一约束。可取
$$
 2\min_{p=2,3,4}
 [\|M_j\|]_{2,p}\,[X_k]_{4,6-p}\,[X_l]_{4,6-p}/\sqrt{n(i|j)} .
$$
另一界分离输入方向。变常数公式
$$
 J_{t,s}e_{-i}=e^{-h q_i(t-s)}e_{-i}
 + h\int_s^t e^{-h q_i(u-s)}J_{t,u}C_i(u)\,du
$$
使该向量在 $e_{-i}$ 正交补上的长度 $H$ 满足 $H\le\min(1,h\int_s^t\|C_i\|du)$。平行部分把上式的行范数换为 $|M_j e_{-i}|$ 并移除方向数因子。再加正交补部分
$$
 2[\|M_j\|]_{2,4}\sqrt{h(t-s)}
 \sup_{u\in[s,t]}[\|C_i(u)\|]_{2,1}^{1/2}
 [X_k]_{8,3}[X_l]_{8,3}.
$$
这里用了 $H^4\le(h\int_s^t\|C_i\|du)^2$，没有假设切流与被乘场独立。

3. 打在 $X_k(r_k)$ 上。若 $r_k=s$ 则为零。否则 $k\ne-i$，在前式中投影到 k 并固定有向 i 后对 k 的可能方向平方求和。由三角不等式和 $J$ 收缩，得到
$$
 2h(t-s) \sup_{u\in[s,t]}[\|C_i(u)\|]_{2,4}
 [D_j]_{4,1}[X_l]_{4,3}/\sqrt{n(k|i)} .
$$
打在另一条余腿上的项另计。只在必定同刻的余腿上取零。

4. 打在 $Y(x)^6$ 上。用 [grad_y_ext](../grad_y_ext/PROOF.md) 的非零模至零模切流斜率 $c_i$，得 $12h(x-s)c_i[D_j]_{2,3}[X_k]_{6,3}[X_l]_{6,3}$。

### 静态行矩

[row.py](row.py) 改用固定输出 j、输入 $j-r$。沿用 [jac_cost](../jac_cost/PROOF.md) 的展开和 $d=3/2$ 的稳态消去，只需将原来平均的三项替换为
$$
 E_j\,1_{\{|j-r|\le3\}} (1,b,b^2),\qquad b=.824+.36(j-r)\cdot r.
$$
线性场系数取绝对值后乘 $|Y|$，不要求其非负。纯均匀场用 $s_1Y+s_2Y^2\le-s_1^2/(4s_2)$，其中 $s_2<0$。行范数保留全部输出减输入频率，包括球外平方卷积。单独的 $M_j e_{-i}$ 有 $r=i+j$，非零且 $K_r$ 为 9 或 72，均为单一立方轨道。对该轨道均匀权重 W，分别对
$$
 (|Y|+|.824-.36i\cdot r|)|\phi_r|,\qquad |(\phi^2)_r|/2
$$
用 jac_cost 的 field 和 projected + square 估算加权平方，再按二范数求和。同刻 $[X_k]_{4,m}$ 的输入使用 [late_fields](../late_fields/check.py) 的比较耦合，但这里传入的是完整 U 权。

## 3　先按时距积分，再取双漂移费用

对每条在 t 前开始移动的腿 a，写 $d_a=t-\max(\tau_a,y)$，$d=t-y$，$W_*=h\sum_a q_a d_a$。由凸性，$W(t-u)\le W_*(1-u/d)$。取 $F_a$ 上述四项之和的统一上端 $f_a$，在 (1) 中该项的费用不超过
$$
 h d_a f_a \exp(W_*(1-d_a/d))\,
 \frac{\exp(W_*d_a/d)-1}{W_* d_a/d}.
$$
比值在零处连续延拓为 1。最终付 $f_i+2q_i|L(y)|_{\rm upper}$。这与无条件分别支付两个边界不同，短时间保留了位移的小量。

有中间腿的格写 $y=l+v,t=l+n+w,x=l+p+u$。依 [second.py](../collapse/second.py) 汇总后的核，对固定 u 正比于 $\exp(h(-R v+B w))$，R 是早组频率和，B 是晚组频率和；$0\le v\le1$，$0\le w\le1$ 或 $0\le w\le u$。这里公共因子可带符号。$F_a$ 的价格先取整格上端。上式中 $d=n+w-v$，中间 m 腿的 $d_a=n+w-m$。所得价格随 w 增大、随 v 减小而增大。可直接用积分形式 $\int_0^{d_a}\exp(W_*(1-s/d))ds$ 验证。因此 w 截短到 u 的条件平均不超过全区间平均。程序将 v 和 $1-w$ 各四等分，使用每格较大端。概率质量正比于 $\exp(hR(1-k/4))$ 或 $\exp(hB(1-k/4))$，分子向上包、分母向下包。这给出每个 u 都有效的统一平均价格，可以乘原有符号核的一维绝对质量上包。

无中间腿时所有 $d_a=d=n+\rho$。由指数凸性，$\rho\in[0,1]$ 的价格取两端线性插值就足够。令三角形变量为 $(s,r)$，$\rho=s$ 或 $s+r$。18 阶 Bernstein 基函数 $(I,J)$ 归一化后的 $\rho$ 平均为 $(I+1)/21$ 或 $(I+J+2)/21$。先按每个合并控制系数的绝对值和上述平均累加，另外的均匀误差取 $\rho=1$。以同一绝对质量上包为分母得到有效平均系数，再乘以向上舍入的原行质量。[bound.py](bound.py) 检验该质量不大于 late 报表。含 b 的 45 格全部重建 $10^{-15}$ 缩放、重复 d 的重数和矩阵舍入费用。

[bound.json](bound.json) 的每行 upper 在含 b 的 45 格保留最大时距价，故仍允许改动同一族的 b。其他格可用上述积分价。fixed 的 45 格也使用实际重心，仅适用当前 [参数](../late/params.json)。两者分别与原格的 drift 取小。梯度、其他扇区和比较耦合预算都未改动。该改进是绝对值上包，不提供符号下界。

## 4　复算

从仓库根目录执行 python -B goal03_dynamic/late_dual/verify.py。程序在两个独立 Python 进程中重算静态输入与 344 格结果，逐项比较 JSON。指数参数均在 $[0,2]$，取 20 阶部分和向下包，加 $2x^{21}/21!$ 向上包。分数根的浮点值仅用于猜测，逐个以有理幂核验向上方向。
