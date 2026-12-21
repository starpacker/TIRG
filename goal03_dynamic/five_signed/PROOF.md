# 五零模扇区的同刻接触与有符号传播差

研究对象是[原五零模](../five_zero/PROOF.md)中独立的十次项 $J_5$，包含准备段 $x<0$，沿用原曝光词、归一化和主动稳态。这里的同刻投影与 [static_bridge](../static_bridge/) 的全响应同刻账重叠，不能相加。全程没有新增抽样、轨迹、时间离散或确认数据。

## 1　把真实历史缩到同刻

沿用 [five_force](../five_force/PROOF.md) 的无序对与反向标记。设 $Y=X_0-.824$，$m=2.974$，$h=.004$，$q_i=m+9|i|^2$，$D_i=B_i+q_i(X_i-.824\,1_{i=0})$，$D_i^-=D_i-2v_i$，$v=B-\nabla\log\mu$。取 $k$ 为已分裂根，$p+r=k$ 非零，$i$ 为被微分的未分裂腿，$\ell,n$ 为两个剩余未分裂槽。使用帧为时间单位，实际时间均乘 h。两个剩余腿的时刻 $r_b$ 在 $[y,x]$，或者为端点，或者为中间帧。原动态项为有符号核乘 $H(x)$，其中
$$
 H(t)=\operatorname{Re} E_\mu
 \left[D_i^-(X(hy))\,Y(ht)^5 X_p(ht)X_r(ht)
 \prod_b X_b(h\min(t,r_b))\right],\quad y\le t\le x.
$$
令 $A_t$ 为 $r_b>t$ 的槽集，$F_t=Y^5X_pX_r\prod_{b\in A_t}X_b$，
$$
 \nu_t=5m+q_p+q_r+\sum_{b\in A_t}q_b
      =4m+q_k+\delta+\sum_{b\in A_t}q_b,\qquad \delta=m+q_p+q_r-q_k .
$$
在没有穿过中间帧的区间内，固定已停止的历史，应用真实正向生成元 $L=\Delta+B\cdot\nabla$。得到
$$
 H(x)=e^{-h\int_y^x\nu_s ds} H(y)+h\int_y^x e^{-h\int_t^x\nu_s ds}
 \operatorname{Re} E_\mu\left[D_i^-(X(hy))
 \prod_{b\notin A_t}X_b(hr_b)\,(L+\nu_t)F_t(X(ht))\right]dt . \tag{1}
$$
在中间帧两个表达式连续，不另付点质量。多项式先局部化，借稳态各阶场矩与标记的四阶矩去截断。反向标记始终在最早时刻，不对它作导数。

写 $V_A=\prod_{b\in A}X_b$，$V_{-b}$ 表示仅去掉一个指定槽。式 (1) 右侧的生成元缺陷为
$$
\begin{aligned}
 (L+\nu_t)F_t={}&(20Y^3+5Y^4D_0)X_pX_r V_A\\
 &+Y^5(D_pX_r+D_rX_p)V_A\\
 &+Y^5X_pX_r\sum_{b\in A}D_b V_{-b}\\
 &+2Y^5\sum_{b\in A}(1_{p=-b}X_r+1_{r=-b}X_p)V_{-b} .
\end{aligned}
$$
没有其他相反对。重复槽按位置计数。扩散的系数为一，交叉项系数为二。这里把真正三维 B 留在所有 D 中。

## 2　核的推送和同刻分部

[transport.py](transport.py) 以 $D=250000$ 和千分率的整数频率计算，例如 $\exp(-h\nu u)$ 写成 $\exp(-1000\nu u/D)$。每格输入都是 [原 114 组](../five_force/grouped.py) 的有理指数和。对固定失谐，记 $\nu$ 为五零模、分裂对和原时刻在 x 的未分裂腿的频率和，以下公式暂用物理频率。

* 只有两端时，写 $x-y=k'+u,\ t-y=p'+w$。对 $p'=0,\dots,k'$ 积分 u，范围 $[0,1]$，仅末格下限改成 w。乘子为 $h\exp[-h\nu(k'+u-p'-w)]$。
* 有中间帧时，写 $x=l+k'+u,\ y=l+v$，中间位置 $l+b_j$，最早中间位置记 $\ell'=\min b_j$。原系数带 v 的归一化权 $hR e^{-hRv}/(1-e^{-hR})$，R 是原 y 端标记与同端腿的频率和。若 $t=l+p'+w,\ p'\ge\ell'$，保留该权，已停帧保留原位置。u 的范围同上，乘子另带 $\exp[-h\sum_{b_j>p'} q_j(b_j-p'-w)]$。
* 在首个中间帧之前，写 $t-y=p'+w$，$p'<\ell'$。全部中间腿在 t 上。u 积满整格，v 积满整格至多到 $\ell'-p'-w$，乘子为
$$
 h\exp\{-h[\nu(k'+u-p'-w-v)+\sum_j q_j(b_j-p'-w-v)]\}.
$$
程序用 Laurent 多项式整除消去归一化分母，逐项断言余数为零。此时正好可与两端情形的有符号核合并。

每次只有相同物理时间和标记才合并，允许共同平移时间原点与有符号轴置换。所有积分都是一次多项式乘指数的原函数。变换后以 $t-y\downarrow 0$ 的核除 h 得到 $H(y)$ 的系数 S。原反向核 I 和式 (1) 余项核 J 逐个满足 $\int I=S+\int\nu_t J$，因为在常数历史上 $1=e^{-h\int_y^x\nu}+h\int_y^x\nu_t e^{-h\int_t^x\nu}dt$。对所有 56 项（分裂、标记与失谐）逐个校验每个指数的有理系数恰为零。S 取有理 Taylor 区间。余项的每个失谐取同一 32 阶 Bernstein 基，先逐基对失谐取最大绝对值再平均，一致余项和舍入保护继承[五零模第 3 节](../five_zero/PROOF.md)。[核回执](transport.json) 内幅度是除去物理期望的系数。

同刻若取 $F=Y^5 X_pX_r X_\ell X_n$，有
$$
 \mu[D_i^-F]=2q_i\mu[X_iF]-\mu[D_iF]-2\mu[\partial_{-i}F].
$$
这是 $D_i^-=-D_i+2q_iX_i+2(\nabla\log\mu)_i$ 的分部。对每个分裂 k 和标记 i，可以选用此式或原来的 $D_i^-$。选择前者时首项与原同刻系数 C 合并为 $C+2\sum_i q_iS_i$。接触项仅在 $p=-i$ 或 $r=-i$ 时出现，指定一对至多出现一次。接触后剩下 $Y^5X_{k+i}X_\ell X_n$，故分裂 k 标记 i 与分裂 i 标记 k 的接触项先作有符号和。相同 i 和 k 只使用一次合并系数，重数已含在上游。

[focus.py](focus.py) 用原二次场同刻价给公共项、原二次场 $L^{4/3}$ 价乘标记 $L^4$ 给一阶漂移。[pairing.py](pairing.py) 将接触项按无序根对收集，其八腿同刻积在原高斯比较下奇零模期望为零。剩余位移项用下节普通场块的 $r=8$ 费用。所有 $2^7$ 种分部选择均为确定性不等式，取其中较小者。读入 [cost.json](cost.json) 里独立计算的公共与正反力费用，只替换其原接触费用。最佳值见 [pairing.json](pairing.json)。

## 3　各时刻的乘积费用

沿用 [Stein 同一耦合](../stein/PROOF.md) 与 [free_mean 的输入](../free_mean/inputs.py)，写 $Z=.824e_0+G$、$X=Z+W$、$s=\|W\|,\ w=\|W_\perp\|,\ T=\|\nabla W\|^2$，$\alpha=.66871$。[十六阶附表](../transverse_tilt/extended.json) 的位移混合矩与这些证书属于同一耦合。另取 $S=\|s\|_{14}$ 的上端，$C_p=\|\|N\|_{\rm HS}\|_p^2+14\|\|N\|_{\rm op}\|_p^2$ 由同一附表给出。用[方向耗散](../burn_stein/PROOF.md)于 $s^{16}/16$，令 $x=E s^{16}$、$y=E s^{14}T$，$r=.00141911$。得到
$$
 x+\alpha y\le C_{28}(E s^{14\cdot28/26})^{26/28}+rE s^{15}
 \le (C_{28} S^6+rS^7)\sqrt x .
$$
末式由十四与十六阶对数凸性。于是 $x+\alpha y\le(C_{28}S^6+rS^7)^2<.691^{16}$。[focus.py](focus.py) 核验这个联合不等式也覆盖较粗的十六阶支持平面 $x/s_*^{16}+y/y_*\le1$，其中 $s_*=(r+\sqrt{r^2+4C_{16}})/2$，$y_*$ 来自表的第一行梯度。粗算只用 $s_*$，联合计价将其换为 .691。取 $x=0$ 时 $W=0$，非负阶按连续形式处理。

[cost.py](cost.py) 把缺陷的同期因子分块。含两力的项有八条剩余腿，早端 $D_i^-$ 和末端 D 各取四范，余下任一时刻的 n 腿积用 $16/n$ 范。只含早端力的项有七条剩余腿，末端块与其他块分别取 $r_x/n$、$r_y/n$ 范，$(r_x,r_y)$ 在 $(10,10),(10,12),(12,12)$ 中取较优者。剩余 Hölder 指数份额给早端 $D_i^-$，按倒数指数在二范和四范间插值。前后向可见腿的二范和四范均沿用 [five_force 第 3 节](../five_force/PROOF.md)，前向四范取 [paired_caps 的物理漂移](../paired_caps/moments.json)。所有跨时分配只据各时刻的平稳边缘，不假设独立。

具体的场块有三种，普通可见腿积、带二次卷积 $C_k(X)$ 的场积、带长度 $\|X\|_{E_k}$ 的场积。这里 $E_k=\{r\ne0:k-r\ne0,\ k-r\text{ 在球内}\}$ 限于球内 r。后二者分别按两腿和一腿计。用统一的逐点归一化 $|c_{pr}|\le1$，分裂力的和满足
$$
 \left|\sum_{\{p,r\}}c_{pr}(D_pX_r+D_rX_p)\right|
 \le\|D_\perp\|\,\|X\|_{E_k}.
$$
同刻 Y、可见腿、卷积和长度都按高斯加位移展开。逐项有 d 条位移时取 $R/d$ 范，$R\in\{10,12,14,16\}$，剩余高斯取 $\rho=(n/r_x-d/R)^{-1}$ 范。只保留可行分配。高斯为空可留未用份额。高斯和位移的有向轨道、混合项实结构与径向倾斜完全沿用 [five_force 第 2、3 节](../five_force/PROOF.md)。长度不分方向，用 $\|X\|_{E_k}\le\|G\|_{E_k}+w$。额外需要 $\rho>6$ 的双高斯或 $\rho>12$ 的混合时，只取
$$
 |C_k(G)|\le\tfrac12\|G\|_{E_k}^2,\qquad
 |\sum_{p+r=k}c_{pr}W_pG_r|\le w\|G\|_{E_k}.
$$
倾斜后长度的整数偶矩由复高斯指数模平方的生成函数给出，合并共轭权，按原增大方差计算到十六阶，夹在两偶矩之间则用对数凸性。接触项无卷积，按指示函数指定的单对取场积，用同一最大核上端，两个重复槽各付一次。

## 4　真实零模力和分裂力

写 $A(Z)=1.974 Z-Z^3/6+.02|\nabla Z|^2-2.974\cdot.824$，无截断的物理空间多项式。则
$$
 D(X)=\Pi\{A(Z)+1.974W-WZ^2/2-W^2Z/2-W^3/6
     +.04\nabla Z\cdot\nabla W+.02|\nabla W|^2\}.
$$
零模用投影前的空间一范，非零模长度用投影前空间二范。空间归一化积分。固定空间点时 Z 是均值 .824、方差 $V=\sum q_k^{-1}$ 的高斯，三维梯度三个分量相互独立、与 Z 独立、方差均为 $t=\sum K_k/q_k/3$。这是由立方对称和正负动量直接得到的。所有点矩用整数阶高斯与三维卡方矩。

**分离对照。** 设 $u=1,2$ 是空间范阶。$W^a Z^b$ 的概率四范用 $p=4(a+b)$ 的概率 Hölder。空间对 Z 各取 p 范。其余 a 个 W 若 $a/2+b/p\le1/u$ 直接用 $s^a$。否则展开成 l 个非零 W 和 $a-l$ 个零模，付
$$
 {a\choose l}122^{(l/2+b/p-1/u)_+}|W_0|^{a-l}w^l
$$
乘 Z 的 p 范的 b 次幂。此处用非零位移的空间无穷范 $\le\sqrt{122} w$，与二范插值。梯度项同理，$\|\nabla W\|_\infty\le\sqrt{122T}$，且 $E T^4\le81^3 E w^6 T$。交叉梯度取八阶 Z 梯度，额外系数 $122^{(u-1)/8}$。$A$ 四范直接由单点四阶矩。依次相加给 $\|D_0\|_4\le16.233$ 和 $\|\|D_\perp\|\|_4\le27.333$。这一路给 [cost.json](cost.json) 的较粗结果。

**同刻联合费用。** [joint.py](joint.py) 保留所有同刻位移。设停止在 t 以前的普通腿数为 $n_s$，它们占 $n_s/16$，反向标记占 $1/4$，余下 t 端份额 $\eta=3/4-n_s/16$。将上式的 $|W_0|^{a-l}w^l$ 或 $T^{j/2}$ 加入同刻位移块。取总条数 d 的位移 $R/d$ 范，$R=12,14,16$。另以 p 范付 Z 或梯度的 b 次幂，空间系数同上。剩余纯高斯场积取 $(\eta-d/R-b/p)^{-1}$ 范。无项时相应份额可为零。所有指数按有理数可行性筛选。$A$ 可从二至十二的偶数概率范中选择，其四范额外利用下述空间平均。

令 $f=A^2$，$C(z)$ 为相隔 z 两点白化的 Z 与梯度四维向量的交叉协方差。其算子范至多一。按标准高斯 Hermite 正交阶分解 f，n 阶交叉内积由 $C(z)^{\otimes n}$ 作用，直接由两点指数生成函数比较系数可得。一次阶在空间积分后只剩零模，算子范为 $q_0^{-1}/V$。二及更高阶的范至多 $\|C(z)\|_{\rm HS}^2$，其积分由 Parseval 为 $\sum_k q_k^{-2}(1/V+K_k/t)^2$。取两者较大为 c，有
$$
 E\|A\|_{L^2(\text{空间})}^4
 \le(1-c)(E A^2)^2+c E A^4 .
$$
于是四范由 9.324 降至 5.858 以内。空间一范同样可用此上界。此处仅对比较高斯使用 Hermite 分阶。对真实稳态已计入全部位移。

## 5　有符号控制与费用法的必要下端

以 a 标识原反向历史，b 标识式 (1) 产生的历史，均包含时间格及所有标记。对每个 a 与失谐 $\delta$，可将原核 $I_{a\delta}$ 拆为 $(1-\lambda_{a\delta}) I_{a\delta}+\lambda_{a\delta} I_{a\delta}$。第一项保留原历史，第二项按式 (1) 精确传播。$\lambda$ 为任意实常数。新余项核 $J_{b\delta}=\sum_a\lambda_{a\delta}J_{ba\delta}$ 先相加再取范。$J_{ba\delta}$ 指只传播 a 且取系数一时给 b 的贡献。

同刻的分部也可连续分配。对一个分裂 k、一个标记 i 与一个失谐，取实数 L，代入
$$
 S\mu[D_i^-F]=(S-L)\mu[D_i^-F]+L\{2q_i\mu[X_i F]-\mu[D_i F]-2\mu[\partial_{-i}F]\}.
$$
因此即使 $S=0$ 也允许非零 L，接触项沿用第 2 节的共同合并。只在合并后对同一标记和失谐族提最大绝对系数。此处没有将不同物理相关当成同一相关。

[prepare.py](prepare.py) 用以上公式产生 [逐标签表](prepared.json)。记 $P_a$ 为保留历史的费用，$P'_b$ 为传播后五类费用的和。它们只依赖时间标记。设 $\mathcal N$ 为核的 $\int\max_\delta|\cdot|$ 或其 Bernstein 上包。这套方法的总额为
$$
 \mathcal C=\sum_a P_a\,\mathcal N((1-\lambda_a)I_a)+
 \sum_b P'_b\,\mathcal N\left(\sum_a\lambda_a J_{ba}\right)+
 \mathcal C_{\rm static}(\lambda,L),\qquad
 \mathcal C_{\rm static}\ge0.
$$
[propose.py](propose.py) 的浮点 LP 只选取候选。候选以有理数保存。[verify.py](verify.py) 重新构造核与区间，独立于浮点解的可行性、最优性或求解器容差。共用比例时见 [trial](trial.json) 和 [verified](verified.json)，不同失谐独立时见 [refined](refined.json) 和 [final](final.json)。最后方案共 912 个 $\lambda$，其中 219 个在 $[0,1]$ 外，仍是精确的代数拆分。另有 56 个 L。

**下端。** 固定一组分裂和标记 $(k,i)$，本组所有历史只选一个共同失谐 d。在给定的核归一化下记 $m_a=\int I_{ad}$，$T_{ba}=\int J_{bad}$。积分均带符号。任取实向量 z 满足
$$
 |z_b|\le P'_b,\qquad
 |(T^\top z)_a|\le P_a|m_a|.
$$
令 $u_a=(T^\top z)_a$，则本组的两个动态费用至少为
$$
 \sum_a|1-\lambda_{ad}| P_a|m_a|
 +\sum_b P'_b\left|\sum_a T_{ba}\lambda_{ad}\right|
 \ \ge\ \sum_a (1-\lambda_{ad})u_a+\sum_a\lambda_{ad}u_a=\sum_a u_a .
$$
不同 $(k,i)$ 对应不相交的分块，可各选 d 后相加。这个下端允许任意实数比例和任意分部控制，并且已完全免去了静态费用。[floor.py](floor.py) 用 [dual](dual.json) 中给定的有理 z 作检验，真实指数积分取区间。逐组按 $P'_b/|z_b|$ 和 $P_a\inf|m_a|/\sup|u_a|$ 与一的最小值向内缩放，分母为零时跳过。最后对 $\sum_a u_a$ 取下端。这里使用固定表的确切费用，因而是对这种计价方法的限制。若更换场矩、用时变控制或跨分块证明新的物理关系，下端未必继续有效。

[linear.py](linear.py) 另对线性历史 $t-y$ 验证
$$
 \int(x-y)I=\int [h^{-1}+\nu_t(t-y)]J .
$$
有中间帧的格子使用 $E v=1/(hR)-e^{-hR}/(1-e^{-hR})$，以有理指数整除消掉分母，再逐项原函数积分。56 个常数、56 个一次测试都在有理系数级一致，见 [linear.json](linear.json)。[barrier.py](barrier.py) 在每个 $(k,i)$ 上仅留一个失谐，将 $H=c h(t-y)$ 作为代数对偶测试，同刻为零。若格号为 p 则 $t-y\le p+1$，按所有原格的 $P_a/[h(p+1)]$ 和新格的 $P'_b/[1+h\nu_b(p+1)]$ 选最小 c 的模，再按总一次积分选符号。测试值 [6.97535 以上](barrier.json) 也仅约束本费用法。线性测试与上面的有限维下端不能相加。

## 6　判决与复算

下表以 $10^{-6}$ 为单位，所有上端向上舍入，下端向下舍入。

|方法或费用|数值|
|---|---:|
|[原绝对分块](../five_force/grouped.json) 上端|374.793|
|[全量转移，两力分离](cost.json) 上端|707.152|
|[全量转移，联合位移](joint.json) 上端，接触未跨方向合并|496.807|
|[每个原核共用比例](verified.json) 上端|361.496|
|[各失谐单独分配](final.json) 上端|355.982|
|其中保留原历史|277.517|
|其中式 (1) 的传播差|68.677|
|其中同刻公共、标记与接触合计|9.789|
|[任意实常数控制的总费用下端](floor.json)|188.319|

主要障碍是分裂 a 标记 d 和分裂 d 标记 a 两组，单凭两者的对偶值就至少 139.809。继续微调这些比例无法把本计价方法推进到几微量级。方法所给物理信息仅是
$$
 -0.000355981586621912140\le J_5\le0.000355981586621912140 .
$$
费用下端完全不能证明真实 $|J_5|$ 这么大。这里没有为其他次数的截断、同刻全响应、初态偏差和步长误差给新控制。五零模的真稳态符号仍未定，不能据此作相机 KL 或标度判决。

从仓库根运行，使用原有 JSON 输入，无须重新搜索。各命令在新解释器内进行，输出到标准输出。

~~~powershell
python -B -X utf8 goal03_dynamic/five_signed/transport.py
python -B -X utf8 goal03_dynamic/five_signed/linear.py
python -B -X utf8 goal03_dynamic/five_signed/prepare.py
python -B -X utf8 goal03_dynamic/five_signed/verify.py
python -B -X utf8 goal03_dynamic/five_signed/verify.py --detuning
python -B -X utf8 goal03_dynamic/five_signed/floor.py
~~~

上述命令分别对照 transport、linear、prepared、verified、final、floor 六个同目录回执。先核对 prepared 再验证后面三项。可选对照分别由 cost.py、joint.py、pairing.py 和 barrier.py 生成。需要重新建议候选时，propose.py、propose.py --detuning 和 floor.py --propose 分别输出 trial、refined 和 dual。候选搜索需要 SciPy，严格核验不依赖浮点优化求解的成功状态。
