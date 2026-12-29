# 实际电流的有号中心、一次插入和标量投影

## 1. 待排零的量

全 123 实自由度，$R=3,\ r=u=1$，零外场。采用 [前包](../../TIRG_Phase03_Agent3_Propagation/path/second.md) 相同的零模平移及记号。取
$$
 a=(1,0,0),\ b=(1,1,0),\ c=(1,2,0),\ F=X_a X_{-b}^2,\ G=X_c,
 \qquad f(t)=[g^2]\Re\mu_g(FP_t^gG-GP_t^gF).
$$
这里 $X_{-k}=\bar X_k$，配对实双线性延拓。平移后的物理方向为 $V=\beta-42(e_0+\Pi\phi^2/2)$，$B=V\cdot D$。零模平移不改变原四条腿。二阶势梯度漂移连同其稳态修正对反序差贡献为零。$A=-L_0$ 为真实被动算子，$\mu$ 为被动 Gibbs，$\delta=D^*$ 为相应余微分，$s,\nu$ 为相对稳态密度的一、二阶系数。$As=\delta V,\ A\nu=\delta(sV)$，均取中心化。设 $j_1=V-Ds,\ j_2=sV-D\nu$。按 [真实电流恒等式](../../tirg_actual_A_scalar_current_direct/REPORT_ZH.md)，
$$
 \Psi_i=[g^i]\int_0^h (P_{h-t}^gF)D(P_t^gG)\,dt,\qquad
 \tfrac12 f(h)=\Re\mu(j_2\cdot\Psi_0+j_1\cdot\Psi_1).
$$
该式由无散性及真实半群正反差得到。以下把实标量源在 48 个带符号坐标置换上平均，保持真实期望。反演包含在该群内，自动取实部。带荷的臂在相乘**之后**才平均。

令 $q_k=9|k|^2+5/2$，$\gamma$ 为精度 $q$ 的比较高斯，$A_\gamma$ 为其 OU 正算子，$A=A_\gamma+DW\cdot D$。记 $D_W=DW\cdot D$，
$$
 W=\int(:\phi^4:/24+d:\phi^2:/2),\qquad
 d=\tfrac12\sum_k q_k^{-1}-\tfrac32,\quad \rho=d\mu/d\gamma=e^{-W}/Z .
$$
$\Psi_i^\gamma$ 只在定义中的被动传播位置使用 $A_\gamma$，保留原 $B$。$\lambda_F=52.5,\lambda_G=47.5$，$h=1/250$，因而
$$
 \Psi_0^\gamma=c_h F DG,\qquad
 c_h=(e^{-47.5h}-e^{-52.5h})/5\in(.003274977,.003274978).
$$

## 2. 两个中心的定义

沿用 [协作二形式](../../fn_field_A_direct_twoform_anchor/REPORT_ZH.md) 的 $P=dF\wedge dG/100$，$W_T=\delta P$。$\delta W_T=0$ 在真实测度下精确成立。由乘积法则
$$
 W_T=W_\gamma+[(D_W F)DG-(D_W G)DF]/100,\qquad
 W_\gamma=F DG-\tfrac{19}{40}D(FG).
$$
因此 $\mathcal A=\Re\mu(j_2\cdot W_T)=\mu(s H)$，其中 $H$ 为 $V\cdot W_T$ 的实群平均。这里没有替换 $\mu,s$ 或 $j_2$。

再取归一化一次插入 $Y,Z_1$。对 $X=F,G$ 分别把 $BX$ 按 Wick 字率 $r$ 分成 $(BX)_r$，
$$
 I(r)=\int_{u,v\ge0,\ u+v\le h}e^{-\lambda_F u-rv-\lambda_G(h-u-v)}\,du\,dv,\qquad
 Y=\sum_r I(r)(BF)_r/c_h,\quad Z_1=\sum_r I(r)(BG)_r/c_h .
$$
在左臂展开一次，使用 $F,G$ 各自的初始率，即得 $YDG$。右臂给 $F DZ_1$，在无散 $j_1$ 下等价于 $-Z_1DF$。令 $U=YDG-Z_1DF$。联合量为
$$
 \boxed{\mathcal J=\mathcal A+\Re\mu(j_1\cdot\Psi_1^\gamma)/c_h
        =\mu(s H_*+J),\quad H_*=\operatorname{av}(V\cdot W_T-\delta U),\quad
        J=\operatorname{av}(V\cdot U).}                            \tag{1}
$$
特别地 $\delta U$ 包含实际 $DW$。联合量正性不单独判定第二项的符号。

[lag.cpp](lag.cpp) 中 $\delta_\gamma$ 对每条导数腿按 $q_k$ 作 Wick 产生，$\delta-\delta_\gamma$ 是 $DW$ 的普通乘积收缩。对时间单纯形核，设节点数为 $j+1$，$x_i=h\lambda_i$，直接用
$h^j\sum_{n=0}^{28}H_n(-x)/(n+j)!$，$H_n$ 为完全齐次对称多项式。在 $x_i<2$ 时泰勒余项不超过 $2^{29}/29!$，已将单纯形体积上包为 1。允许重率。另按 [B08](../../fn_history_b08_oracle/REPORT_ZH.md) 正系数级数独立核对 $c_h$。此处至多三个节点，上一轮 15 次插入的所有路径没有据此重算。


## 3. 从两个真实 Poisson 残差到严格区间

下面的 $(H_*,J)$ 可取式 (1)，也可取 $(H,0)$ 单算 $\mathcal A$。任选奇多项式 $u$、偶多项式 $v$。设
$$
 R_1=H_*-Au,\quad T=J+Bu-Av,\quad t_0=\gamma T,\quad R_2=T-t_0 .
$$
$\mu(sAu)=\mu(Bu)$ 且 $\mu Av=0$，所以
$$
 \mu(sH_*+J)=t_0+\mu R_2+\mu(sR_1).                            \tag{2}
$$
取 $p=A_\gamma^{-1}\delta_\gamma V-\alpha X_0$，$\alpha$ 使用 [精确有理值](../../TIRG_Phase03_Agent3_Propagation/path/ledger.json) 并外包在 $[.376426,.376427]$。按 [前包密度](../../TIRG_Phase03_Agent3_Propagation/gap/density.md)，
$\rho<9.526,\ \gamma W^2<.036195,\ \gamma W^4<.035138,\ Z\ge1$。
$C=27/8+(\sum q_k^{-1})^2/8-3\sum q_k^{-1}/4>2.268$，$W\ge-C$，$e^C<9.665$。积分余项与割线给
$$
 0\le e^{-W}-1+W\le (e^C-1-C)W^2/C^2,\qquad
 |e^{-W}-1+1.92 W|\le1.92 |W|.
$$
记 $r_i=\|R_i\|_{2,\gamma},\ d_i=\|\Pi_{\le5}R_i\|_{2,\gamma}$。$W$ 只有二、四阶，$p$ 只有一、三阶。逐轨计算 $\|p\|_{2,\gamma}<8.71$，$\|pW\|_{2,\gamma}<6.577$。先拆出 $(s-p)$，再在 $\gamma$ 下保留 $pW$ 与 $R_1$ 的实际交叉，式 (2) 的误差至多
$$
 .2d_2+.235r_2 +8.71d_1+1.92|\gamma(pW R_1)|
 +(1.92\cdot 6.577+\sqrt{9.526}\|s-p\|_{2,\mu})r_1.           \tag{3}
$$
这里 $1/Z\le1$ 用于整个有号项的绝对上界。[check.cpp](check.cpp) 先以旧界 $2.256$ 验证一次。新界只用同一组真实残差和下面的增强。

## 4. 对真实分数的负一阶估计

取 $s_5$ 为五阶内奇试探，$r=\delta V-As_5$，$\epsilon=s-s_5$。完整七阶内残差给
$\|D A_\gamma^{-1}r\|_{2,\gamma}<.028617$。$r$ 对两个测度均为奇。若 $z=\|\phi^2-9\|_{L^2(\mathrm{space})}$，则
$$
 W=z^2/24-C,\qquad DW=\Pi[\phi(\phi^2-9)]/6,\qquad
 |DW|^2\le (9+\sqrt{123}\,z)z^2/36 .
$$
末式通过任一实单位带限向量 $v$ 测试，$\int\phi^2 v^2\le9+z\|v\|_4^2$ 且 $\|v\|_\infty\le\sqrt{123}$。由前包对 $e^C/Z$ 的界及分别最大化 $e^{-z^2/24}z^2,e^{-z^2/24}z^3$，得 $\sup\rho|DW|^2<163$。因此
$$
 \|D\epsilon\|_{2,\mu}^2
 =\gamma[D A_\gamma^{-1}r\cdot D(\rho\epsilon)]
 \le .028617\big(\sqrt{9.526}\|D\epsilon\|_{2,\mu}
                     +\sqrt{163}\|\epsilon\|_{2,\mu}\big).
$$
由真实势 Hessian 至少为 1，$\mu\epsilon=0$，得
$\|\epsilon\|_{2,\mu}\le\|D\epsilon\|_{2,\mu}<.454$。
可先用光滑紧支撑逼近，上述两个一致乘子界保证 $D(\rho\epsilon)$ 的高斯二范收敛。直接对 $s_5-p$ 的一、三、五阶高斯二范核对 $.011,.289,.053$，三者正交，故
$\|s-p\|_{2,\mu}<1.365$。这是 [ledger.py](ledger.py) 所用的最终费率。另见 [二阶密度](../dual/README.md)。


## 5. 投影方程与剩余差额

记 $N=\operatorname{av}\delta W_\gamma$，即
$\operatorname{av}[F D_WG-(19/40)D_W(FG)]$，$\mu N=0$。取 $\varphi$ 为 [pressure.py](pressure.py) 的中性不变多项式。空间包括所有 10 个二阶、782 个四阶及 $N$ 支撑内全部 1,512 个六阶轨道。取
$$
 N'=N-A\varphi,\qquad
 K=\operatorname{av}[V\cdot(W_\gamma-W_T)]-B\varphi.
$$
由 $\mu N'=0$，及 $j_2$ 与梯度正交，
$$
 \Re\mu[j_2\cdot(FDG-W_T)]=\mu(sK)-\mu(\nu N').
$$
[pressure.cpp](pressure.cpp) 给出
$\operatorname{sd}_\gamma N'<.000028363$，原 $\operatorname{sd}_\gamma N>.0006843$。含 1,840,096 个八阶输出轨道，未把 $\gamma N'$ 伪设为零。由 [二阶密度](../dual/README.md) 有
$$
 |\mu(\nu N')-\mu(bN')|<664\cdot .000028363<.018834 .
$$
直接取全部二阶密度费则为 $1875\cdot .000028363<.053181$。前一式需保留 $b$ 与 $N'$ 的有号配对，$b$ 在此处仅指二阶密度试探。定义
$$
 D_h=\Re\mu[j_2\cdot(\Psi_0-\Psi_0^\gamma)+j_1\cdot(\Psi_1-\Psi_1^\gamma)]/c_h .
$$
归一化后仍有精确等式
$$
 \boxed{ f(h)/(2c_h)=\mathcal J+D_h+\mu(sK-bN')-\mu[(\nu-b)N']. }   \tag{4}
$$
所以单独的残差费仍可吃掉已证正下端。$D_h$ 和 $\mu(sK-bN')$ 尚未包围。也可完全不作压力修正，直接测试 $\Re\mu[j_2\cdot(\Psi_0/c_h-W_T)+j_1\cdot(\Psi_1-\Psi_1^\gamma)/c_h]$。式 (4) 没有将原问题改为新的可选观测。只要证明后三项之和严格大于已证下端的相反数，单个时距的原始测试即能排零。前包 15 次插入的 $S$ 使用不同展式，不能从其截断费扣掉此处的 $D_h$。

## 6. 复算规则

在本目录运行 bash replay.sh。使用 Linux x86-64，g++ C++17、Python 3、NumPy、SciPy（支持 gmres 的 rtol 选项）。保留断言、IEEE binary64 最近舍入，禁止快速数学和乘加收缩。临时文件约 1 GB，几分钟至数十分钟，取决于 CPU 配额。只检查已存区间的最后一步可运行 python -B ledger.py replay.txt。

- [operator.cpp](operator.cpp) 生成全部 0 至 5 阶、零总荷的 11,593 个轨道。把各动量的字典序编号加 1，排序后每腿用 7 位存储，取全部 48 个有符号置换里的最小字作代表。只需考察把某一腿送到全体可能最小编号的变换。基为轨道的**平均**，故平方范数为 $\prod_i(m_i!q_i^{-m_i})$ 除以轨道大小。$m_i$ 为重数。
- 存储的同奇偶块为 $-A$、异奇偶块为 $B$。微分删一腿 $p$ 并乘重数。$k$ 阶顶点与剩余腿中某 $r$ 条收缩，指定该子集后，固定新腿的排列数为 $k!/(k-r)!$ 乘未收缩新腿多重集的排列数。被收缩腿付 $1/q_i$，反号腿位置由守恒唯一确定。无收缩时的三次和二次项为 $-1/6$ 和 $-9i\cdot j-21$。常数和一次项用 [coef.py](coef.py) 的精确分数向零截断。
- 矩阵低阶部分缩放 $3\times10^{14}$，每次整除截断外包一单位。常数及一次系数另付重数单位，覆盖 $q_i^{-1}\le1$。大项乘法、低阶列累加用带符号 128 位，落盘前检查 64 位范围。高阶直接生成项无收缩，用分母 1500 精确存储，开启整数溢出陷阱。早期测试的 $3\times10^{15}$ 配 64 位累加曾溢出，已弃用其结果并重生成矩阵。
- [solve.py](solve.py) 和 [refine.py](refine.py) 只选试探。后者按初次残差贡献增补 1,250 个七阶、850 个六阶轨道。$s_5$ 保持初次试探。每一组源各自选择额外轨道。[extend.cpp](extend.cpp) 中六阶列只作用于偶试探，故只需 $-A$。七阶列既作用 $-A$ 也作用 $B$。所有产生的键均进入 [check.cpp](check.cpp) 的独立残差重算，八、九阶按键合并后平方。GMRES 的收敛精度不作为误差证据。投影方程单独使用同一生成器的纯被动版本，二、四、六阶全部进入。
- 源、范数、交叉及最终核算的每一步浮点算术均用 nextafter 向外扩一格。打印的端点是供阅读的近似，C++ 断言作用于内存中的外包端点。最终 [ledger.py](ledger.py) 对显示 13 位有效数字的数值再扩大相对 $10^{-10}$ 加绝对 $10^{-95}$，并以有理数作比较。当前包的真实密度矩及基础谱隙沿用前包。[replay.txt](replay.txt) 是本次复算各步的合并记录，最后结论见 [certified.txt](certified.txt)。
