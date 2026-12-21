# 条件反向漂移的定向四矩与五帧上界

原三维固定单盒连续稳态中，五帧方向 KL 的条件上界降至 A 为 **.000094585470**、B 为 **.000174955940** nat。两区间仍有重叠。这里改善的是无噪可见历史对原带噪电影的上界，机制来自历史条件化消去可见梯度，以及共轭动量对的四矩收紧。没有测得三维临界指数。

## 双向转置和无截帽费用的独立审查

对[原滤波等式](../density_hist_cov/PROOF.md)的两方向，记 \(F_+=OD,\ F_-=O(D-2v)\)，\(\mathcal H_s=\sigma(Y_u:0\le u\le s)\)。在真实连续稳态，长度 s 的负向全路径连同可见记录同时倒放恰为正向路径律。因而
\[
 \mathrm{Cov}_-(F_+(X_0),F_-(X_s)\mid\mathcal H_s)
 \ \stackrel{\rm law}=\
 \mathrm{Cov}_+(F_-(X_0),F_+(X_s)\mid\mathcal H_s)^\top .
\]
这里两边的 \(\mathcal H_s\) 各取所在方向的记录。没有把固定记录下两个后验直接等同。取 HS 平方期待再积分得 \(\mathcal E_+(t)=\mathcal E_-(t)\)，用到初值均为零和创新噪声方差 2。初端目标只需二范，先作目标截断，条件期望在二范收敛，创新等距给被积协方差在时间与概率乘积的二范收敛，逐时条件一范收敛识别极限。可只给正向过程中的初端 \(F_-\) 定价。非多项式余速作为初端目标按条件投影收缩，无须其四矩。

沿用[路径平移扣减](../density_hist_static/PROOF.md)，对未截帽的原多项式 \(A_\pm\)，令 \(C=\operatorname{Cov}(A_\pm\mid\mathcal H)\)，\(c=\operatorname{tr}C\)，\(w=c-\lambda_{\max}C\)，\(v_0=|E(A_\pm\mid\mathcal H)|^2\)。实维为六。由 \(\|C\|_{\rm HS}^2\le c(c-w)\)、\(c\ge6w/5\) 得
\[
 E\|C\|_{\rm HS}^2\le \mu |A_\pm|^4-(E v_0+\sqrt{6/5}\,Ew)^2.
\]
两个下端分别直接用可见均值 lower 平方除 norm.upper、隐藏平移 signal 平方除 score2。两者分子均正。没有截帽尾，未修改原 \(A_\pm\)。记这两个方差矩阵的 HS 二范上端为 M、N。互协方差 HS 平方按条件 Cauchy 至多两个端点协方差的 HS 范乘积，可由对条件中心化向量的两份独立拷贝取内积再用 Cauchy 证明。

反向多项式加修正后的代表为
\[
 A_-+2OP+\alpha OQ_*-[OZ-(1-\alpha)OQ_*],
 \qquad Q_*=KC+HP+KP,\quad Z=2(T_r+P)+Q_* ,
\]
此式的 C 和 \(T_r\) 为[原 Hodge 记号](../density_hodge_second/PROOF.md)。时间 \(T=.016\)，\(z=\|\pi OZ\|_2,\ \pi=E(\cdot\mid Y)\)。取 \(Z_m,L,V\) 分别上包 \(\|OZ\|_2,\|OQ_*\|_2,\|OQ_*\|_4\)，p 上包删去可见线性项后的 OP 四范。在初端的协方差中，任何仅依赖初端可见场的函数都消去。以该协方差空间三角不等式，四范上包给 \(\sqrt N+2p+\alpha V\)。方括号先减去其 \(\pi\) 再按投影收缩。因此
\[
 \sqrt{\mathcal E_\pm(Tt)}\le x\sqrt t+d,\quad
 x=\sqrt{TM/2}(\sqrt N+2p+\alpha V),\qquad
 d=\sqrt{Z_m^2-z^2}+(1-\alpha)L .
\]
积分给 \(x^2/2+4xd/3+d^2\)。同刻项仍按[原静态上包](../density_static_lift/PROOF.md)，不可把删掉可见线性项后的 p 用于该处或 KP。联合预算在 \(z^2/Z_m^2\) 的 1024 格同刻取右端、历史取左端，\(\alpha=0,1/2,1\) 各取全格最大再择小。

[audit.py](audit.py) 不导入上游程序，用 72 位十进制从显示数据反查 [balanced.py](../density_fisher_cost/balanced.py) 四项扣减的方向和数值、两相机三种分配的全部格、曲率各折点、相对对数宽度及两种偏差。历史独立改变量 \(r=\sqrt t\)，积 \(2r(xr+d)^2\)。[原账本回放](audit.json)没有发现差错。十进制只用于异路核对，正式计算仍用有理数和整数平方根向上包络。

## 固定输出 P 的四顶点分阶

对三个壳各选原定向代表 k，取 \(Y=P_k-\ell_k y_k\)，其中 \(\ell_k\) 为其唯一线性 Wick 系数。在两相机每壳保留一个共轭对，单壳两个方向按绝对值相等。使用[原有理核](../density_odd_center/project.py)和[原定向分箱](../density_hist_cov/center.py)，逐壳核对去线性前二矩、线性系数与去后四顶点总费。分箱 \(B_{a,i}(p)\) 是 a 阶白化对称核平方质量中前 i 腿总动量为 p 的部分，位置信息由组合平均保留。

[direction.py](direction.py) 对四个顶点分别取符号 \(++--\) 和 \(+-+-\)。每张无自环图的重数为各顶点阶乘积除以六条边重数阶乘积。固定完美匹配一对顶点 a,b，边重数 i，未缩并的腿总动量决定已缩并的动量。平方核收缩按块 Cauchy 给
\[
 D_{ab}=\sum_p B_{a,i}(p) B_{b,i}(\epsilon p)
\]
上包，异号取 \(\epsilon=1\)，同号取 \(-1\)。对两个配对界取乘积上根，再在三种匹配中择小。按顶点 12 和 34 两组之间的边数 \(n=a+b-2i\) 累加。由 Wick 正交，这正分别上包
\(u_n=\|[Y^2]_n\|_2^2\)、\(v_n=\|[Y\overline Y]_n\|_2^2\)。此处二范取比较律 \(\gamma\)，\(u_0=0\)。第四矩上包 \(g_4=\min(\sum u,\sum v)\)。

设 \(C_0=\Re Y\)，\(C_0^2\) 中 \(Y^2,|Y|^2,\overline Y^2\) 的动量依次为 \(2k,0,-2k\)，彼此正交。故第 n 阶二范上端可取
\[
 y_n=\min\left((M_0^2e_0)_n,\sqrt{(u_n+2v_n)/8}\right)
\]
其中 \(M_0\) 是[实部 Fock 转移](../density_phase_force/fock.py)的逐阶范矩阵。其混合收缩用核分块 Schur 界，纯产生用正规排序，参见[原证明](../density_phase_force/PROOF.md)。再乘两次得 \(a=M_0^2y\)。用连续平移平均，
\[
 \gamma|Y|^8\le g_8=\frac{256}{70}\|a\|^2,\qquad
 \|[|Y|^4]_n\|_{2,\gamma}\le \tfrac83 a_n .
\]
后式因 \(|Y|^4=\tfrac83\operatorname{avg}_{\theta}\Re(e^{i\theta}Y)^4\)，平移与分阶可交换。转为真实四矩后对三个壳取 \(p^2\le 2\sum_k\sqrt{(\mu|Y_k|^4)_{\rm up}}\) 的右端作上包。直接用原密度半径得 [p 上端 .040466282](direction.json)，再用下节四阶中心择小得 [p 上端 .040293755](adjust.json)。

## 对真实可见向量的定向分箱

\(X=KC+HP\) 为[全场核](../density_hodge_product/REPORT.md)。记 \(D_{d,i}(p)\) 为固定相机六个有向输出 OX 的白化有序核平方，前 i 个场槽动量为 p。对立方群轨道 \(\mathcal P\) 记 \(n=|\mathcal P|\)。[三壳表](../density_history_shell/bins.json)按 \(4,2,1\) 权加总后除 12，给上端 \(B(\mathcal P)\ge n^{-1}\sum_{p\in\mathcal P} D(p)\)，因为相机在各壳选中每个有向输出的群平均概率为 \(2/6,2/12,2/24\)。[全场表](../density_hodge_product/bins.json)给每个 p 的逐点上端 H。两者还除以轨道大小、位置组合数和原平方尺度。X 等变，相机保留共轭对，因此 \(D(p)=D(-p)\)。对非零 p 有
\[
 D(p)\le C(\mathcal P)=\min\{H(\mathcal P),12B(\mathcal P),nB(\mathcal P)/2,B_{d,0}(0)/2\}.
\]
其中 \(12B\) 因为固定在 p 的相机输出是三整壳的子集，每个输出的群平均权至少 \(1/12\)。零动量直接取 \(C=\min(H,B)\)。两种收缩质量相乘求和可用
\[
 \sum_p D_i(p)D_j(-p)\le
 \sum_{\mathcal P}n\min(B_i C_j,C_i B_j).
\]
这避免把旋转平均的平方直接当固定相机四矩。四顶点同组匹配还共享外指标，故 i,j 的分箱选两顶点未缩并的场槽数，跨组则选缩并数。沿用[向量正规排序](../density_hodge_second/PROOF.md)时每个展开矩阵的算子范平方改取 \(\max C\)。

[qblocks.py](qblocks.py) 先得 \(|OX|^2\) 各阶二范上端 y。若 A 表示乘 OX 的向量转移，\(\gamma|OX|^8\le\|A^2 y\|^2\)。另用输出收缩算子是向量乘法的伴随，故标量 \(|OX|^4\) 分阶二范上端为 \(A^\top A y\)，补足全部至 24 阶。直接转移的四范为 .039763088 以下，四阶中心可降到 .037878505 以下。最后仍按 [KP 原价](../density_history_shell/REPORT.md) 加 \(3^{-1/4}\|K\|_{8,\mu}\|P\|_{8,\mu}/\sqrt2\)，得 \(V\le .046620953\)。

## 真实测度与结果

[measure.py](measure.py) 用[四阶密度试探](../density_adjoint4/PROOF.md)有向系数 \(G_I\) 和轨道大小 \(o_I\)，按 \(\sum_{|I|=n}G_I^2 o_I/(\prod q_j\prod m_j!)\) 算 \(\|g_n\|^2\)，\(m_j\) 为同类腿重数。给定上述 \(F=|Y|^4\) 或 \(|OX|^4\) 的分阶二范上端 \(a_n\)，由[已证距离](../density_hist_radius/REPORT.md)
\[
 \mu F\le g_4+\sum_{n=1}^4\|g_n\|a_n+
 .345526233362120686\sqrt{\min(g_8,\textstyle\sum_{n>0}a_n^2)}.
\]
这里 \(g_4,g_8\) 在加法和根内指比较律矩上端，\(g_n\) 在范数内指密度试探各阶。另一界用 \(\|r-1\|\le .4251917227372341\)，X 直接用 \(g_4+\sigma\sqrt{g_8}\)，Y 用 \(g_4+\sigma\sqrt{g_8-g_4^2}\)，已断言 \(g_8\ge(1+\sigma^2)g_4^2\) 保证单调。

[combine.py](combine.py) 仅替换历史 p、V，静态、原四阶扣减、非线性尾及两臂低端保持原值。复用上游有理结算，再以独立十进制复核。[回执](checked.json) 两臂均取 \(\alpha=1\)。A 的同刻和历史分别至多 .000090114、.005017268，B 分别至多 .005021882、.004876652，这些分项为各自最坏联合格的费用。原五帧连续稳态对比 \(R=\log I_A-2\log I_B\) 宽上包 12.913641。全程无新抽样。四顶点和八矩展开保留最高阶，余速按二范投影上包。原连续启动和 .001 MH 启动沿用各自区间，两种差额按区间相减。密度、创新和上游数值条件不变。没有打开确认集，重开及 Gate D 均未达标。

[witness.py](witness.py) 在单共轭对 \(Y=(X+iZ)f(W)/\sqrt2\) 上直接按一维 Hermite 乘法复核六个确定性案例的分阶和总费，X、Z、W 为独立实标准高斯，未取样。以下命令在仓库根逐个开启新进程，只读比对。

~~~powershell
python -B -X utf8 goal03_dynamic/density_fisher_p/audit.py
python -B -X utf8 goal03_dynamic/density_fisher_p/witness.py
python -B -X utf8 goal03_dynamic/density_fisher_p/qblocks.py
python -B -X utf8 goal03_dynamic/density_fisher_p/direction.py
python -B -X utf8 goal03_dynamic/density_fisher_p/combine.py
~~~
