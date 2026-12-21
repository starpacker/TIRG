# B 五帧原三模读出的连续稳态二矩

在原三维有限盒、连续主动稳态和原独立传感器噪声下，
[本次上界](checked.json)为
\[
 \operatorname{Var}(O)\le E O^2\le 0.000005896986652412391 .
\]
这收紧了[原上界](../b_noise/EDGE.md) \(0.00000944737288656145058\)。
关键是用同一个向后的延拓多项式连接四条边，保留每个鞅增量对未来读出的贡献和符号。真实漂移留下的积分在与总鞅配对时只需要当时已累积的鞅。结论不要求预先知道稳态均值。

## 1　读出和动力学

按[原定义](../../goal03r21/edge.md)，三腿取 \((1,0,0),(1,1,0),(-2,-1,0)\)，\(K=(9,18,45)\)，\(h=.004\)。对任意 i，j、k 为另两腿。设
\[
 u_i=K_i+3,\quad v_i=81-u_i,\quad
 I_i=\frac{\exp(-hu_i)-\exp(-hv_i)}{v_i-u_i},\qquad
 w_i=h w_i^0/I_i,\quad w^0=(-.115,-.195,-.92).
\]
令 \(Y_{ir}=X_i(rh)+\eta_{ir}\)，其中 r 从 0 至 4。取
\[
 O=\tfrac14\Re\sum_{r=0}^3\sum_i w_i
 (Y_{jr}Y_{kr}Y_{i,r+1}-Y_{ir}Y_{j,r+1}Y_{k,r+1}).
\]
\(O_0\) 表示传感器噪声置零后的同一多项式。将物理方程写为
\[
 dX_i=(-q_i X_i+D_i)\,dt+dM_i,\qquad q_i=K_i+2.974 .
\]
这里 \(D_i=B_i+q_i X_i\) 保留原真实漂移 B，q 只用于变常数法，与权重中的 u 区分。三条复布朗噪声满足 \(d[M_i,\bar M_j]=2\delta_{ij}dt\)、\(d[M_i,M_j]=0\)。三动量互异且不共轭，三模间的非线性相互作用全部保留。

## 2　四条边共用一个鞅

写 \(\rho_i=e^{-q_i h},\ \tau=\prod_i\rho_i\)，置
\[
 \Phi_r=\sum_i w_i(\rho_i-\rho_j\rho_k)\sum_{p=0}^{3-r}\tau^p,\qquad \Phi_4=0 .
\]
在第 r 条边 \(0\le t\le h\)，记 \(x_i=X_i(rh)\)、\(Z_i=X_i(rh+t)\)、\(e_i=\exp[-q_i(h-t)]\)。引入
\[
 K_r(t,x,Z)=\sum_i w_i(x_j x_k e_i Z_i-x_i e_j e_k Z_j Z_k)
              +\Phi_{r+1}\prod_i e_i Z_i .
\]
在左端它等于 \(\Phi_r\prod x_i\)，在右端等于本边的复读出加下一边的左端值。令 \(H_i=\partial_{Z_i}K_r\)。
因时间导数消去线性漂移且无接触项，逐边 Itô 后相消得
\[
 4O_0=N_T+\int_0^T A_s\,ds,\qquad T=4h,\quad
 N_s=\Re\left(\Phi_0\prod_i X_i(0)+\int_0^s H\cdot dM\right),\qquad
 A_s=\Re(H\cdot D),\quad s=rh+t .
\]
有限阶稳态矩由下文密度界保证，可作局部化再取极限。\(N\) 是平方可积鞅，实部鞅二次变差率为 \(\sum_i|H_i|^2\)。取
\(v(s)\ge E\sum_i|H_i|^2,\ d(s)\ge\|A_s\|_2\)，定义
\(m(s)=|\Phi_0|^2\mu\prod_i|X_i|^2+\int_0^s v(u)\,du\)。
由 \(E N_T A_s=E N_s A_s\) 及 \(E N_s^2\le m(s)\)，有
\[
 16 E O_0^2\le m(T)+2\int_0^T \sqrt{m(s)}\,d(s)\,ds+
                \left(\int_0^T d(s)\,ds\right)^2 . \tag{1}
\]
该式未要求相邻边独立，也未假设真实漂移与过去创新正交。

## 3　单边上包

写 \(Z_i=e^{-q_i t}x_i+V_i,\ V_i=U_i+\Delta_i\)，
\[
 U_i=\int_0^t e^{-q_i(t-u)} dM_i(rh+u),\qquad
 \Delta_i=\int_0^t e^{-q_i(t-u)}D_i(X(rh+u))\,du .
\]
各 \(U_i\) 为与 x 独立的相互独立圆复高斯，复方差
\(\nu_i=(1-e^{-2q_i t})/q_i\)。稳态给
\(\|\Delta_i\|_p\le J_i(t)\|D_i\|_p,\ J_i(t)=(1-e^{-q_i t})/q_i\)。
记 \(b=\Phi_{r+1}\)。精确展开
\[
 H_i=e_i\big[(w_i-w_j\rho_k-w_k\rho_j+b\rho_j\rho_k)x_jx_k+
 e_k(-w_j+b\rho_j)x_j V_k+e_j(-w_k+b\rho_k)x_k V_j+
 b e_j e_k V_j V_k\big].
\]
用 \(a_{i,S}\) 包住选择 \(S\subset\{j,k\}\) 位置为 V、其余为 x 的完整系数绝对值，包含 \(e_i\)。
将 V 换成 U 所得向量记 \(H^\circ\)。对 \(p=2,4\)，置
\(\delta_i=J_i\|D_i\|_{2p}, B_i'=\|X_i\|_{2p}, C_i=(p!\nu_i^p)^{1/(2p)}\)，均可取上端。逐项 Hölder 和向量三角给
\[
 \|\,|H-H^\circ|\,\|_p\le s_p,\quad
 s_p^2=\sum_i\big[a_{i,\{j\}}\delta_j B_k'+a_{i,\{k\}}\delta_k B_j'
 +a_{i,\{j,k\}}(C_j\delta_k+C_k\delta_j+\delta_j\delta_k)\big]^2 .
\]
这里及下文向量模为三复坐标的欧氏范。

设 \(R_i=|x_i|^2\)。给定 x 时各创新幂次彼此正交。
\(E_U|H^\circ|^2\) 的上包为
\(\sum_{i,S} a_{i,S}^2\prod_{l\in S}\nu_l\prod_{l\notin S,l\ne i}R_l\)。
四阶按有序对 \(i,j\) 对 \(|H_i^\circ H_j^\circ|^2\) 求和。固定创新次数向量 n，合并系数的上包
\(c_{ij,n}=\sum_{\mathbf1_S+\mathbf1_{S'}=n}a_{i,S}a_{j,S'}\)，
剩余 x 幂次由 n 唯一确定。故
\[
 E_U |H^\circ|^4\le
 \sum_{i,j,n} c_{ij,n}^2
 \prod_l n_l!\nu_l^{n_l} R_l^{2-\delta_{li}-\delta_{lj}-n_l}
\]
其中指数内是 Kronecker 符号。令 \(P_2,P_4\) 为这两个多项式在真实出发律下的积分上端，则可取
\[
 v=(\sqrt{P_2}+s_2)^2,\qquad d=D_\star(P_4^{1/4}+s_4),\qquad
 D_\star\ge\big\|\sqrt{\sum_i |D_i|^2}\big\|_4 .
\]
末式用向量 Cauchy 和时间点上的 Hölder，不把力与创新解耦。

## 4　真实稳态的径向矩

用[密度界](../density_mark_center/mass_checked.json)
\(\|d\mu/d\gamma-1\|_{2,\gamma}\le\sigma=.4251917227372341\)，
其中 \(\gamma=N(.824 e_0,q^{-1})\)。
取三维立方群的 48 个有符号轴置换之平均，记为上横线。
对所有 \(m_i\in\{0,1,2\},1\le\sum_i m_i\le4\) 共 22 个单项式，
\[
 \overline{R^m}=\sum_{j\le m}\prod_i
 \left[\binom{m_i}{j_i}^2(m_i-j_i)!\,q_i^{-(m_i-j_i)}\right]
 \overline{\mathcal W_{H(j)}} .
\]
\(\mathcal W\) 为相对 \(\gamma\) 的 Wick 词，\(H(j)\) 含每腿各 \(j_i\) 对正反动量。
保持常数不动，把每个非空词改为
\(\overline{\mathcal W_H}+L\overline{\mathcal W_H}/\lambda_H\)，
其中 \(\lambda_H=\sum_{\ell\in H}q_\ell\)，L 为原真实生成元。
由 \(\mu L=0\) 和立方对称，所得 \(F_m\) 与 \(R^m\) 在 \(\mu\) 下积分完全相同。此操作消去 OU 对角，保留真实漂移的全部阶。输入最高八阶，真实三次漂移作用后最高十阶，无高阶截断。

[poisson.py](poisson.py) 用[带标签的逐词生成元](../density_phase_audit/expand.py)计算 \(F_m\)，归并同一轨道，输出[精确分数表](extended.json)。记 \(b_m=\gamma F_m\)，系数 \(f_{m,H}\) 按轨道平均基取。其协方差为
\[
 Z_{mn}=\sum_{H\ne\varnothing} f_{m,H}f_{n,H}
 \frac{\prod_\ell \operatorname{mult}_H(\ell)!}
 {|\operatorname{orb}H|\prod_{\ell\in H}q_\ell}.
\]
以上求和取各轨道的单个代表，分子对不同指标各乘一次。对非负系数 \(a_m\)，Cauchy 给出统一上包
\[
 \mu\sum_m a_mR^m\le a_0+\sum_{m\ne0} a_m b_m+
                    \sigma\sqrt{a^\top Z a}. \tag{2}
\]
最后的向量省去常数。逐项向上舍入 Z 仍给上端。

单腿 \(B_i'\) 直接以相同密度不等式对 \(\overline{R_i^p}\) 估计，不作生成元修正。\(\gamma R^m=\prod m_i!/q_i^{m_i}\)，计算 \(\gamma(\overline{R^m})^2=\gamma(R^m\overline{R^m})\) 时仅在置换后指向原腿或其共轭的因子上合并阶乘，三壳互异。
\(\|D_i\|_4\) 取[单壳力矩](../density_history_filter/moments.json)正向行的平方根，\(D_\star\) 取[联合力矩](../density_history_filter/joint.json)
\(\sqrt{1.724290433895090877/2}\)。该表在实场中同时计入正反 Fourier 腿，故三复范的平方有因子 \(1/2\)。
设 \(d_{i,l}\) 为[高斯力范](../density_force_p/creator.json)原始二进制值乘[有理检验乘子](../density_round_three/spectra.json) \(1.00000001\)，则
\(\|D_i\|_8\le(d_{i,8}^8+\sigma d_{i,16}^8)^{1/8}\)。

## 5　固定帧噪声

沿用[相机校准](../density_odd_kl/PROOF.md)的独立圆噪声，复方差上端
\(s=(.000747662,.000438392,.000223659)\)，另逐项对照[三壳表](../paired_caps/narrow.json)。
[sensor.py](sensor.py) 把 24 个时间词展开，按非空噪声槽集 S 分组，每槽含模号和绝对帧号。记提取噪声后的剩余复多项式为 \(G_S\)，不含四边平均的 \(1/4\)。
给定全清洁路径时不同 S 正交，噪声项的伪二矩为零，故
\[
 E O^2\le E O_0^2+\tfrac1{32}\sum_{S\ne\emptyset}
                         \left(\prod_{(i,r)\in S}s_i\right)E|G_S|^2 .
\]
一、二、三噪声分别有 15、39、24 组。每组剩余场的时间跨度至多两边。取该组最早时刻为局部原点，以该处 x 写
\(X_i(nh)=\rho_i^n x_i+\sum_{l=1}^n\rho_i^{n-l}U_{il}+\Delta_i(nh)\)，
\(U_{il}\) 为第 l 边独立创新，方差 \(\nu_i(h)\)。合并相同带标签词后取绝对值。无 \(\Delta\) 的部分给定 x 后按创新标签正交，同一组中创新标签固定即剩余的初始腿也固定，其平方用式 (2)。含 \(\Delta\) 的项至多两腿，逐项用四范再取二范三角，\(\Delta_i(nh)\) 用 \(J_i(nh)\|D_i\|_4\)。[噪声二矩](sensor.json)合计不超过 \(2.78801667285447\,10^{-7}\)。

## 6　向外舍入和核验

[upper.py](upper.py) 使用分数。对 \(0\le x<1\) 的 \(\exp(-x)\) 采用 19、20 阶交错上下界，再向外舍入到 \(10^{-23}\) 格。平方根、四次根和八次根由整数开方并核验幂次，向上取整。权重在 \(10^{-17}\) 格取代表，逐个以 \(I_i\) 两端检查绝对误差小于 \(10^{-17}\)。对 \(\rho_i,\tau\) 指数参数不超过 .33，误差不超过 \(2\,10^{-23}\)。用 \(|w_i|<2,\rho_i,\tau\le1\) 做乘积差分，\(|\Phi_r|\le24\)，其误差小于 \(10^{-15}\)。因此三节方括号内的系数和初始 \(\Phi_0\) 的模都加 \(10^{-14}\) 足够。噪声各词每项只含一个权重和至多四个 \(\rho\) 因子，即使 24 项合并同样加 \(10^{-14}\) 足够。

每边 128 等份。各格上 \(e_i,\nu_i,J_i\) 随 t 递增，故取右端的正系数在整个格内给出逐点多项式上包，再对此上包应用式 (2)。不要求带符号协方差给出的上界随时间单调。式 (1) 中累积 m 也取格末上端。没有用时间离散去近似物理路径。各分量向上显示，合计在最终显示前相加。

|二矩组成|上端|
|---|---:|
|含初值的鞅|0.000004580563438414482|
|鞅与漂移交叉|0.000000930678764501471|
|漂移积分平方|0.000000106942782210993|
|传感器|0.000000278801667285447|
|合计|0.000005896986652412391|

[verify.py](verify.py) 另用[压缩整数生成元](../cubic_control/quick.py)重建 19736 个非空输出轨道的系数，逐一检查 22 个均值和全部 484 个协方差的精确分数。再对高斯 OU 校准过程用 \(24^2\) 个绝对帧词配对独立核验噪声分组，并将解析积分的鞅方差与直接配对比较，差小于 \(10^{-20}\)。[校准结果](verify.json)仅用作代数核验。实际三维上端使用全部真实漂移项。

在仓库根目录保留 Python 断言运行

~~~powershell
python -B -X utf8 goal03_dynamic/density_tri_variance/poisson.py
python -B -X utf8 goal03_dynamic/density_tri_variance/sensor.py
python -B -X utf8 goal03_dynamic/density_tri_variance/upper.py
python -B -X utf8 goal03_dynamic/density_tri_variance/verify.py
~~~

四条命令分别比对已有回执。本次没有新增抽样、轨迹和确认集读取，沿用上游密度和漂移矩的条件。没有新的截断余项。非稳态初态误差与仿真时间步误差未在此估计。本结果只给连续稳态分母，不能单独证明均值判号、重开条件或三维临界标度。
