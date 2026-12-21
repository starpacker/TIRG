# 原帧距下二次隐藏分部与有符号传播

原三维主动开发盒中，给定一帧含噪读数，B 能预测的反演奇中心差均方至少是 A 的 **5.37153 倍**。这是同一稳态、同一观测预算、真实帧距 \(h=.004\) 和原单帧传感器噪声下的条件结论。

记 \(C_j=OX_j+\eta_j\)，O 取原三个复模和各自共轭。比较量是
\[
 {\cal C}_h=\left\|E\!\left[(C_h-C_{-h})/(2h)\mid C_0\right]\right\|_2^2.
\]
[完整上包](checked.json)给 \({\cal C}_h(A)\le .000596777582\)，[可见三角](../density_tri_velocity/PROOF.md)给 \({\cal C}_h(B)\ge .003205614351991908357421\)。下端测试用原 B 数据，上端只对 A 计算。固定帧距的这个比值不推出五帧 KL 的次序、临界标度或 Gate D。

## 1　保持真实正反向传播

沿用[原双段展开](../density_odd_center/REPORT.md)。\(Y=OX\)，\(\pi=E_\mu[\cdot\mid Y]\)，\(y=X-.824 e_0\)，\(q_i=2.974+9|i|^2\)，\(E_t=\exp(-t\operatorname{diag}q)\)，\(R_t\) 为对应 OU 半群。为与相机读数 C 区分，将有梯度的力写成 \(C_*=D-U\)。记 \(g=D-2U,\ f=g+2P\)。[二级分解](../density_hodge_product/REPORT.md)给
\[
 A_*=T_r+P,\qquad Q_*=KC_*+HP+KP,\qquad Z=2A_*+Q_*,
 \qquad v=U-P+A_* .
\]
实际稳态半群 \(P_t^\pm\) 的漂移分别为 \(-qy+D\)、\(-qy+f-2A_*\)。置
\[
 S=E[(Y_h-Y_{-h})/(2h)\mid Y_0],\quad
 W=\frac{\pi O}{2h}\int_0^h E_{h-t}(P_t^+D-P_t^-f)\,dt-cY .
\]
c 为下节指定的每对复模相等的实对角系数。令 \(b=\|W\|_2\)。写 \(\rho=h(9+2.974)\)，
\[
 \beta=(1-e^{-\rho})/\rho,\qquad
 d=h(\rho-1+e^{-\rho})/\rho^2 .
\]
β 为最慢行传递的平均，d 为三角区 \(u,w\ge0,\ u+w\le h\) 上 \(e^{-(9+2.974)(h-u-w)}/h\) 的积分。平稳性和 c 的对称性使 \(\mu S\cdot cY=0\)。对真实漂移用变常数式，取内积再用二范收缩，
\[
 S=W+cY+\frac{\pi O}{h}\int_0^h E_{h-t}P_t^- A_*\,dt,\qquad
 \sqrt{{\cal C}_h(A)}\le \|S\|_2\le b+\beta a,\qquad a=\|OA_*\|_2 . \tag{1}
\]
邻帧噪声独立且均值零，含噪中央帧的条件期望用塔式收缩。

## 2　OU 基项的隐藏梯度

W 内把两个真半群各展开一次，先算
\[
 \overline V_k=\frac1h\int_0^h e^{-q_k(h-t)}R_tV_k\,dt,\qquad
 \pi O(\overline U-\overline P)-cY.
\]
[独立有理因子](../density_odd_audit/words.py)将动量多重集 T 上的比较乘子
\(\int_0^1\exp[-h((1-x)q_k+x\sum_{i\in T}q_i)]dx\)
向上舍入到 \(10^{-16}\) 格。对 \(\overline U,\overline P\) 一起保留[既有](../density_odd_center/lag.py)真实二范误差 \(10^{-13}\)。

使用[原隐藏矩阵](../density_static_lift/PROOF.md)的 \(w=1\) 选择，M 的每个系数乘相应二腿比较乘子。A 中无纯可见三角，故隐藏高斯负散度 \(\delta_{\gamma,H}M=O\overline U\)。令 \(E=MC_*-O\overline P=cY+E_{\rm vis}+E_h\)。c 为一次核，其余按全可见和至少一条隐藏腿分为两部。对于 n 阶有序对称核 \(e(T)\) 和每个隐藏位置 i，令
\[
 N_{ki}(T\setminus i)=\frac{n e(T)}{\sum_{j\in T,\ j\ \mathrm{hidden}}q_j}.
\]
N 可见列置零。重复位置逐个数，\(\delta_{\gamma,H}N=E_h\)。与零滞后情形不同，(1) 的 \(A_*\) 保持在真实反向半群内，N 的定义和 E 都不扣零滞后 \(K/2\) 或 \(Q_*/2\)。由 \(\nabla\log(d\mu/d\gamma)=C_*+P-A_*\) 两次分部得到
\[
 \pi O(\overline U-\overline P)-cY
 =\pi\left[D_0+NP-MA_*+NQ_*/2-NZ/2\right],\quad
 D_0=E_{\rm vis}+NC_*+MP. \tag{2}
\]
分部先截断全空间，用多项式矩和二次余速一同去掉截断。粗项只在一范作恒等变换，再用下节的 W 测试。

[compact.py](compact.py) 将 E 的所有词数、一次梯度和高斯二矩同[独立审查](../density_odd_audit/REPORT.md)核对。按[定向整数乘积](../density_static_lift/directed.c)的原输入顺序，右矩阵取 N 与 M，左力取 \(C_*,P\)。在 \(D_0\) 的一至六阶同一词先加再平方。每壳的 [9](9.json.gz)、[18](18.json.gz)、[45](45.json.gz) 分箱含所有正负子动量。主三壳实二范上端 .004679521。N 的第 i 列固定了余腿动量 \(k-i\)，故用[固定复输出转移](../density_gradient_cost/PROOF.md)得到矩阵行的高斯矩至 64 次，再按密度半径转移。合并正负方向后 \(n_p=\|\|N\|_F\|_p\)，有 \(n_4\le.005070310,\ n_{12}\le.026870492\)。

## 3　两段的同刻差和显式交叉

令 \(A_+=D\cdot\nabla R_wD,\ A_-=g\cdot\nabla R_wg\)。保留积分因子 \(E_{h-u-w}/(2h)\)。W 的余项为
\[
 P_u^+ A_+-P_u^- A_- -
 2P_u^-\left(P\cdot\nabla R_wg+g\cdot\nabla R_wP+2P\cdot\nabla R_wP\right)
 +P_u^-\big((Z-Q_*)\cdot\nabla R_w f\big). \tag{3}
\]
第一组先取同一场的正反差，五阶核消去，再按真实端点后验支付半群差，使用[原八格上包](../density_odd_motion/PROOF.md) .007391955。

第二组前两项合并为 \(B(w)\)。给定输出 k、d 条有标号的余腿，取划分 L、R，长度 m、n，另取 l 个有序共享腿 J。设 \(i=\sum L+\sum J\)，\(T=(i,R,-J)\)。每笔对 d 倍阶乘有序核的贡献是
\[
 \frac{(m+l)!(n+l)!(n+l+1)}{l!\prod_{j\in J}q_j}
 \left[g_i(L,J)P_k(T)+P_i(L,J)g_k(T)\right]
 e^{-w\sum_{j\in T}q_j}.
\]
理由是夹带的微分槽先取出一腿，再对左右剩余词做跨词 Wick 收缩。\(g\) 至三阶，P 至四阶，故 d 至六阶。t 表示括号内两笔按共同频率合并后的全部系数，\(\lambda=h\sum_{j\in T}q_j\)。[product.c](product.c) 对 \(w/h=0,1/2,1\) 三个结点在同一词内完整有符号求和，各结点用[有理指数上下界](combine.py)舍入到 \(2^{-20}\) 格。两个半格线性插值误差均不超过 \(\lambda^2/32\)。整段上端取三个结点的最大绝对值，再加各笔 \(|t|(2^{-20}+\lceil2^{20}\lambda^2/32\rceil2^{-20})\)。t 的算术误差独立支付，精确指数不超过一。

左右核输入在 \(2^{-52}\) 格上取最近整数，已检查绝对值不超过 4。每笔原始乘法、还原与最多三个接触除法合计预留 12 格，系数阶乘另外乘回，求导因子 \(n+l+1\) 已在右输入中。d 非零时共享至多两条。按 64 划分、三类共享数、每类至多 \(123^2\) 个选择、核乘积还原至多 \(2^{57}\)、系数至多 \(4!3!\)、每笔两项及结点和误差乘子至多 \(2^{21}\) 计，累加小于 \(2^{110}\)。平方前核验含余量输入小于 \(2^{58}\)，以后逐腿向上除以 \(q_i\) 并除以 \(d!\prod m_j!\)，各箱加前小于 \(2^{124}\)。[三个](dual9.json.gz)[定向](dual18.json.gz)[分箱](dual45.json.gz)按原固定动量四顶点转移，单复输出真实二范上端依次 .099994、.079641、.070545。W 的第二组总价取
\[
 d\left(\|OB(w)\|_2^{\rm up}+2\|P\|_4\|\|\nabla OR_wP\|_F\|_4^{\rm up}\right)
 \le .000491699 .
\]
本节只对比较指数作插值，未用时间网格近似真半群。

## 4　未知余速、显式中心与同一测试

记 \(\tau=.015918660718898639245\)。有
\(\|A_*\|_2\le\|Z\|_2=\|Q_*\|_2\le\tau\)。[分壳证书](../density_history_shell/REPORT.md)给
\[
 z=\|OZ\|_2\le z_m=.009190643051194450960618,\qquad
 a\le(z+L)/2,\quad L=.004746618829553993475156 .
\]
这里 z 用全部可见方向，不先作条件平均。对 \(X_0=KC_*+HP\) 用[十三项转移](../density_static_lift/PROOF.md)和[八范](../density_history_shell/joint.json)得
\(\|Q_*\|_4\le\|X_0\|_4+\|K\|_{8,F}\|P\|_8/\sqrt2\le.115465263\)。
对 \(p\ge4\) 用
\(
  R(p)=\tau^{1-4/p}\|Q_*\|_4^{4/p}
\)
上包 \(\|Q_*\|_{2p/(p-2)}\)。令 \(G=\nabla OR_wf\)，\(g_p\) 为全 w 的 Frobenius p 范上端。N 和 G 分别使用逐行比较矩 \(m_p\)，按 \((m_p+\sigma\sqrt{m_{2p}})^{1/p}\) 转移，再作实行平方加和。于是 (2) 的 \(NQ_*/2\) 至多 \(n_6R(6)/2\)，(3) 最后一项的显式部分至多 \(d g_{10}R(10)/2\)。加上 (2) 的 \(D_0,\ NP\)，(3) 第一、二组和 OU 舍入，得到 \(b_0\le .014217657\)。

以 W 测试，\(w_4=\|W\|_4^{\rm up}=1.635934872583855545635\) 继承[同一 c 的上界](../density_odd_center/lag.json)。三笔未知项只用 Z 或 \(A_*\) 二范。对 (3) 把 \(P_u^-\) 转给测试，正向半群保持真实稳态，二、四范上包不变。M、G 分别用
\[
 F_i(b)=\sqrt{\ell_i+d_i(w_4/b)^2},
 \quad d_i\ge\|(\|i\|_F^2-\ell_i)_+\|_2.
\]
M 按[指数倾斜](../density_odd_audit/REPORT.md)用最大单坐标的密度，G 按[梯度正部](../density_odd_center/REPORT.md)对二、四阶超额各择一个高斯矩上端。N 用
\(F_N(b)=n_{12}(w_4/b)^{1/3}\)，因为 \(\|W\|_{12/5}\le b^{2/3}w_4^{1/3}\)。对 M、N 的输入只需隐藏列，故
\[
 b\le b_0+\sqrt{\tau^2-a^2}\,F_M(b)
    +\tfrac12\sqrt{\tau^2-z^2}\,F_N(b)
    +\tfrac12 d\tau F_G(b). \tag{4}
\]
有界测试先核实，截断趋于 W 时以上估计对测试差仍成立。这避免了对未知真实余速使用四范。

置 \(a_m=(z_m+L)/2\)，试值 t。若 \(\|S\|_2>t+\beta a_m\)，由 (1) 有 \(b>t\)，可把 (4) 中的 \(F_i\) 换为 \(F_i(t)\)。先对 a 后对 z 最大化 (1) 加 (4) 的上端。以下不等式保证两次都在右端取最大，
\[
 \beta\ge F_M(t)\frac{a_m}{\sqrt{\tau^2-a_m^2}}
       + F_N(t)\frac{z_m}{\sqrt{\tau^2-z_m^2}} .
\]
当用 β 的向上包时，上式只需对该包验证。若 (4) 右侧在 \(t,a_m,z_m\) 处不超过 t，则与假设矛盾。上端为 \((t+\beta a_m)^2\)。t 只是一变量检验参数，不单独作为 b 的上端。[异路复算](check_price.py)从回执向外取数，固定 \(t=.0176246526\) 仍通过检验。

|对二范的费用|上端|
|---|---:|
|OU 消去后 \(D_0\) 和 NP|.005424481|
|两向真实传播主差|.007391955|
|两项共同指数及剩余显式梯度|.000491699|
|已知 Q 中心两项|.000909523|
|M 测试|.001333341|
|N 测试|.000790658|
|粗余速乘梯度|.001282998|
|反向一级 \(A_*\) 传递|.006804379|

## 5　复算与限制

~~~powershell
python -B -X utf8 goal03_dynamic/density_lag_lift/bound.py
python -B -X utf8 goal03_dynamic/density_lag_lift/check_price.py
python -B -X utf8 goal03_dynamic/density_lag_lift/inspect_lag.py
python -B -X utf8 goal03_dynamic/density_lag_lift/compact.py
python -B -X utf8 goal03_dynamic/density_lag_lift/combine.py
~~~

前两条为短回放。[第三条](inspect_lag.py)用共享腿多重集、有理核和指数倒数上下界独立检查[30 个指定词](audit.json)，覆盖三壳、零模、重复腿、相反动量和三至六阶。每行先列余词十六进制索引、基项整数、直接分数取整及误差，后列时变整数上端、误差和三个结点的有符号值。选词检验不代替完整枚举。后两条用支持 128 位整数的 C 编译器复算完整定向表。全程沿用上游密度半径和传播账的条件，本项没有新增随机误差、轨迹或确认材料。全部 123 个实模保留，传播余项按真半群约束。初态到稳态及原 MH 微步到连续过程的误差不由这项证明覆盖。
