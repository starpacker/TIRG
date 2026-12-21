# B 相机的双向预测二矩

**原三维连续主动稳态中，保持原 B 读出和五帧传感器噪声，单盒相机 KL 至少为 \(0.000050730700341198786\) nat。** 证书在同一稳态将真实正、反向预测用于不同段，还将同一段中的漂移拆出一个有符号同刻多项式。本节承接[固定权和原单段矩](../density_tri_variance/PROOF.md)、[原三模均值](../density_tri_lag/REPORT.md)与[真实密度能量](../density_tri_velocity/ENERGY.md)的前提。没有新增抽样、预热或时间步收敛结论。这个方向见证不能给定临界指数或通过 Gate D。

## 1　固定读出与正向延拓

动量取 \((1,0,0),(1,1,0),(-2,-1,0)\)。和为零，三腿互异，无共轭重复。\(h=.004\)，\(u=(12,21,48)\)，
\[
 q_i=u_i-.026,\quad Q=\sum q_i,\qquad
 W_i=h w_i/I_i,\quad w=(-.115,-.195,-.92),
\quad I_i=\frac{e^{-u_i h}-e^{-(81-u_i)h}}{81-2u_i}.
\]
在任一无噪边内记 \(x=X(0),Z=X(t), e_i=e^{-q_i(h-t)}\)，下标 j、k 为 i 以外两腿。置
\[
 K_t=\Re\sum_i W_i(e_i x_jx_k Z_i-e_je_k x_i Z_j Z_k),\qquad
 H_i=e_i(W_i x_jx_k-W_j e_k x_j Z_k-W_k e_j Z_jx_k).
\]
一条边的读出为 \(K_h\)，四边平均后加原噪声得到 O。H 是取实部前的复导数。原生成元有 \(dZ_i=(-q_i Z_i+D_i)\,dt+dM_i\)，\(d[M_i,\bar M_j]=2\delta_{ij}dt\)。对非共轭多项式作 Itô，得
\[
 K_s=K_0+\int_0^s\Re(H\cdot dM)+\int_0^s A_t\,dt,\qquad
 A_t=\Re(H\cdot D).
\]
写 \(m(s)\ge E K_0^2+\int_0^s E|H|^2dt\)，\(d(t)\ge\|A_t\|_2\)，于是
\[
 \|K_s\|_2\le \sqrt{m(s)}+\int_0^s d(t)dt,\quad
 E K_h^2\le m(h)+2\int_0^h E(K_s A_s)ds.
\]
后一式已含漂移平方，无须再加一次。第一式用前缀 Itô 等距。与[旧方法](../density_tri_variance/PROOF.md)的区别在于只对单边作正向延拓，之后控制不同边之间的条件预测。

## 2　倒放的真实预测

令 \(\theta_i(t)=W_i e^{-q_i(h-t)-(Q-q_i)t}\)，则 \(K_0=\phi(0)\Re\prod x_i\)，
\[
 \phi(s)=\sum_i(\theta_i(s)-\theta_i(h-s)).
\]
给定 \(X_s=Z\)，倒放区间 \([0,s]\)，用反向时间 \(\tau\) 和 \(y=X_{s-\tau}\)，\(\zeta=s-\tau,\ b_i=e^{-q_i\zeta}\)。对 K 的每一项以 \(b_i y_i\) 代原始 \(x_i\)，从 \(\tau=0\) 至 s 的两个端点依次为 \(\phi(s)\Re\prod Z_i\) 与 \(K_s\)。同样无 Itô 缩并，故
\[
 K_s=\phi(s)\Re\prod Z_i+M^-_{[0,s]}
 +\int_0^s\Re(H^-\cdot D^-)(\tau)d\tau,
\]
\[
 H^-_i=-W_i e_j e_k b_i Z_jZ_k+
 W_j e_j b_i b_k Z_j y_k+W_k e_k b_i b_j y_j Z_k.
\]
这里 \(M^-\) 是倒放鞅增量，其对 s 及以后的正向历史条件均值为零。物理稳态逆漂移差按[第二次 Hodge 分解](../density_hodge_product/REPORT.md)为
\(D^-=D-2U+2P-2A_*\)。实际全场 \(\|A_*\|_2\le .015918660718898639245\)，\(\|P\|_4\le.146926121506066584017\)。令
\[
 d_-=\sqrt{2.122331401124820580/2}+\sqrt2\|P\|_4,
 \qquad r_-=2\|A_*\|_2 .
\]
第一项的分母 2 来自[共同三壳](../density_history_filter/joint.json)含共轭。显式 P 的同一原因给 \(\sqrt2\)，余速球保守用全场价。对 \(s\) 及以后任意可测 L⁴ 函数 Y，结合 Hölder 得
\[
 |E K_s Y|\le p_s\|Y\|_2+r_s\|Y\|_4,
\quad
 p_s=\sup|\phi|\,\|\prod X_i\|_2+d_-\int_0^s h_4(\tau)d\tau,\qquad
 r_s=r_-\int_0^s h_4(\tau)d\tau ,
\]
其中 \(h_4(\tau)\) 一致控制 \(\|\,|H^-|\,\|_4\)。所有分部均可局部化再以稳态多项式任意阶矩和此处余速二范去截断。没有使用含场权的余速四矩。

**逆向乘子用正向创新估计。** 令 \(Z_i=l_i y_i+V_i,\ l_i=e^{-q_i\tau}\)。这是从 \(s-\tau\) 到 s 的原正向增量。向量 \(H^-_i\) 用 \(V\) 的标签子集 S 表示，各单项式均为 \(\prod_{a\in S}V_a\prod_{a\in\{j,k\}\setminus S}y_a\)。其系数乘 \(\prod_{a\in S}l_a\) 后，依 \(S=\varnothing,j,k,jk\) 顺序为
\[
 -\theta_i(h-\zeta)+
  \big(\theta_j(\zeta)+\theta_k(\zeta),\ \theta_j(\zeta),\
     \theta_k(\zeta),\ 0\big).
\]
[edge.py](edge.py) 将 \(\zeta\in[0,h]\) 切成 256 格，各指数单调，保留共同区间与相对符号后取绝对值上端。再按 \(\tau\) 的格内下端 \(l_a\) 相除。估计无条件范数，不假设 V 与倒放初帧 Z 独立。

## 3　同刻控制与段间正交

对相同三腿取固定 \(v=(1,.84,-.61)\)，
\[
 S(Z)=\Re\sum_i v_i Z_j Z_k D_i(Z).
\]
[static.py](static.py) 先合并有符号实部的 6194 个零总动量 Wick 词。普通场乘法包括所有反向缩并。用[中性四顶点](../density_phase_variance/scalar.py)计二、四阶高斯矩。另以[四顶点分阶和后续传递](../density_lag_motion/grad.py)对 \(S^2\) 再乘两次 S 得八矩。这里 S 是标量且实，向量标签维数 1，补集动量与共享腿动量互为相反。常数项用 d=0 的质量单独加入。按共同密度半径 .4251917227372341 转移，
\[
 s_2\ge\|S\|_2,\quad s_4\ge\|S\|_4,
 \qquad s_2=.030475269483556120695,\quad s_4=.193398897854502497323 .
\]
置 \(a(s)=\sqrt{m(s)}+\int_0^s d(t)dt\)，取 \(e(s)\ge\|A_s-S(X_s)\|_2\)。对段内的终点自配，上一节直接给出
\[
 E K_s A_s\le\min\{a(s)d_{\rm raw}(s),\ p_s s_2+r_s s_4+a(s)e(s)\}.
\]
其中 \(d_{\rm raw}\) 是未减 S 的估计，可用 \(d=\min(d_{\rm raw},e+s_2)\)。

当第 i 段先于第 j 段，令 \(Y_j=K_{0,j}+\int_0^h A_{j,s}ds\)。正向第 j 段鞅对整段过去正交，所以
\[
 E K_{h,i}K_{h,j}=E K_{h,i}Y_j,\qquad
 |E K_{h,i}Y_j|\le p_h f_2+r_h f_4,\qquad f_p\ge\|Y_j\|_p .
\]
第二步正是倒放预测。两段共享端帧时仍成立。由此十二个有序非对角项都不付整段鞅的平方根。\(f_2\) 取 \(\|K_0\|_2+\int d\)，\(f_4\) 使用下一节逐向估计。

## 4　分格与力范数

用[已有三壳功率校正](../density_tri_variance/PROOF.md)的实际站态上包和创新分箱。正向坐标有 \(Z_i=l_i x_i+V_i,\ l_i=e^{-q_i t}\)，将 \(V_i=U_i^{\rm noise}+\Delta_i\) 分成与 x 独立的 OU 圆高斯创新和真实漂移积分。其方差及范数分别为
\[
 \nu_i=(1-e^{-2q_i t})/q_i,\quad
 \|\Delta_i\|_p\le J_i(t)\|D_i\|_p,\quad J_i(t)=(1-e^{-q_i t})/q_i .
\]
第 2 节的逆向估计在此仅换成正向时长 \(\tau\) 和早端 y。任意系数绝对上包按[原第 3 节](../density_tri_variance/PROOF.md)计算二、四矩。将 V 全换成创新时，平方或四次中只在相同创新多重集上相乘，每项按真实起点的径向矩计价。含 \(\Delta\) 的余项逐项用 Hölder。每格只在非负单调估计中使用右端点。实际联合 \(\|\,|D|\,\|_4\le\sqrt{1.724290433895090877/2}\) 乘上乘子四范，得到 \(d_{\rm raw}\) 或 e。

正向 \(H_i\) 的四个系数为
\[
 e_i\big(W_i-W_j\rho_k-W_k\rho_j,-e_j W_k,-e_k W_j,0\big),\quad \rho_i=e^{-q_i h}.
\]
为估 e，各行逐 S 减去 \(v_i\prod_{a\notin S,a\ne i} l_a\)。以两端差的绝对值取大，再加所减项自身在格内的变化量。首项和所减项分别单调，故这是全格上包。对 \(f_4\)，记正向乘子相应的绝对系数上端为 \(b_{i,S}\)，则
\[
 \|H_i\|_8\le
 b_{i,\varnothing}\|X_j X_k\|_8+
 \sum_{(l,m)=(j,k),(k,j)} b_{i,\{l\}}
 \left[(24\nu_l^4)^{1/8}\|X_m\|_8+J_l\|D_l\|_{16}\|X_m\|_{16}\right].
\]
对 \(\sum_i\|D_i\|_8\|H_i\|_8\) 积分再加 \(\|K_0\|_4\) 即可。单向 \(\|D_i\|_p,\ p=8,16\) 由[高斯谱乘子证书](../density_round_three/PROOF.md)对 p 及 2p 两范乘 1.00000001，再以 \((D_{p,\gamma}^p+\sigma D_{2p,\gamma}^p)^{1/p}\) 上包。三模功率四乘积之类超过 22 项表的场矩直接用原角平均高斯阶乘与密度转移。

[price.py](price.py) 在时间上分 128 格。对指数沿用相邻 19、20 次 Taylor 多项式夹住，所有指数自变量在 [0,1) 内。原权舍入误差小于 \(10^{-17}\)，指数向外格 \(10^{-23}\)。固定系数至多六个有符号项、每项至多一个权重和三个指数，所有因子模不超过 2，附加 \(10^{-14}\) 足够，未用浮点搜索结果作为严格常数。

## 5　合账与复算

[二矩](checked.json)给每段 \(m(h)\le .000018322451738\)，段内另付 .000000950366861，不同段交叉绝对值至多 .000000165585063。以原 [条件独立噪声](../density_tri_variance/sensor.json) 按同一四段平均计价，得
\[
 E O^2\le\frac{m(h)+2\int E K_s A_s\,ds+3(p_h f_2+r_h f_4)}4+
 .000000278801667285447
 \le .000005221195113619266 .
\]
[bound.py](bound.py) 对[同一七阶残差负范](../density_tri_lag/exact.json)改用 \(\gamma|\nabla r|^2\le28.216558312796938\) 联合定价，费用不超过 68.379451290 微。原源、格误差、权重和[真实双积分](../density_tri_reverse/checked.json)仍全额计入，给出
\[
 2877.024532762048887807158\le 10^6\mu O/h
 \le 3025.466678500819153398461 .
\]
按原反序后验下界，\(z=L_O^2/U_{O^2}\)，由非负级数和 Jensen，
\(I_B\ge 2\sum_{j=1}^5 z^j/(2j-1)\)，结果见[回执](bound.json)。相对原 \(4.37913422\,10^{-5}\) 下端提高约 15.8%。保留全部上游计算及稳态存在前提，该比值只针对下界。

[audit.py](audit.py) 由六个单边单项式直接替换终点，另验 297 组反向时距和 396 个正向系数。用有序生成元顶点单独构造静态多项式，与 6194 词的二阶高斯质量对照。复核比较 OU 时四条边含噪二矩 \(4.629242069\,10^{-6}\) 的校准值，严谨三维上端未使用该值。默认运行只比对已保存结果。
~~~powershell
python -B -X utf8 goal03_dynamic/density_tri_sharp/static.py
python -B -X utf8 goal03_dynamic/density_tri_sharp/price.py
python -B -X utf8 goal03_dynamic/density_tri_sharp/bound.py
python -B -X utf8 goal03_dynamic/density_tri_sharp/audit.py
~~~
