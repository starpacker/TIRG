# 反向相机标记和同刻高阶余量的联合定价

在原三维主动连续盒中，同刻余项和反向标记都来自同一稳态密度。保留这一约束后，只用原四阶试探和已有频带回执即可把相机三壳的真实平方范上端从 1.748871 降至 **1.683806**。下表中 \(q\) 是假定的标记对偶平方范上端，单位与[末次漂移](../density_full_drift/REPORT.md)相同。四个 q 仅用于灵敏度比较。真实标记仍须另给符合条件的 q。

|q|分别付费|只联合旧中心|再优化两侧中心|
|---:|---:|---:|---:|
|30|23.33358|22.72403|22.47582|
|50|25.44135|24.66389|24.34749|
|100|29.31471|28.23865|27.80102|
|200|34.79247|33.31425|32.71314|

这些费用仅含六至十阶未知源及反向主项。其余低阶误差、反向速度球、半群余项、实际准备和时间步费用均不含。证明使用同一真实稳态的原解析证书，无新增抽样、物理轨迹或确认数据。

## 1　控制同一密度的两个平方

沿用[原伴随约束](../density_extra_freq/REPORT.md)，内积相对比较高斯 \(\gamma\)。真实密度 \(r=d\mu/d\gamma\)，原四阶试探 \(g\)，\(e=r-g\)，\(H\) 为正 OU 算子，\(L\) 为真实生成元。记 \(R=L^\dagger g,\ J=L^\dagger1,\ V=J/2\)，令
\[
 D=H-144+146.88\Pi_0,\quad
 Q_j=b_j+\eta_j H-V,\quad k_j=b_j/144,\quad \ell_j=1-\eta_j-k_j.
\]
由[补偿形式](../density_compensate/energy.json)和[带相机的形式](../density_current_delta/PROOF.md)，
\[
 Q_j[f]\ge w_j N(f)/2,\qquad
 N(f)=\sum_{K_i\in\{9,18,45\}}\xi_i\|\partial_i f-U_i f\|^2,\quad
 \xi_i=4K_i/(K_i+2.974)^2 .
\]
其中 \(K_i=9|i|^2\)，\(U\) 为原显式二次流，各壳含全部实坐标。两行参数依次是
\[
 (b_j,\eta_j,w_j)=(43.27802432937124,.632310375,0),
 \quad(106.019363906016475/2,.6075,1.35).
\]
令 \(\mathcal N\) 为 N 的二次型算子，\(P=\mathcal N g,\ Z=\mathcal N1\)。取任意 \(f=tg+s\)。因 \(\gamma e=0\)，真实平稳方程给出
\[
 k_jD[e]+\ell_jH[e]+Q_j[e]=\langle e,R\rangle .
\]
这是[原平稳平方恒等式](../density_mark_center/PROOF.md)，沿用其真实尾性及分部极限。展开 \(Q_j[e-f]\ge w_j N(e-f)/2\)，其中
\(N(e-f)=N(r)-2\langle e,\mathcal N(g+f)\rangle-N(g)+N(f)\)。
代入 \(L+L^\dagger=-2H+2V\) 和 \(\langle e,Lg\rangle=-\langle g,R\rangle\) 后得
\[
 k_jD[e]+\ell_jH[e]+\tfrac12 w_jN(r)
 \le\langle e,S_j\rangle+q_j,
\quad
 S_j=(1+t)(R+w_jP)+t F_j+s(J+w_j Z),
\]
\[
 F_j=2[(1-\eta_j)H-b_j](g-1),\qquad
 q_j=Q_j[f]-t\langle g,R\rangle+\tfrac12w_j[N(g)-N(f)] .
\]
源的常数可自由调整。为避免与最后的标记 q 混淆，\(q_j\) 仅为此处的常数费用。

对任意 z 重置 \(S_j\) 的常数使 \(Y=S_j-Dz\) 无常数项。取原 7959 列 B 和正定下阵 M，\(B^*e=-B^*g\)。原有符号逆不等式给
\[
 4k_j\{\langle e,Dz\rangle-k_jD[e]\}
 \le D[z]+c^\top M^{-1}c,\qquad c=B^*z+2k_j B^*g.
\]
令 \(x=H^{1/2}e,\ h_j=H^{-1/2}Y/(2\ell_j)\)，完成平方得到
\[
 \boxed{\|x-h_j\|^2+\frac{w_j}{2\ell_j}N(r)\le R_j,\qquad
 R_j=\frac{D[z]+(k_j/\ell_j)\|H^{-1/2}Y\|^2+c^\top M^{-1}c+4k_j q_j}
 {4k_j\ell_j}.}                                                   \tag{1}
\]
式中 \(R_j\) 表示平方半径上端，与 \(R=L^\dagger g\) 区分。两侧保留的是同一个 x。

## 2　不增加大矩阵的相机试探

记 \(D'_j=D+(\ell_j/k_j)H{\bf1}_{H>144}\)，\(P_-\) 为 \(0<H<144\) 的投影。第一行沿用 [Fenchel 形式](../density_fenchel/REPORT.md)，
\[
 z_0=(D'_0)^{-1}\{R+v_0\,1+l P_- R+t_0(R+F_0)+s_0J\}.
\]
因此高频上 \(Y_0=(\ell_0/k_0)H z_0\)，低频上 \(Y_0=-l P_-R\)。原五维矩阵已含 \(4k_0 q_0\) 与低频平方费用。

第二行取 \(A=R+w_1P\)，它的常数按原相机证书置为 \(-.55\)。取
\[
 z_1=(D'_1)^{-1}\{(1+t_1)A+v_1\,1+t_1F_1\}+s_1(D'_0)^{-1}J .
\]
\(s_1\) 有意用第一行的 J 列。原真实源的 \(s_1 w_1Z\) 以及两个分母差异均留在 \(Y_1=S_1-Dz_1\) 里，完整计入平方。因
\[
 (D'_j)^{-1}F_j-2k_jg=-2k_j\,1+2\ell_j P_- H D^{-1}g ,
\]
令 \(u=t_1\ell_1/\ell_0\)，第二行 c 可写为原相机列的 \(1+t_1\) 倍，再加原五列系数
\[
 (-u,\ v_1+2.88\cdot 2(k_0u-k_1t_1),\ 0,\ u,\ s_1).
\]
这里 \(2.88=D(1)\)，第一列含 \(2k_0 B^*g\)，第四列不含此项。此变换避免新解任何 7959 维系统。

[compact.py](compact.py) 用原 [低阶相机核](../density_mark_center/low.py) 在 848 个零至四阶轨道上作有理计算。直接项先取原相机 direct 乘 \((1+t_1)^2\)，再在这 848 行逐行减去该基准并加回 \(D[z_1]+(k_1/\ell_1)\|H^{-1/2}Y_1\|^2\)。所有新列均不超过四阶，故更高阶没有差值。另算 \(q_1\) 及前四阶 \(\|h_0-h_1\|^2\)。轨道系数是与轨道平均的内积，乘积需除该平均的方差。特别地
\[
 Q_1[g]=b_1\|g\|^2-(1-\eta_1)\langle g,Hg\rangle-\langle g,R\rangle,\quad
 Q_1(g,1)=b_1-\langle g,J\rangle/2,\quad
 N(g,1)=\gamma P,\quad N(1)=\gamma Z .
\]

[paired.py](paired.py) 的逆项利用 [已有整数内积](../density_fenchel/correction.json) 和[相机试解](../density_mark_center/camera_answer.json)。令 y 是相机试解，\(y_i\) 是旧五向量，\(\|My_i-c_i\|\le\epsilon_i\)，\(\hat c_i\) 逐分量宽度为 \(d_i\)。所需新增交叉满足
\[
 |y^\top My_i-y^\top\hat c_i|\le\|y\|\epsilon_i+|y|^\top d_i.
\]
程序以绝对系数支付此项。任意线性组合的剩余解误差再以原最小本征值下端补偿，使用
\((\sqrt{y_{\rm mix}^\top M y_{\rm mix}}+\epsilon_{\rm mix}/\sqrt{\lambda_{\min}^{\rm lower}})^2\)。
[audit.py](audit.py) 从另一侧以 \(y_i^\top\hat c_{\rm cam}\) 复核五个交叉，全部落在各自误差和内。式 (1) 对第二行单独取 \(10^8(v_1,t_1,s_1)=(-20229527,-6763115,5454883)\)，得 \(N(r)\le1.6838052730773905\)。

## 3　联合物理费用

令 \(T=\sum_{n=6}^{10}T_n\)，各阶只需 \(N_n\ge\|H^{-1/2}T_n\|\)，可以有任意符号及未指定的方向。因 g 至多四阶，\(\mu T=\langle x,H^{-1/2}T\rangle\)。标记分量为 \(S_i^{\rm cam}\)，满足
\[
 |\gamma(\nabla r-Ur)\cdot S^{\rm cam}|\le\sqrt{q N(r)},\qquad
 q\ge\sum_i\|S_i^{\rm cam}\|^2/(n_i\xi_i).
\]
后一求和针对三个已经按同壳合并的代表 \(a,c,d\)，立方对称性给对应壳大小 \(n_i=6,24,12\)。若同壳多条方向没有先旋回代表相加，必须另行证明所用 q。这里只需要前一不等式。

取 \(0<\theta\le1\)，\(p=w_1/(2\ell_1)\)，\(h=(1-\theta)h_0+\theta h_1\)。两式 (1) 的凸组合给出
\[
 \|x-h\|^2+\theta pN(r)\le
 R_*=(1-\theta)R_0+\theta R_1-\theta(1-\theta)\|h_0-h_1\|^2 .
\]
因此对任意两项符号，
\[
 \boxed{|\mu T+\gamma(\nabla r-Ur)\cdot S^{\rm cam}|
  \le\sum_n N_n\|\Pi_n h\|+
       \sqrt{R_*\big(\sum_n N_n^2+q/(\theta p)\big)} .}           \tag{2}
\]
这里 \(\Pi_n\) 表示第 n 阶。式 (2) 是在直和空间做一次 Cauchy，未假定两项独立。

按 \(n,\lambda\) 将各阶中心再次正交分组。高频时六至八阶 \(h_j\) 的块范为
\[
  \frac{|1+t_j|\sqrt{\lambda}\,\|(R+w_jP)_{n,\lambda}\|}
    {2[(k_j+\ell_j)\lambda-144k_j]} .
\]
低频的第一行为 \(|l|\|R_{n,\lambda}\|/(2\ell_0\sqrt\lambda)\)，第二行为零。九、十阶两者都是零。由 [R 的整数分箱](../density_adjoint4/fixed.json) 和 [相机分箱](../density_mark_center/camera.json) 直接获得这些块范的双侧包络。每块混合中心的范用上端三角和，中心差平方用两个区间距离的平方下端，再加精确一至四阶差。第五阶差仅用零下端。程序对开方分别作向下和向上有理截断，表中的 gap 字段只供显示，扣除采用未转小数的分数。没有重新使用同一项的能量。

## 4　复核和接入

在仓库根运行。只读已存输入。第一条复算不加相机试探的旧中心，第二条核对 848 个紧支撑行，第三条核对固定有理参数下的最终上包，第四条独立核验逆交叉、逐频转换与 Young 上界。

~~~powershell
python -B -X utf8 goal03_dynamic/density_shared_cam/charge.py
python -B -X utf8 goal03_dynamic/density_shared_cam/compact.py
python -B -X utf8 goal03_dynamic/density_shared_cam/paired.py
python -B -X utf8 goal03_dynamic/density_shared_cam/audit.py
~~~

在该目录的独立 Python 进程可调用 paired.price(q,n)，n 为 6 至 10 阶五个有理上端，缺省用 [原五数](../density_full_drift/enclosed.json) 的 dual.inputs。返回分数上端与显示字典。paired.evaluate(q,params,n) 接受指定的八个整数，依次是 \(10^8\) 倍的 \((\theta,v_0,l,t_0,s_0,v_1,t_1,s_1)\)。fit.suggest(q,n) 可提议新参数，浮点拟合只用于选择参数。pilot.py 为首轮探测，不参与上包。以上均不改变观测、重开或 Gate D 条件。
