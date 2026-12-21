# A 相机相邻四差的实际功率与双向预测

固定三维连续稳态、原四个间隔和五帧测量噪声。沿用[原来逐段差的定义和记号](../density_phase_variance/PROOF.md)，\(O_i=\Re(g_i f_{i+1}-f_i g_{i+1})\) 表示无噪单段，\(f=X_c,g=X_aX_d^2\)。下列 \(A,C,D\) 表示三模绝对值平方，\(P=AD^2,H=D^2+4AD\)。漂移差写 \(D^{\rm drift}\)。\(J_b(t)=(1-e^{-bt})/b\)，不写 t 指 \(h=.004\)。所有半群和真矩使用同一个 \(\mu\)。本节仅计二矩，不用任何新增样本。

## 1　改用真实平稳功率

令 \(L_0\) 为比较 OU 生成元。对三壳功率 \(Z_i\) 的普通幂，
\[
 L_0 Z_i^n=2n^2 Z_i^{n-1}-2n q_i Z_i^n .
\]
首项来自复场噪声方差 \(2\,dt\)。三模互不相反，生成元在其乘积上逐因子作用。对任意同刻多项式 \(W(A,C,D)\)，[solve.py](solve.py) 从普通最高次系数开始除以 \(2\sum n_i q_i\)，下传正迹项，求出 \(-L_0R=W-\gamma W\)，逐项核查最后常数。由物理站态，
\[
 \mu W=\gamma W+\mu(D^{\rm drift}\!\cdot\nabla R)
 \le\gamma W+\gamma Z+\sigma\sqrt{\mathrm{Var}_\gamma(\Pi Z)},\qquad
 Z=D^{\rm drift}\!\cdot\nabla R .
\]
\(\Pi\) 是 48 元带符号置换群，\(\sigma=.4251917227372341\) 为[密度二范半径上端](../density_mark_center/mass_checked.json)。任一导数位置以对应的物理漂移差替换，其余位置作普通乘法，包括每一条反向 Wick 缩并。每个群轨道合计系数 b、像数 o、词 H 贡献 \(b^2\prod n_j(H)!/(o\prod_{i\in H}q_i)\)。有理运算后逐轨道上舍入到 \(10^{-42}\) 再求和。该法把多个同刻项作为同一 W 保留正负抵消。最终也可与原同刻直接上包取小。

## 2　单段鞅强度

令 \(F=D^{\rm drift}_c,F^-=F_0-2T_c\)，\(G=D^{\rm drift}_aX_d^2+2D^{\rm drift}_dX_aX_d\)，\(G^-=G_0-2T_a X_d^2-4T_d X_aX_d\)，其中 \(F_0,G_0\) 的漂移差换成 \(D^{\rm drift}-2U\)。写 \(v=U+T\)。[二次 Hodge](../density_hodge_product/REPORT.md) 与[单方向二范](../density_odd_center/center.json)给
\(t_i\ge\|T_i\|_2\)，可取 \(t_i=\|P^{\rm Hodge}_i\|_2+.015918660718898639245/\sqrt{n_i}\)，\(n_{a,c,d}=6,24,12\)，根号在分母下舍入。下文所有无下标范数均对真稳态。

记 \(c_0=\gamma C\)，反向功率满足
\[
 (L^-+2\alpha)(C-c_0)=2\Re\bar f F^-.
\]
对任意实场函数 W、\(s\ge0\)，
\[
 |2\Re\mu(\bar f F^- P_s W)| \le
 B(W)=2(\|\bar f F_0\|_2\|W\|_2+2t_c\|f\|_4\|W\|_4).
\]
这里 \(P_s\) 指真实半群。中性的 \(\bar f F_0\) 先乘场包括所有缩并，再用[四点图](../density_phase_variance/scalar.py)和密度半径，\(C,F_0\) 从未作独立假设。故
\[
 E[C_0 H_s]\le e^{-2\alpha s}\mu(CH)+(1-e^{-2\alpha s})c_0\mu H+
 J_{2\alpha}(s)B(H).
\]
还可在最后一项取 \(B(H-\gamma H)\)，但此时必须补上 \((1-e^{-2\alpha s})(\mu C-c_0)\gamma H\)。以下实施只使用未中心化形式，除非同时计入此修正。

鞅方差按 \(s\in[0,h]\) 积分，强度 \(e^{-2\alpha(h-s)}\mu P+e^{-2\beta(h-s)}E[C_0H_s]\)。取
\[
 E_*=\frac{e^{-2\alpha h}-e^{-2\beta h}}{2(\beta-\alpha)},\qquad
 W=J_{2\alpha}P+(J_{2\beta}-E_*)c_0 H+E_*CH,
\quad m=\mu W+\frac{J_{2\beta}-E_*}{2\alpha} B(H).
\]
以第 1 节给 \(\mu W\) 上端。三项系数均先向上包络，因为相乘的三个功率非负。鞅瞬时强度另沿用原统一上端 l。

## 3　两段之间只保留漂移

每条真实无噪段正向有 \(O_i=M_i^++R_i^+\)，反向有 \(-O_i=M_i^-+R_i^-\)。其中 \(M^\pm\) 是两种时间方向下的鞅增量。正向 R 由端点 \((e^{-\alpha h}-e^{-\beta h})\Re fg\) 加两个漂移积分构成，积分内分别为 \(e^{-\alpha(h-s)}g_0F_s,-e^{-\beta(h-s)} f_0G_s\) 的实部。反向换成逆漂移并以逆向的初帧作端点。在 \(i<j\) 时精确有
\[
 E O_i O_j=E O_i R_j^+=-E R_i^- R_j^+ .
\]
第一步正向鞅对整段过去正交，第二步反向鞅对整段未来正交。相邻段共用的帧在两滤过中都已知，无须独立性假设。此处的 \(R_i^-\) 只需有可配对的矩，推导时先消去 \(M_j^+\)，再把 \(O_i\) 替成逆向分解。

令 \(p,r_1,r_2\) 为[旧单段上包](../density_phase_variance/PROOF.md)的端点和两个漂移积分二范，\(u=p+r_1+r_2\)。由四、十二阶矩得正向三范
\[
 z=(e^{-\alpha h}-e^{-\beta h})\|fg\|_4+
 J_\alpha\|g\|_{12}\|F\|_4+J_\beta\|f\|_{12}\|G\|_4.
\]
逆向先取 \(F_0,G_0\) 的分量，二范上端
\(r=p+J_\alpha\|g\|_4\|F_0\|_4+r_0\)。估 \(r_0\) 时，逆向早帧 C 在正向的较晚时刻，于是用正向的 C 方程
\[
 E[|G_0(X_0)|^2 C_s]\le v_0+(1-e^{-2\alpha s})
 \left(\frac{\|G_0\|_2^2+\|\bar f F\|_2\|G_0\|_4^2}{\alpha}-v_0\right)_+,
\quad v_0\ge\mu(C|G_0|^2).
\]
按 \(J_\beta e^{-\beta(h-s)}ds\) 积分再开根得 \(r_0\)。这些中性多项式仍用四顶点。\(G_0\) 四范使用[逆端点高斯四矩](../density_phase_reverse/exact.json)及[原 Fock 八矩](../density_phase_force/PROOF.md)作密度转移，程序核验代入上包的单调条件。

逆向剩下的 T 仅有二范。给定偶数 \(k\ge 6\)，与正向 R 作整体 Hölder，\(1/b=1/2-1/k\)，\(\|R^+\|_b\le z^{6/k}u^{1-6/k}\)。每一对不同段的乘积期望绝对值上端为
\[
 d=ur+2z^{6/k}u^{1-6/k}
 \left[J_\alpha t_c\|g\|_k+
 J_\beta\|f\|_{2k}(t_a\|X_d^2\|_{2k}+2t_d\|X_aX_d\|_{2k})\right].
\]
条件可积性由同式给出，另 \(M^-\) 有二范。确定性比较 \(k=6,8,\dots,14\)，取 8。\(d\le1.100262\,10^{-7}\)。

## 4　段内与噪声

端点同该段鞅正交。漂移积分与鞅的交叉只用到相应时刻的鞅前缀。令 a(s) 为第 2 节两项鞅强度的逐时上端，使用未舍入的真实同刻矩、半径项 \(B(H)\)，在最后才以 \(\int a\le m\) 计价。\(l_0=2(\beta-\alpha)>0\)。将 a(s) 除以 \(e^{l_0s}\) 后，各项分别正比于 \(e^{(2\alpha-l_0)s}\)、1、\(e^{2\alpha s}-1\)，系数均非负。因此按 \(e^{l_0s}\) 作密度，a 的余因子与 \(J_b(h-s)\) 反向单调。对 \(b=\alpha,\beta\) 分别有
\[
 \frac{\int_0^h e^{-b(h-t)}E|M_t|^2\,dt}{J_b}
 \le\int_0^h a(s)\frac{J_b(h-s)}{J_b}\,ds
 \le m\,\frac{1-J_{b+l_0}/J_{l_0}}{1-e^{-bh}}=:m\,\omega_b .
\]
两步依次用 Fubini 和反向 Chebyshev 积分不等式。按 \(e^{-b(h-t)}dt\) 作 Cauchy。两个 \(r_i\) 的旧上包都已控制相应加权平方积分。所以
\[
 E O_i^2\le m+u^2+2\sqrt m(r_1\sqrt{\omega_\alpha}+r_2\sqrt{\omega_\beta})=:e .
\]
[初算](checked.json)沿用旧逐时上端与线性增长取小，[最终](sharper.json)只将这一处换为重排。

噪声仍用[三支独立圆读数的条件正交](../density_phase_variance/PROOF.md)，令 \(s_c\) 为原 c 支方差上端，V 为 g 噪声条件方差，\(x=2J_{2\alpha}\)。记
\(c_f=\|\bar fF\|_2\|V\|_2,\ c_r=B(V)/2\)。端点单支价格
\[
 b_0=s_c\mu P+e^{-2\alpha h}\mu(VC)+x\mu V+
 2J_{2\alpha}\max(c_f,c_r).
\]
这是正、逆 C 变常数式的共同上端。中点用
\[
 E V_h|f_{2h}-f_0|^2
 \le 2x\mu V+2J_{2\alpha}(c_f+c_r)
 +2J_\alpha\left[e^{-\alpha h}\|f V\|_2(\|F_0\|_2+2t_c)
       +\|F\|_2\sqrt{E[C_0 V_h^2]}\right]=b_f .
\]
这里对交叉项先从正向后半段条件化，再对前半段倒放。两端的 \(e^{-2\alpha h}\mu(VC)\) 正好相消。最后一因子用上游两个功率的中心化平方混合界。对 g 令 \(r(t)=\Re\mu\bar g P_tg\)。由平稳性 \(r'(0)=-\mu H\)。\((\partial_t+\beta)^2r=\Re\mu\bar G^-P_tG\) 的绝对值至多
\[
 R_*=\|G_0\|_2\|G\|_2+
 2(t_a\|X_d^2\|_k+2t_d\|X_aX_d\|_k)
 \|G\|_2^{1-4/k}\|G\|_4^{4/k},
\]
其中 \(k=4,6,\dots,16\) 取小。于是 \(t=2h\) 下
\[
 E|g_t-g_0|^2\le
 2te^{-\beta t}\mu H+
 2\frac{1-(1+\beta t)e^{-\beta t}}{\beta^2}
 (\beta^2\mu P+R_*)=:b_g .
\]
中点价格 \(b_1=(s_cb_g+b_f)/2\)，双支价格 \(b_2=s_c\mu V\)。与旧价格逐个取小。四条边共有两端三个中点，故条件实方差的总费用为
\(b=(b_0+3b_1+4b_2)/16\)。

## 5　结论、核验与范围

由四个对角项和十二个非对角项，四段含噪反向差的平均满足
\[
 E\widehat O^2\le(e+3d)/4+b\le 0.000000971240841307691.
\]
未除 4 的和的二矩上端 \(0.000015539853460923055\) 使用未向上显示的最终合计。相对[前版](../density_phase_variance/checked.json)，平均二矩上端降低约 34.7%。这只改善单盒可见读数的不确定度上包。没有为临界指数、离散准备段或确认数据提供新证据。

[audit.py](audit.py) 用独立路线先对各功率作 Wick 展开，每个非空词除其 OU 频率，再直接应用[原生成元列](../cubic_control/lift.py)。四项的高斯均值修正和轨道误差逐个复核。累积重排权以 32 阶展开作数值交叉检查，独立噪声单项式核对 99 项。主脚本中的指数均以相邻 Taylor 和夹住，平方根与有理幂向上舍入，分母按相反方向取值。程序按默认选项复核既有回执。
~~~powershell
python -B -X utf8 goal03_dynamic/density_lag_variance/solve.py
python -B -X utf8 goal03_dynamic/density_lag_variance/interval.py
python -B -X utf8 goal03_dynamic/density_lag_variance/sharper.py
python -B -X utf8 goal03_dynamic/density_lag_variance/audit.py
~~~
