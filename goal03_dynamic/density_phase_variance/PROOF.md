# 原 A 相机相邻反向差的二矩

四个相邻反向差的**平均**在原三维连续主动稳态下有二矩上端 \(1.488054\,10^{-6}\)，含原五帧测量噪声。无噪部分至多 \(1.365822\,10^{-6}\)，条件噪声部分至多 \(1.222318\,10^{-7}\)。未除 4 的总和二矩至多 \(2.380886\,10^{-5}\)。这是单盒辅助读数的方差控制，未替换原 Σ 统计量。均值、启动和时间步需另证。

## 1　同刻矩及读数

取 \(a=(1,0,0),c=(1,2,0),d=(-1,-1,0)\)，\(f=X_c,\ g=X_aX_d^2\)，把加帽量记为同帧加噪后再构造 f、g。令
\[
 O= N^{-1}\sum_{j\in I}\Re(\widehat g_j\widehat f_{j+1}-\widehat f_j\widehat g_{j+1}),\qquad N=|I|,\quad I\subset\{0,1,2,3\}.
\]
记 \(A=|X_a|^2,C=|X_c|^2,D=|X_d|^2,\ P=AD^2,\ H=D^2+4AD\)。对任何同刻实多项式 W，用轴置换和符号翻转组成的 48 元群平均 \(\Pi\) 及[原密度半径](../density_mark_center/mass_checked.json)
\[
 \mu W\le\gamma W+.4251917227372341\sqrt{\operatorname{Var}_\gamma(\Pi W)}=:\mathcal B(W).
\]
[power.py](power.py) 用三壳互异且每模 \(q_k|X_k|^2\) 为单位指数，逐组累计重合腿的阶乘矩。两个非负同刻函数 U,V 在不同时刻相乘还可用
\[
 E U_0 V_t\le\mu\{UV+[\theta(U-\gamma U)-(V-\gamma V)]^2/(2\theta)\}
\]
作为同刻上包。这是把中心化乘积拆成两个平方，再用平稳性。程序取 \(\theta=\sqrt{\operatorname{Var}_\gamma V/\operatorname{Var}_\gamma U}\) 的正上舍入。

## 2　正向鞅

令 \(\alpha=q_c,\beta=q_a+2q_d,\ q_i=2.974+9|i|^2,\ h=.004\)。在 [真实漂移](../density_phase_time/PROOF.md) 中写 \(F=D_c^{\rm drift},\ G=D_a^{\rm drift}X_d^2+2X_aX_dD_d^{\rm drift}\)。每段从 j 帧开始。对 f,g 用变常数公式，去噪后每个差是鞅项、\((e^{-\alpha h}-e^{-\beta h})\Re(f_jg_j)\) 和两个漂移积分之和。两个积分分别带因子 \(g_j e^{-\alpha(h-s)} F_s\) 及 \(-f_j e^{-\beta(h-s)}G_s\)，s 为从本段起点算的物理时间。鞅项有相同指数及可预测乘子。因三个复 Brownian 正交且 \(E|dX_i^{\rm noise}|^2=2ds\)，取实部后鞅瞬时均方为
\[
 e^{-2\alpha(h-s)}\mu P+e^{-2\beta(h-s)}\mu[C P_s H],
\]
其中 \(P_s\) 是真实半群。这一步计入 \(\partial_d g=2X_aX_d\)，无反向重复腿的 Itô 缩并。

比较 OU 半群在 a,d 两壳上的作用记 \(R_s\)，其噪声方差 \(v_i(s)=(1-e^{-2q_i s})/q_i\)。由 \(\mu P_s=\mu\) 及一次 Duhamel，
\[
 \mu C P_s H=\mu[(\gamma C)H+(C-\gamma C)R_s H]+
 \int_0^s \mu[(C-\gamma C)P_{s-u}(D^{\rm drift}\cdot\nabla R_u H)]du.
\]
首项在比较律下均值与 CH 相同。径向幂的 Wick 展开系数均非负，因为每对只在反向腿之间缩并并乘正协方差。\(C-\gamma C\) 为恰一对 Wick 腿。对 a,d 壳缩减系数后，群平均方差不会增大。此论证允许在**积分后与 P 的贡献合并**，再一次计价。导数对 D、A 的上端分别为 \(Y=2D+4A+4(v_d(h)+v_a(h)),\ Z=4(D+v_d(h))\)，来自 \(R_uD^2=e^{-4q_d u}D^2+4 e^{-2q_du}v_d(u)D+2v_d(u)^2\)。余积分每单位时间用
\[
 L=2\mathcal B((C-\gamma C)^4)^{1/4}
 (\|D_d^{\rm drift}\|_4\mathcal B(DY^2)^{1/2}+\|D_a^{\rm drift}\|_4\mathcal B(AZ^2)^{1/2}).
\]
各力四范来自[原单模矩](../density_history_filter/moments.json)。记 \(J_b=(1-e^{-bh})/b\)。单段鞅二矩至多
\(m=\mathcal B(J_{2\alpha}P+J_{2\beta}CH)+L\int_0^h se^{-2\beta(h-s)}ds\)，任一时刻的强度上端为 \(l=\mathcal B(P+CH)+Lh\)。

## 3　把早帧 c 功率传回同刻

端点的二范上端记 p。用 \((\Re fg)^2=(CP+\Re(fg)^2)/2\)。相位项与功率项在比较律下正交，旋转平均的相位项方差为 \(\gamma(CP)^2/24\)，此处指 \(\gamma[(CP)^2]/24\)。因为有向 c 决定旋转后的 a 和 d，24 个不同有向 c 中仅相反者配对。第一漂移的二范至多 \(r_1=J_\alpha\mathcal B(P^2)^{1/4}\|F\|_4\)。

第二项需要 \(E C_0|G_s|^2\)。平稳倒放将 C 单独反向传播，逆生成元满足
\((L^-+2\alpha) C=2+2\Re\overline{X_c}(F_0-2T_c)\)，\(F_0=D_c^{\rm drift}-2U_c\)，\(T=v-U\)。因此
\[
 E C_0|G_s|^2\le v+(1-e^{-2\alpha s})((u+D_*)/\alpha-v)_+ ,
\]
其中 \(u\ge\mu|G|^2,\ v\ge\mu C|G|^2\)，\(D_*\) 上包 \(|\mu \overline{X_c}(F_0-2T_c)P_y|G|^2|\)。逆生成元分部可先作有界截断，以下 Hölder 界同时保证所有乘积可积。取
\[
 r_2^2=J_\beta\int_0^h e^{-\beta(h-s)}
 [v+(1-e^{-2\alpha s})((u+D_*)/\alpha-v)_+]ds.
\]
这上包漂移积分的二矩，也保留加权 Cauchy 所需的时间平方积分。

[scalar.py](scalar.py) 对 G 和 \(X_cG\) 分别用[定向四顶点](../density_phase_reverse/PROOF.md)，后者的总动量为 0，计入全收缩。对 G 的八阶矩用[实部 Fock 矩阵](../density_phase_force/PROOF.md)。设 \(u_4\ge\mu|G|^4\)，可取 \(\gamma|G|^4+\sigma(\gamma|G|^8-(\gamma|G|^4)^2)^{1/2}\)，程序以两矩各自的上端代入。本式在所用第四矩区间单调，因为上端 \(s_4^2(1+\sigma^2)\le s_8\)。同理其余二范用精确二矩与上包四矩。

对 F₀ 项，取偶数 k，令 \(1/r=3/4-1/k\)。Hölder 给费用
\(\mathcal B(C^{k/2})^{1/k}\|F_0\|_4 u^{2/r-1}u_4^{1-1/r}\)。
对 T 项，令 \(1/r=1/2-1/k\)。费用为 \(2\mathcal B(C^{k/2})^{1/k}(\tau^2/24)^{1/2}\|G\|_{2r,\mu}^2\)，其中 \(\tau^2=.006197239411333028\) 用[原余速球](../density_prefix/tail.json)。用
\[
 \|G\|_{2r,\mu}^2\le(1+\sigma^2)^{1/(2r)}\|G\|_{4r,\gamma}^2,
 \qquad \|G\|_{4r,\gamma}\le
 \left\|\sum_n ((4r-1)/7)^{n/2}G_n\right\|_{8,\gamma}.
\]
后式由标准高斯 OU 超收缩，\(G_n\) 是第 n 阶 Wick 项。只需重算升权八阶矩。两项独立确定性比较，分别在 k=14、20 得较小价。[回执](input.json) 给 \(D_*<.054792,\ r_2<.000112425\)。

在第 j 个选中段内，从 0 开始编号，其余鞅未来增量对当前漂移值正交。交叉价故可仅用当前前缀。其截至 s 的均方至多 \(jm+\min(m,ls)\)。对指数加权时间积分再做 Cauchy，于是每段只付
\[
 p\sqrt{jm}+\sum_{i=1,2}r_i\sqrt{jm+
 \min(m,l(h-J_{b_i})/(b_iJ_{b_i}))},\qquad (b_1,b_2)=(\alpha,\beta).
\]
把上式求和乘 \(2/N^2\)，加 \(m/N+(p+r_1+r_2)^2\) 得无噪二矩上端。

## 4　条件噪声正交

三支独立圆噪声的复方差上端按 a,c,d 依次为 .000747662、.000223659、.000438392。给定真电影，f、g 的噪声均中心化且伪方差为零，独立于另一支噪声。记实际方差 \(s_c,V\)，其中
\(V=(A+s_a)(D^2+4s_dD+2s_d^2)-AD^2\)。令 \(\delta u_n=1_{n-1\in I}u_{n-1}-1_{n\in I}u_{n+1}\)。则条件实方差乘 \(2N^2\) 恰为
\[
 \sum_{n=0}^4(s_c|\delta g_n|^2+V_n|\delta f_n|^2)
 +s_c\sum_{n\in I}(V_n+V_{n+1}).
\]
各项非负，故随后可换成噪声方差上端。孤立边用同刻混合平方界。共享中点用 \(t=2h\)，
\(\|\Delta g\|_2^2\le 2(1-e^{-\beta t})(\mu P+\sqrt{\mu P}\|G\|_2/\beta)\)，来自平稳协方差及变常数公式。对 \(\|\Delta f\|_4\) 将初态与独立 OU 噪声先按圆高斯四矩计算，再加 \((1-e^{-\alpha t})\|F\|_4/\alpha\)。于是 \(E V_n|\Delta f|^2\le\|V\|_2\|\Delta f\|_4^2\)。

## 5　复算

[最终结果](checked.json)另列内侧和外侧两段各自平均。指数用相邻 Taylor 项包围。[verify.py](verify.py) 核对原冻结噪声校准、双轨道矩、指数积分和三种连接的条件噪声全部单项式。[trial.py](trial.py) 仅作未使用两处半群传播时的上端对照。没有新增物理轨迹。

~~~powershell
python -B -X utf8 goal03_dynamic/density_phase_variance/scalar.py
python -B -X utf8 goal03_dynamic/density_phase_variance/main.py
python -B -X utf8 goal03_dynamic/density_phase_variance/verify.py
python -B -X utf8 goal03_dynamic/density_phase_variance/trial.py
~~~
