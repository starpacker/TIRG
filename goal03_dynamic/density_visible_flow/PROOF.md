# 仅由当前相机坐标可见的平稳流速

原三维连续稳态中，即使无噪声读出当前三个复模，能由这一帧条件均值解释的电流均方在 A 中至多 **.036845**，在 B 中至多 **.051824**。两项均用同一原主动律。这里的代价是速率，不能单独作为过去观测也可用时的整段 KL 上端。

## 1　条件均值的正部对偶

固定观测投影 O，记当前无噪声读数为 y。比较高斯 \(\gamma\) 下隐藏坐标独立于 y。记 \(r=d\mu/d\gamma\)，\(\sigma^2\ge\gamma(r-1)^2\)。对任何平方可积实向量 F，
\[
 \mu|\mathrm E_\mu(F\mid y)|^2
 =\sup_g \gamma r(2g(y)\cdot F-|g(y)|^2).
\]
只需有界 g，截断条件均值即可逼近。对 \(\lambda>0\)，逐点最大化 \(rb-\lambda(r-1)^2/2\) 时用 \(r\ge0\)，得
\[
 \mu|\mathrm E_\mu(F\mid y)|^2\le
 \tfrac\lambda2\sigma^2+
 \tfrac1{2\lambda}\gamma_y\sup_g
 \left\{\gamma_H(\lambda+2g\cdot F-|g|^2)_+^2-\lambda^2\right\}. \tag{1}
\]
H 是隐藏坐标。此式不需要可见密度的正下界。保持截断正部很重要，若直接平方，右边对 g 无上限。

以下 F 条件中心化。任取可测单位方向，Z 为 F 的实投影，设
\(Z=h^\top A h-\mathrm{tr}(A)+a^\top h\)，h 为隐藏标准实高斯。设 \(\|A\|_{\rm op}\le s,\ \gamma_H Z^2\le v+d(y)\)，v 正，d 非负。取 \(\lambda=4v\)，\(t=|g|\)。若 \(0\le t\le2\sqrt v\)，去掉正部得
\[
 \gamma_H(4v+2t Z-t^2)_+^2\le 16v^2+t^2(t^2-4v+4d)\le16v^2+16vd.
\]
若 \(t\ge2\sqrt v\)，则
\[
 4v+2t Z-t^2\le(Z+\sqrt v)^2
\]
因为两边差的最小值为 \(2t\sqrt v-4v\)。记 \(w=\gamma_H Z^2=2\,\mathrm{tr}(A^2)+|a|^2\)。由实高斯配对
\[
 |\gamma_H Z^3|=|8\,\mathrm{tr}(A^3)+6a^\top Aa|\le6s w,\qquad
 \gamma_H Z^4=3w^2+48\,\mathrm{tr}(A^4)+48a^\top A^2a\le3w^2+48s^2w .
\]
因此 \(\gamma_H(Z+\sqrt v)^4\le(10+C)v^2+(12+C)vd+3d^2\)，
\(C=24s/\sqrt v+48s^2/v\)。只要 \(10+C\le16\)，(1) 给出
\[
 \boxed{\mu|\mathrm E_\mu(F\mid y)|^2
 \le 2v\sigma^2+\tfrac18\left[\max(16,12+C)\gamma_y d+
 3\gamma_y d^2/v\right].} \tag{2}
\]

## 2　实际主动二次流

沿用[真实 Hodge 分解](../hodge_force/PROOF.md) \(V_{\rm cur}=U+T\)。用[原两组 Fourier 波矢](../../goal03r4_next/gate_review/source/SOURCE.md)，各有三对有向模式。投影平方范同时数正负波矢，即原六实维欧氏范。记 \(z_p=\sqrt{q_p}(X_p-.824\,1_{p=0})\)。则
\[
 U_k=\sum_{p+j=k} c_{kpj} z_pz_j,\qquad
 c_{kpj}=\frac{(K_p-K_k)q_p+(K_j-K_k)q_j}
 {50(q_k+q_p+q_j)\sqrt{q_pq_j}} .
\]
有序求和，k 非零。按两个输入中可见槽个数将 OU（这里 O 表示投影）分成隐藏二次、隐显交叉及完全可见三项，前两项之和记 F。最后一项记 J。

* 隐藏二次在 \(\gamma_H\) 下动量分块。实方向投影方差至多 \(e=\max_{k\in O}2\sum_{p,j\in H}c_{kpj}^2\)。方向系数的平方和为一，固定 p 后每个输出 k 唯一确定 j，由 Cauchy 行绝对和至多 \(s=(\max_p\sum_{k,j\in H\ {\rm input}}c_{kpj}^2)^{1/2}\)，此和中 k 遍历可见输出、j 隐藏、p 隐藏。矩阵对称，列和同界。酉 Fourier 变换保持谱范。
* 交叉项的矩阵为 \(L_{kj}=2 c_{kpj}z_p\)，\(p=k-j\in O,\ j\in H\)。令 \(R=\sum_{p\in O_+}|z_p|^2\)，仅数三个独立复模。对每个隐藏列 j，用 \(|\sum_k u_k L_{kj}|^2\le n_j\sum_k|u_k|^2|L_{kj}|^2\)，\(n_j\) 为该列的非零位置数上端。对 j 求和后，在每行合并同一复模的两个符号，取最大系数 c；另与总迹对应的 c 取小。于是 \(\|L\|^2\le cR\)。隐藏一次与二次条件正交。
* 取 \(v=e+cb,\ d=c(R-b)_+\)。比较高斯下 R 的密度为 \(x^2e^{-x}/2\)，从而
\[
 \gamma_y d=ce^{-b}(3+2b+b^2/2),\qquad
 \gamma_y d^2=c^2e^{-b}(12+6b+b^2).
\]
两个相机均选 \(b=4.5\)，逐个检查 (2) 前提。指数上端用正 Taylor 部分和的倒数。

## 3　加回显式三角与梯度

A 无可见三角，J 恒零。B 的 \(|J|^2\) 是三个不同的 \(|z_i|^2|z_j|^2\) 的非负组合，均值 m 与方差 w 可用阶乘精确求出。直接三角可用 \(\mu|J|^2\le m+\sigma\sqrt w\)。保留交叉则有
\[
 \mu(|J|^2+2J\cdot F)\le m+\sigma\sqrt{w+4(e+5c)m}.
\]
这是因为两项在比较律下零协方差，且 \(\gamma_y R|J|^2=5m\)。后者用独立复指数矩直接展开。两种方法取小。最后 \(\mu|OT|^2\le\mu|T|^2/3\)，由真实稳态立方对称性和每壳取两实腿、壳维为 6、12、24 得到。用[显式余速球](../density_multiplier_t/PROOF.md)有 \(\mu|T|^2\le.006198\)。对条件投影用二范三角。

|量|A|B|
|---|---:|---:|
|隐藏方差 e|.033318|.035010|
|交叉常数 c|.004402|.001439|
|F 投影平方上端|.021462|.015729|
|U 投影平方上端|.021462|.033196|
|真实可见速度平方上端|.036845|.051824|

## 4　复核与限制

[visible.py](visible.py) 用有理平方、整数开根向上及 [原密度二范](../density_mark_center/mass_checked.json)。[verify.py](verify.py) 改用无序对，直接由实际二次核减去高斯 Poisson 梯度逐项核验，同时检查交叉计数、完全可见四次项的平方及 Gamma 尾多项式。独立读出和结果见 [prices.json](prices.json)。

~~~powershell
python -B -X utf8 goal03_dynamic/density_visible_flow/visible.py
python -B -X utf8 goal03_dynamic/density_visible_flow/verify.py
~~~

没有使用额外风险事件。结论限于真实连续稳态和当前无噪投影，另需整段历史与 KL 尾，不能直接作为相机 KL 或临界指数。无初态与微步桥接。
