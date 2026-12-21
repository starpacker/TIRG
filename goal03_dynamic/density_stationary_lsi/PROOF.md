# 连续稳态的比较势与隐藏条件熵

**固定可见三角后三维场的比较势仍有负曲率。给低阶势增加一个径向稳定项，可把真实稳态与修正比较律之间的 KL 以及可见场平均后的条件隐藏 KL 都限制到 .000247240 nat 以内。** 这里用原截球 \(|i|\le3\) 上的连续稳态 \(\mu\)，不处理 MH 启动或离散步长。第 3 至 5 节的 \(\widetilde\nu\) 只修正大幅场，第 6 节的 \(\nu_3\) 还加入二阶 Hodge 分解的低阶梯度，两种参考律的代价不能互换。

## 1　由电流复原物理坐标下的势

沿 [原二形式](../hodge_force/PROOF.md) 令 \(K_i=9|i|^2\)，\(m=2.974,\ q_i=K_i+m,\ b=.824,\ y=X-be_0\)，\(\gamma=N(be_0,Q^{-1})\)。实内积取归一空间积分，复 Fourier 形式包括所有正负波矢。令 \(a+i+j=0,\ S=K_a+K_i+K_j\)，定义对称核

\[
 g_{aij}=.01\frac{m S+324|i\times j|^2}{S+3m},\qquad J_i=g_{0,i,-i}.
\]

这是主动二次漂移扣去 \(U=\delta_\gamma H\) 后的有序对称核。直接计算 \(.01(K_i+K_j-K_a)-[(K_i-K_a)q_i+(K_j-K_a)q_j]/[50(S+3m)]\) 即得。记其三线性形式为 \(g(X,h,h)=\sum g_{aij} X_a h_i h_j\)，\(G(X,X)\) 为相应向量。设

\[
 \alpha=\sum_i\frac{.02 K_i-J_i}{q_i}=2.19140573579\ldots .
\]

主动漂移本身无零模输入。U 的二次齐次部分使用 \(y\) 且 Wick 缩并仅产生频率零，故
\[
 B-U=-(I+K)X-\Pi X^3/6+G(X,X)-2bJX+\alpha e_0.
\]
明确地，对零模收缩 \(U_0=\sum_i(.02K_i-J_i)(|y_i|^2-1/q_i)\)，\(J_0=0\)。于是
\[
 V(X)=\frac12\langle X,(I+K)X\rangle+\frac{\int X^4}{24}
  -\frac{g(X,X,X)}3+b\sum_iJ_i|X_i|^2-\alpha X_0,
 \qquad \Psi=\tfrac12\langle y,Qy\rangle-V .
\]
有 \(\nabla\Psi=C=D-U\)，\(\nu\propto e^\Psi\gamma\)。由于有限维且四次势大于等于 \(\|X\|^4/24\)，归一常数有限。对 \(v=B-\nabla\log\mu\) 有 \(\nabla\log(\mu/\nu)=-(v-U)=-T_r\)。

## 2　两个相机都不读取的负曲率方向

Hessian 的二次式为
\[
 V''[h,h]=\sum_i(1+K_i+2bJ_i)|h_i|^2+\tfrac12\|Xh\|^2-2g(X,h,h).
\]
中间的乘积必须保留球外频率。固定 \(h\ne0\) 后按 \(X\) 配方，最坏损失为 \(2\langle G(h,h),(\Pi M_{h^2}\Pi)^{-1}G(h,h)\rangle\)，因为非零有限三角多项式几乎处处非零。由此构造的 [有理反例](strong.py) 取 X 的第三坐标偶、h 的第三坐标奇，二者均为实偶 Fourier 系数。A、B 三腿均可放在第三坐标为零的平面，故 h 不改可见值。逐项复算基底 23.20067239、四次项 33.05608559、减项 66.10759702，除以 \(\|h\|^2=.9999966914\) 得曲率小于 \(-9.85087\)。这是同时反驳全域强凸和所有可见场上一致的隐场强凸。它发生在 \(\|X\|>3300\) 的极端场，并不否定原律具某个 LSI 常数。

## 3　分离均匀模的稳定化

写 \(h=h_0+w,\ w_0=0\)。用 \(Xh_0=Xh-Xw\) 把交叉项改为 \(-4\langle Xh,Jw\rangle+4\langle Xw,Jw\rangle\)。先把 \(\|Xh\|^2/2-4\langle Xh,Jw\rangle\) 下包成 \(-8\|Jw\|^2\)。余下在非零模上的核为
\[
 E_i=K_i+2bJ_i-8J_i^2,\qquad
 g'_{aij}=g_{aij}-J_i-J_j.
\]
故 \(V''[h,h]\ge\|h\|^2+\langle w,Ew\rangle-2g'(X,w,w)\)。对 \(a=0\)，用对角价 \(c_0=2\max_{i\ne0}J_i/E_i\)。对 \(a\ne0\) 取
\[
 c_\perp^2=\max_{a\ne0}\sum_{i+j=-a,\ i,j\ne0}
       \frac{4(g'_{aij})^2}{E_i E_j}.
\]
逐块 Cauchy 后对 a 再取 Cauchy。因为每对有序腿只落入一个块，
\[
 2|g'(X,w,w)|\le(c_0|X_0|+c_\perp\|X_\perp\|)\langle w,Ew\rangle
 \le \sqrt{40c_0^2+c_\perp^2}\,s\,\langle w,Ew\rangle,
 \quad s^2=X_0^2/40+\|X_\perp\|^2 .
\]
[有理核验](strong.json) 给 \(E_i\in(9,82)\) 及系数小于 .112113，取保守的 \(1/8\)。设
\[
 \varphi(s)=10.25\big[(s-8)_+^3/3+4(s-8)_+^2\big],\quad
 \widetilde\nu\propto e^{\Psi-\varphi}\gamma .
\]
因 \(\varphi'(s)/s=10.25(s-8)_+\) 单调，径向 Hessian 至少是该数乘 \(\mathrm{diag}(1/40,1,\ldots,1)\)。它抵消 \(82(s/8-1)_+\|w\|^2\)。在 \(s=8\) 处一阶连续，沿任意直线积分亦得 \((V+\varphi)''\ge I\)。限制到任意可见值的隐场仿射截面仍有相同常数。

## 4　熵与真实得分

取 \(M(t)=E_\gamma e^{t s^2}\)，\(a_0=1/40,\ a_{i\ne0}=1\)。在 \(t=5\) 各分母为正，
\[
 \log M(t)=\frac{t b^2/40}{1-t/(20m)}
 -\frac12\sum_i\log(1-2ta_i/q_i)<19.827.
\]
由 [密度二矩](../density_mark_center/mass_checked.json) 的 \(Z=1.1807880010842570\ge E_\gamma(d\mu/d\gamma)^2\)，\(|\nabla\varphi|\le10.25s^2 1_{s>8}\) 及 \(s^8 e^{-5s^2}\) 在尾区递减，
\[
 \|\nabla\varphi\|_{2,\mu}\le10.25\cdot64\, [ZM(5)e^{-320}]^{1/4}<1.754\,10^{-30}.
\]
取 [二阶 Hodge 分解](../density_hodge_second/PROOF.md) 的 \(P\) 及 [同阶余量](../density_hodge_product/REPORT.md) \(A=T_r+P\)。用真实二范上端 .057678464732483372770 与 .015918660718898639245，得到
\[
 I(\mu\Vert\widetilde\nu)=\|-T_r+\nabla\varphi\|_{2,\mu}^2
 \le .005416536874706461926 .
\]

对曲率下端 \(\lambda>0\) 的单位扩散，Bakry–Émery 给 \(D\le I/(2\lambda)\)。在此可由密度比沿可逆热流的熵导数 \(-I\) 与 Fisher 导数 \(-2E[\|\nabla^2\log f\|_F^2+\nabla\log f\cdot\nabla^2 V\,\nabla\log f]\) 积分得到。强凸保证热流趋于不变律，先在正有界光滑密度比上证明再截断逼近。分段 \(C^1\) 势可对扣掉 \(\lambda\|X\|^2/2\) 后的凸函数光滑卷积，在紧支试探上的 LSI 取极限。由 \(\lambda=1\)，
\[
 D(\mu\Vert\widetilde\nu)\le .002708268437353230963 .
\]
固定可见 \(Y\) 后的 \(E_{\mu_Y}D(\mu_{H|Y}\Vert\widetilde\nu_{H|Y})\) 也有同一上界，既可由链式分解，也可仅用隐藏分量的条件 Fisher。后者的梯度忽略条件归一因子。上式不声称直接给任何电影的方向 KL。

## 5　可替换半径和保留频率

用 \(\varphi_R(s)=10.25[(s-R)_+^3/3+(R/2)(s-R)_+^2]\) 代替上节取 \(R=8\) 的版本。对 \(0<R\le8\)，第 3 节给出
\[
  (V+\varphi_R)''\ge I+(1-.112113R)K.
\]
确切地，\(E_i\ge K_i\)，稳定项覆盖 \(.112113(s-R)_+E_i\)。设 \(t=5.75,\ u=s-R>0\)。由 \((R+u)^4\le R^4e^{4u/R}\)，分别取 \(u^4e^{-2tRu}\) 和 \(e^{4u/R-tu^2}\) 的最大值可得
\[
 \|\nabla\varphi_R\|_{2,\mu}
 \le \frac{20.5}{t}\exp\!\left[
 -1+\frac1{tR^2}+\frac{\log[ZM(t)]-tR^2}{4}\right].
\]
在 [radius.py](radius.py) 同时核验多个 R。尤其 \(R=5\) 时可取 \(I+.439435K\)，额外得分二范至多 \(2.764\,10^{-13}\)。不同半径对应不同的比较律。

## 6　二阶分解的低阶势和带权误差

直接加五阶势有奇次最高项，未保证可积。取 [Hodge 梯度 P](../density_hodge_second/PROOF.md) 中场次数 0 至 2 的**全部 Wick 核**，其原函数为
\[
 R_3(X)=\sum_{n=1}^3\frac1n\sum_{\substack{|W|=n\\\sum W=0}}p(W):y_W: .
\]
内和为有序全词，无额外阶乘。这里 \(p(W)\) 由原 [slots](../density_hodge_second/forms.py) 给出。选择新的比较律和度量
\[
 \nu_3\propto e^{\Psi+R_3-\varphi_{3.5}}\gamma,\qquad
 L=.996 I+.610K .
\]

在 \(X\) 的普通幂下写 \(r(W)=p(W)/|W|\)。\(R_3\) 的二次系数为
\(t_i=r(i,-i)-3b\,r(i,-i,0)\)，三次系数为 \(r(a,i,j)\)。Wick 缩并项阶数至多一，不改二阶导数。记 \(g^*=g+3r\) 为三次核，\(J_i^*=g^*_{0,i,-i}\)，\(M_i=J_i^*-J_0^*/2\)。现在 \(J_0^*\) 可以不为零。用
\[
 2g^*(X,h,h)=4\langle Xh,Mh\rangle+
 2\sum_{a+i+j=0}(g^*_{aij}-M_i-M_j)X_a h_i h_j .
\]
余项中任一 h 腿动量为零时核恰为零。第一项以原四次 Hessian 配方，剩余对角
\[
 1+K_i+2bJ_i-2t_i-8M_i^2\ge .996+K_i .
\]
对余项用第 3 节动量块，以 \(K_i\) 替换 \(E_i\)，核换为 \(g^*_{aij}-M_i-M_j\)，零场模用绝对值最大的对角比例，所得共同系数小于 .11134。因 \(.11134\cdot81\le10.25\) 且 \(1-.11134\cdot3.5>.610\)，得到
\[
 (V-R_3+\varphi_{3.5})''\ge L .
\]

沿正交坐标作 \(X\mapsto L^{1/2}X\)，对 \(\nu_3\) 和固定可见值的仿射截面使用曲率一的 LSI。令 \(Y=L^{-1/2}(P-\nabla R_3)\)，仅含三、四阶 Wick 场。真实相对得分为 \(-A+P-\nabla R_3+\nabla\varphi_{3.5}\)。故
\[
 2D(\mu\Vert\nu_3)\le
 \big[\|Y\|_{2,\mu}+(\|A\|_{2,\mu}+\|\nabla\varphi_{3.5}\|_{2,\mu})/\sqrt{.996}\big]^2 .
\]

[cubic.py](cubic.py) 按 [原四顶点算法](../density_hodge_second/PROOF.md) 的星形核计数。对固定无序全词 W 和微分槽 z，删去 z 得长 d 的 h，重复 z 只枚举一次。将高斯二阶有序核能量的份额
\[
 \frac{|\mathrm{orb}(W)|\,d!\,p(W)^2}{
 ( .996+.610K_z )\,\operatorname{mult}(h)\prod_{k\in h}q_k}
\]
按 \(10^{-38}\) 向上取整，按任意 l 个输入腿的总动量和轨道平均，存 [bins.json](bins.json)。\(\operatorname{mult}\) 为各重数的阶乘之积。未加权版本对每个 d 乘 \(d!\) 后与原能量按有理数逐项核对。对四顶点在各动量块上套用 Cauchy，按跨组边数累加。零跨边给 \(\gamma|Y|^2\) 的平方，正跨边求和上包 \({\rm Var}_\gamma |Y|^2\)。由 \(\mu|Y|^2\le\gamma|Y|^2+.4251917227372341\sqrt{{\rm Var}_\gamma |Y|^2}\) 转到真实稳态。全场和平均条件熵的上端见 [cubic.json](cubic.json)，不把三、四阶余速置零。

[回执](cubic.json) 给带权余项二范至多 .0062608805922，稳定项未加权得分二范至多 .00002537333661。取 \(\|A\|_{2,\mu}\le .015918660718898639245\)，得到
\[
 E_{\mu_Y}D(\mu_{H|Y}\Vert(\nu_3)_{H|Y})
 \le D(\mu\Vert\nu_3)\le .000247239831897283235 .
\]

## 7　复算

从仓库根运行以下命令。默认比对既有回执。最后一行从 11592 个全词代表按有理数重建所有输入，首轮三阶势包括 65 个代表。常规复算可略去最后一行。

    python -B -X utf8 goal03_dynamic/density_stationary_lsi/strong.py
    python -B -X utf8 goal03_dynamic/density_stationary_lsi/radius.py
    python -B -X utf8 goal03_dynamic/density_stationary_lsi/cubic.py
    python -B -X utf8 goal03_dynamic/density_stationary_lsi/cubic.py --full

本节只用旧密度与 Hodge 条件和确定性代数，未增加样本、轨迹或确认集访问。没有把任一比较律当作原稳态。
