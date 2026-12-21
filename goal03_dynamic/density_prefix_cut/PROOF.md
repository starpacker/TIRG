# 通过方向后验阈值控制相机 KL 尾项

在连续稳态的原三维有限盒，显著方向后验的代价可以从全路径单独上包，后验接近先验的部分只按实际投影的 JS 支付。令 \(T=.016\)，\(R=4\mathrm{JS}_{\rm vis}/T\)，vis 为原三对可见模式的连续无噪前缀。对 A 和 B 均有
\[
 D_{\rm cam}\le T\min_{a}\{R/(1-a)+{\tt rates}[a]\}.
\]
[回执](checked.json) 记录了 33 个解析上包。\(a=0\) 时尾部率 .029242 以内，\(a=.015\) 时 .024826 以内，后者同时将 JS 系数提高约 1.52%。这里的 a 是后验平方上的解析划分参数。全程保持冻结曝光、噪声和物理模型。

## 1　单位速后验

沿用[曲率公式与倒放](../density_prefix/PROOF.md)。两律等先验，\(x_t\) 是全场路径给定至 t 的后验符号均值。\(V=|v|^2\) 为真实速度平方，\([x]'_t=(1-x_t^2)^2 V(X_t)/2\)。只须上包 \(E F_a(x_T)\)，其中
\[
 F_a(0)=F'_a(0)=0,\quad L F_a=h_a(x)=\frac{(x^2-a)_+}{1-a},\qquad
 L=\frac{(1-x^2)^2}4\partial_{xx}.
\]
记单位速后验半群为 \(R_s\)。令 \(x=\tanh y\)，\(Q_s\) 为方差 \(s/2\) 的中心高斯卷积。变量替换给
\[
 L=\frac{\partial_{yy}+2\tanh y\,\partial_y}{4},\qquad
 (R_s G)(\tanh y)=\frac{e^{-s/4}}{\cosh y} Q_s[\cosh(\cdot)\,G(\tanh(\cdot))](y).
\]
后式由 \((\partial_{yy}-1)(\cosh y\,u)/(4\cosh y)=Lu\) 得，保持正性和常数。\(F_a\circ\tanh\) 受 \(F_0\circ\tanh\) 控制，增长至多线性，前两阶导数有界，乘 \(\cosh\) 后仍可在高斯核下分部。因此 \(L R_s F_a=R_s h_a\)，包含 \(s\downarrow0\) 的连续极限。

对 \(\ell\ge0\) 应用 Itô 公式到 \(R_{\ell(T-t)} F_a(x_t)\)。漂移为 \((V(X_t)-\ell)R_{\ell(T-t)} h_a(x_t)\)。先对空间半径、对数后验比及累积能量截止，后以非负性与 Fatou 去截止。写 \(b(X)\) 为给定当前 \(X_t=X\) 的 \(R_{\ell(T-t)}h_a(x_t)\) 条件均值再按 t 均匀平均。则
\[
 T^{-1} E F_a(x_T)\le T^{-1}R_{\ell T}F_a(0)+\mu (V-\ell)_+ b.
\]
因 \(0\le h_a\le x^2\le1\)，\(Lx^2\le1/2\)，[原倒放半群](../density_prefix/PROOF.md) P 保持 \(\mu\) 且自伴，所以
\[
 0\le b\le\min(1,c(PV+\ell)),\qquad c=T/4.
\]

## 2　自由截点与同刻代价

设 \(M\ge0\)，\(g(V)=\min((V-\ell)_+,M)\)。由 g 单调和 P 自伴，
\(\mu g(V)PV\le\mu g(V)V\)。将超出 M 的部分直接按 \(b\le1\) 计，得
\[
 \mu(V-\ell)_+ b\le\mu\phi(V),\qquad
 \phi(z)=(z-\ell-M)_++c(z+\ell)g(z).
\]
取 \(e=1+cM\ge2c(M+\ell)\)。\(\phi\) 是零、全部中段切线 \(2cu z-c(u^2+\ell^2)\)（\(0\le u\le M+\ell\)）及末段直线 \(ez-M-(1-cM)\ell\) 的最大值。三个阈区依次由 \(z=\ell,\ell+M\) 分开。允许 M 自由选择是相对 \(M=1/c,\ell=0\) 的一项独立改进。

令 \(\lambda>e,\ d>0,\ Z=|U|^2,\ m=\gamma Z,\ v=U+T_{\rm rem}\)，\(A(s)=\lambda s/(\lambda-s)\)。对每条斜率 s、截距 \(-h\) 的直线，先后在 \(T_{\rm rem}\) 和 Z 上配平方，
\[
 sV-h\le\lambda |T_{\rm rem}|^2+d(Z-m)^2+
 A(s)m+A(s)^2/(4d)-h .
\]
[程序](rates.py) 统一验证最后三项不超过 C。对末段直接有理计算，对中段乘 \((\lambda-2cu)^2\) 后在 2048 个子区间以四阶 Bernstein 系数作有理验证。取 [tau2 和 delta](../density_prefix/tail.json) 分别为 \(\mu|T_{\rm rem}|^2,\mu(Z-m)^2\) 的上端，静态率为 \(\lambda\,{\tt tau2}+d\,{\tt delta}+C\)。全部数值保持原密度上包与静态正交证书的条件，未使用真实速度四阶矩。

## 3　单位速热核的有理上包

由第一节的半群表示与 \(h_a\) 为偶函数，
\[
 T^{-1}R_{\ell T}F_a(0)=
 \ell\int_0^1 E\, h_a(\tanh Y_t)\,dt,\qquad
 Y_t\sim\tfrac12N(mt,mt)+\tfrac12N(-mt,mt),
\]
本节局部记 \(m=\ell T/2<1\)。对 \(|y|\ge\operatorname{atanh}\sqrt a\)，\(\tanh^2 y\) 相对于 \(y^2\) 的导数至多 \(1-a\)，所以 \(h_a(\tanh y)\le(y^2-a)_+\)。\(Y_t\) 相对 \(N(0,mt)\) 的密度为 \(e^{-mt/2}\cosh y\le e^{y^2/2}\)。令 \(w=m/(1-m)\)，由正部随正态尺度增加得到热核率至多
\[
 \frac{\ell}{\sqrt{1-m}}\int_0^1 E(twZ_0^2-a)_+\,dt ,
 \qquad Z_0\sim N(0,1).
\]
\(\ell=0\) 时热核率为零。其余情形令 \(b=a/w\)，先积 t，后在 \(Z_0\) 上分部，积分为
\[
 w\, E\frac{(Z_0^2-b)_+^2}{2Z_0^2}=
 w\left[(1-2b-b^2)\Phi(-\sqrt b)+(1+b)\sqrt b\,\varphi(\sqrt b)\right].
\]
\(\Phi,\varphi\) 分别为标准正态累积分布和密度。用 \(\pi=4(\arctan(1/2)+\arctan(1/3))\) 的交错展开界定 \(\varphi(0)\)。对 \(\exp(-bu^2/2)\) 在 \(0\le u\le1\) 使用 39、40 次 Taylor 下上包和其积分，乘子 \(1-2b-b^2\) 改号时交换所取一侧。所有有理根式按整数平方根向外舍入。

## 4　核对

从仓库根运行以下命令。[复核](audit.py) 改用终端 logit 的密度，直接算 \(F_a\) 的切线余项，在全部正阈值下的数值均低于上述热核上包。浮点复核仅为诊断，正式上端不依赖该积分。

~~~powershell
python -B -X utf8 goal03_dynamic/density_prefix_cut/rates.py
python -B -X utf8 goal03_dynamic/density_prefix_cut/audit.py
~~~
