# 以条件二矩矩阵和记录互信息压低历史费用

在真实三维连续稳态，给定记录后，漂移在各方向上的不确定度不能同时集中到同一方向。保留这个限制，原两相机的五帧 KL 上端分别为 .000991194 和 .001081543 nat。这里用完整无噪可见路径上包有限帧的观测。相较[先前创新界](../density_hist_cov/PROOF.md)，A、B 的历史上包分别减小约 2.35%、2.25%。没有新增抽样、初态、时间离散误差或临界指数结论。

## 1　哪个端点需要哪一个互信息

记 H 为长度不超过 \(T=.016\) 的可见记录，X 为一端的全场，\(Y=OX\) 为该端的可见场。记 \(\gamma\) 为既有比较高斯，\(\rho=d\mu/d\gamma\)，\(\sigma=.4251917227372341\ge\|\rho-1\|_2\)。A 代表[可见一次控制](../density_history_center/PROOF.md)后的三对复模向量 \(A_+\) 或 \(A_-\)，按六个实分量理解。反向的真实代表还要扣除 \(2OT_r\)。端点的 ± 表示 H 在该物理方向里是该端点的过去。故 \(I=I(X;H\mid Y)\) 对正向使用反向漂移费用，对反向使用正向漂移费用。由[滤波恒等式 (2)](../density_history_filter/PROOF.md)，
\[
 I_+\le T(\|A_-\|_{2,\mu}+2B)^2/4,\qquad
 I_-\le T\|A_+\|_{2,\mu}^2/4,\qquad B^2=\tau^2/3 .
\]
这是将两级条件期望之差按二范收缩，已知可见函数消去。余速二范沿用原壳对称上端。取 \(x=|A|^2\)，有 \(\mu x\le\gamma x+\sigma\sqrt{\gamma x^2-(\gamma x)^2}\)。对任意中间时长都可代入 T。该约定同时适用于创新公式中初态预测目标和运动中的可见漂移。例如反向观测下前者为初态 \(A_+\)，将观测时间倒放后它是正向历史的末态。后者为当前反向漂移，记录是反向的过去。

## 2　用独立可见记录比较条件二矩

记 \(A_k\) 为投影到半径 \(k\ge8\) 的球，可选不截帽。令
\[
 V=A_k A_k^\top,\quad M=E[V\mid H],\quad
 e=14.827 k^2|A-A_k|^2 .
\]
不截帽时 e 取零。沿用原截帽不等式 \(\|V\|_{\rm HS}^2+e\le x^2\)。以下矩阵均用实 HS 内积。对任意有界历史矩阵 \(d(H)\)，
\[
 2d:V-\|d\|^2+e\le x^2-\|V-d\|^2.
\]
左边期望取上确界为 \(E\|M\|^2+\mu e\)，由有界截断逼近 M。给定 X，对真实 \(P_{H|X}\) 用 \(P_{H|Y}\) 作熵变分参考，参数 \(\lambda>0\)。右端期望至多
\[
 \lambda I+\mu E_{H|Y}\,[x^2-\ell],\qquad
 \ell=\lambda(1-\exp(-\|V-d\|^2/\lambda)).
\]
此处用 \(\log u\le u-1\) 作用于 \(E_{H|Y}\exp(-\|V-d\|^2/\lambda)\)。现在 H 和 X 给定 Y 后独立，参考路径核仍为真实 \(P_{H|Y}\)。

取 \(b\ge\gamma x^2,\ c\ge\gamma x^4\)，选择正数 \(u\ge (b+\lambda)/2\)。对 \(g=x^2-\ell\)，
\[
 \rho g\le b(\rho-1)+u(\rho-1)^2+g+\frac{(g-b)^2}{4u}.
\]
右边后两项至多
\[
 x^2+\frac{(x^2-b)^2}{4u}-\left(1-\frac{2b+\lambda}{4u}\right)\ell.
\]
由于 \(1-b/(2u)>0\)，取期望即可得到
\[
 E\|M\|^2+\mu e\le
 b+u\sigma^2+\frac{c-b^2}{4u}+\lambda I
 -\left(1-\frac{2b+\lambda}{4u}\right)\gamma E_{H|Y}\ell .\tag{1}
\]
无需在真实律下计算 A 八矩。

## 3　对隐藏场独立复制

令 \(V'\) 来源于在 \(\gamma\) 下给定 Y 的独立隐藏场，\(z=\|V-V'\|^2\)。核 \(\exp(-\|V-d\|^2/\lambda)\) 是 Hilbert 空间单位向量内积。可直接展开 \(\exp(2V:d/\lambda)\) 的张量幂，再各乘 \(\exp(-\|V\|^2/\lambda)\) 和 d 的对应因子。故 \(\ell\) 是平方距离乘 \(\lambda/2\)。给定 Y,H 后估计量 d 固定，平方偏差至少为方差，得到
\[
 \gamma E_{H|Y}\ell\ge\frac{\lambda}{2}E_{\gamma,\gamma'|Y}(1-\exp(-z/\lambda)).
\]
写 \(x_k=|A_k|^2\)，\(w=(x_k+x'_k)^2/2\)。有
\(z\ge w-2(A_k\cdot A'_k)^2\)。函数 \(\lambda(1-\exp(-z/\lambda))\) 递增、1-Lipschitz 且对非负 z 至少为 \(z/(1+z/\lambda)\)。由 Cauchy 与截帽的方向不变性得到
\[
 \lambda E(1-e^{-z/\lambda})\ge
 \frac{2(\gamma x-b/256)^2}{1+(b+\gamma(\pi_\gamma x)^2)/\lambda}
 -2\gamma\|\pi_\gamma(AA^\top)\|^2 .\tag{2}
\]
这里 \(\pi_\gamma=E_\gamma[\cdot\mid Y]\)。确切地，\(E[w/(1+w/\lambda)]\ge (E\sqrt w)^2/(1+Ew/\lambda)\)，\(E\sqrt w=\sqrt2\gamma x_k\)，\(x-x_k\le x^2/(4k^2)\) 且所用 \(\gamma x-b/256>0\)。又 \(Ew\le b+\gamma(\pi_\gamma x)^2\)，\(E(A_k\cdot A'_k)^2\le E(A\cdot A')^2=\gamma\|\pi_\gamma(AA^\top)\|^2\)。

[精确矩](moments.py) 用正负可见波矢的酉表示。两项 Wick 词先匹配互相反号且重数相同的全部隐藏腿，再在可见部分作普通 Wick 乘法。固定两输出后对可见词系数按平方求和，再对两输出求和，即得矩阵平方。取迹时先加共轭输出对的系数，再平方。[独立复核](verify.py) 从真实有序漂移项生成，改用可见普通单项式和独立圆高斯的相位平衡。两套有理数核验一致。b、c 来自[原四顶点上包](../density_history_schmidt/checked.json)，其核为 \(x/2\)，故分别乘 4、16。

## 4　替换原创新价格

用 (1)、(2) 的上端平方根记正向 P、反向 N。程序取 \(u\) 为 \(\sqrt{c-b^2}/(2\sigma)\) 的向上根版本，\(\lambda\) 分取 2.7、4.6。这两个数 P、N 控制条件矩阵，**不**是原漂移无条件四范平方的新上包。

给定任意历史，条件协方差 \(C_{UV}\) 的平方 HS 范不超过两条件二矩矩阵的 HS 范乘积。证明可将中心化 U、V 作为从实向量空间到条件二范空间的两个算子 L、R，则 \(\|L^*R\|^2_{\rm HS}=\langle LL^*,RR^*\rangle_{\rm HS}\)，再用 Cauchy 及中心化前后矩阵的半正定顺序。取期望后再作 Cauchy。对 \(A_k\)，令 \(u_0^4=1-\mu e/P^2\)，则所有历史时长同时有 \((E\|M\|^2)^{1/4}\le u_0\sqrt P\)。对反向多项式 \(A_-\) 用 \(\sqrt N\)，显式 \(\xi\) 项按协方差三角和原四范单付。由此[原创新式 (2)、(3)](../density_hist_cov/PROOF.md)逐项成立，原式中的 u 用 \(u_0\)，剩余二范仍恰为 \(P\sqrt{(1-u_0^4)/14.827}/k\)。粗糙余速、同刻流及共享余速半径均沿用原账。

|相机|P|N|历史费|\(4\mathrm{JS}/T\)|五帧 KL 上端，nat|
|---|---:|---:|---:|---:|---:|
|A|1.441200|1.799149|.02238590|.03680833|.000991194|
|B|1.426036|1.768523|.02194281|.04231843|.001081543|

[计算](hs.py) 与[回执](checked.json) 采用有理数及整数平方根，正向 4 个帽、2048 格及余速 512 格调用原程序。pair_lower、delta_lower 显示下舍，其余输出量显示上舍，后续代入采用舍入显示前的值。正式运算保留根号向上取整后的有理值。

从仓库根执行，默认只读。

~~~powershell
python -B -X utf8 goal03_dynamic/density_hist_hs/moments.py
python -B -X utf8 goal03_dynamic/density_hist_hs/verify.py
python -B -X utf8 goal03_dynamic/density_hist_hs/hs.py
~~~
