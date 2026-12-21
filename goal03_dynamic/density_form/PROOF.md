# 稳态相对密度的单势能障碍和一次 Poisson 修正

在原三维连续盒中，\(r=d\mu/d\gamma\) 确属 \(L^2(\gamma)\)。
只用全局单势能界、稳态平方恒等式和原始 Poincaré 常数，无法给
\(\sigma=\|r-1\|_{2,\gamma}\) 任何有限数值上界。扣除显式有限阶响应后，
若对剩余方向能证下文的 .74 形式界，则 \(\sigma^2<2.855411\)。
该前提**未证**。这项障碍不适用于另有低频投影控制的方案。
以下均为对同一连续稳态的确定性计算，不用预热轨迹、离散时间积分或抽样。

## 1. 尾性和分部

沿用[物理漂移](../burn/BERNSTEIN.md) \(B\)，场空间为 123 维实欧氏空间，
\(\mathcal L=\Delta+B\cdot\nabla\)。令 \(s=\|X\|^2\)。
[同步偏差式 (3)](../burn/BERNSTEIN.md) 在另一端为零的点态不等式给出
\(X\cdot B(X)\le-s-s^2/24\)。于是 \(W=\exp(a s^2)\) 满足
\[
 W^{-1}\mathcal L W\le4a(123+2)s-4as^2+(16a^2-a/6)s^3.
\]
取任意 \(0<a<1/96\)，右侧在大球外小于 \(-1\)。
对 \(W\) 作递增凹截断（低于 n 为恒等，高于 \(2n\) 为常数），
用稳态及链式法则，再令 \(n\to\infty\) 得 \(\mu W<\infty\)。

均匀椭圆性与光滑多项式系数给平滑非负密度 \(p=d\mu/dX\)。
其方程为 \(\Delta p-B\cdot\nabla p-(\operatorname{div}B)p=0\)。
以 \(\rho=(1+\|x\|)^{-3}\) 将 \(B(x,\rho)\) 缩到单位球后，
一阶和零阶系数分别为 \(-\rho B\) 与 \(-\rho^2\operatorname{div}B\)，
连同一阶导数一致有界。椭圆方程的局部非负解平均值上界和内部梯度估计给
\(p(x)+\rho|\nabla p(x)|\le C\rho^{-123}\mu(B(x,\rho))\)。
任意 \(0<a'<a\) 下该上端不超过 \(C'\exp(-a'\|x\|^4)\)。
所以 \(r,\nabla r\) 乘任意多项式后仍在 \(L^2(\gamma)\)。
下文的稳态弱测试可先截到大球，再用此尾界去截断。

记 \(Y=X-b e_0,\ b=.824,\ K_i=9|i|^2,\ m=2.974,\ q_i=K_i+m,\ Q=K+mI\)，
\(\gamma=N(be_0,Q^{-1})\)。置
\[
 A=-\Delta+QY\cdot\nabla,\quad D=B+QY,\quad
 V=\delta_\gamma D/2,\quad
 \mathcal E(f)=\gamma|\nabla f|^2 .
\]
负散度 \(\delta_\gamma\) 为梯度的高斯伴随。稳态给
\(Ar=\delta_\gamma(Dr),\ \mathcal E(r)=\gamma Vr^2\)，且 \(\gamma V=0\)。
在实场复 Fourier 基中，\(E_\gamma Y_iY_j=1_{i=-j}/q_i\)，
所有有序输入均在 \(|i|\le3\) 球内。每个标量 Wick 词满足 \(\sum i=0\)，
其特征值为 \(L=\sum q_i\)。按 [p_wick 原漂移核](../p_wick/PROOF.md)
在负散度上增加一条腿，对全部位置平均后 \(V_n\) 的系数为
\[
 v_1=me_0^{\rm force}/2,\quad v_2=e_1 L/4,\quad
 v_3=\tfrac16\sum_i q_i[(\sum_j K_j-2K_i)/100-b/2],\quad
 v_4=-L/48 .
\]
此处 \(e_1=m-1-(b^2+\sum 1/q_i)/2\)，
\(e_0^{\rm force}=\sum K_i/(50q_i)-b(1+\sum 1/(2q_i))-b^3/6\)。

## 2. 全局单势能上界的必要代价

考虑所有非负 \(f\) 均适用的
\[
 \gamma Vf^2\le\eta\mathcal E(f)+C\gamma f^2,\qquad \eta<1 . \tag{1}
\]
取 \(u=A^{-1}(V_3+V_4)\)，
\(E=\mathcal E(u)=\gamma Vu,\ N=\gamma u^2,\ Z=\gamma Vu^2\)。
对 \(t=2E/(E-Z),\ f=|1+tu|\) 有
\[
 \gamma Vf^2=2tE+t^2Z=t^2 E=\mathcal E(f),\qquad
 \gamma f^2=1+t^2N.
\]
绝对值不改 Dirichlet 能量，亦可由平滑正逼近得到。若限制 \(\gamma f=1\)，
只需同除其均值。该函数有平移及立方群不变性。
[精确回执](checked.json) 得
\[
 E=1.06789293889\ldots,\quad N=.0119986066415\ldots,\quad
 Z=-.17987747979\ldots,\qquad
 I=\frac C{1-\eta}\ge\frac{t^2E}{1+t^2N}>3.02251683511718 .
\]
这超过 \(m=2.974\)。因此即使得到最优 (1)，仅联立
\(m\sigma^2\le\mathcal E(r)\le I(1+\sigma^2)\) 仍无法封顶。
上述试探不需要满足全部稳态方程，结论只约束这条推理路径。

[barrier.py](barrier.py) 用 \(n!\sum |v_n|^2/(L\prod q_i)\)
计算 \(E\)，再除一次 \(L\) 得 \(N\)。以下复核三块 Wick 缩并。
若 \(V_n\) 与两个常系数的 \(i,j\) 阶块相乘，令
\(k=(i+j-n)/2,\ a=i-k,\ d=j-k\)，仅保留非负整数。
配对重数为 \(n!i!j!/(a!d!k!)\)。最后两块间的 k 条边按动量和作卷积，
其余外腿固定后求和，得到 block 函数。对于非恒定的
\(u_3(i,j,p)=v_3(i,j,p)/L\)，在 \(i+j=-p\) 下定义
\[
 (B_p,C_p,W_p)=\sum_{i+j=-p}
 \frac{(u_3,(q_i+q_j)u_3,v_3)}{q_iq_j},\quad
 z_3=6\sum_p B_p/q_p,\quad c=-1/48.
\]
记 \(N_j=\gamma u_j^2\)。从上述配对重数分四阶依次得到
\[
 Z_1=8v_1z_3c/m,\quad Z_2=e_1(3N_3+4N_4),\quad
 Z_3=432c\sum_p B_pW_p/q_p,\quad
 Z_4=-9\sum_p B_pC_p/q_p+\gamma V_4u_4^2 .
\]
例如 \(V_4u_3^2\) 中两条双边和一条单边给 216 个配对，
\(v_4=-(\sum q)/48\) 对两个双边对称分配。最后的同阶四次三块
由常系数程序计算。回执还给仅取四次、或三次系数换成 \(-.04\) 的对照。

## 3. 中心化单费率的下限

若对所有 \(\gamma f=0\) 可证 \(\gamma Vf^2\le\eta\mathcal E(f)\)，
则必有 \(\eta>.59522628\)。取 \(\nu\) 为相对 \(\gamma\) 平移零模 \(t=2.23\)
的高斯分布，壳值升序对应精度
\((7.74,17.54,26.84,35.97,45.06,54.11,63.17,81.22,90.24)\)，记为 \(q'_i\)。
取 \(F=\sqrt{d\nu/d\gamma},\ a_0=\gamma F,\ f=F-a_0\)，则
\[
 \mathcal E(f)=[m^2 t^2+\sum_i(q_i-q'_i)^2/q'_i]/4,\quad
 \gamma Vf^2=\nu V-2a_0^2\widetilde\nu V .
\]
\(\widetilde\nu=F\gamma/a_0\) 的精度为两者平均，平移量
\(tq'_0/(m+q'_0)\)。高斯配方给
\[
 a_0^4=\exp[-m q'_0t^2/(m+q'_0)]\prod_i4q_iq'_i/(q_i+q'_i)^2.
\]
将正指数用 31 阶 Taylor 部分和下界取倒数，可证 \(a_0^2<.00304\)。
对任一平移 \(T\) 和精度 \(p_i\)，记
\(s=\sum(1/p_i-1/q_i),\,g=\sum K_i(1/p_i-1/q_i)\)。
该高斯律对 \(2V\) 的期望为
\[
 me_0^{\rm force}T+e_1[m(T^2+s)+g]
 -b[m(T^3+3Ts)+2Tg]/2+mTg/50
 -[m(T^4+6T^2s+3s^2)+3g(T^2+s)]/6.
\]
梯度和场在同一空间点协方差为零，\(\int(KY)|\nabla Y|^2\)
的三次高斯期望亦为零。代码核验 \(\widetilde\nu V>0\) 后才代入亲和度上端。

## 4. 显式响应后的条件结果

令 \(h=2A^{-1}V,\ C_0=\nabla h\)。按[高斯 Hodge 恒等式](../hodge/PROOF.md)
\(D=C_0+U,\ U=\delta_\gamma H,\ \delta_\gamma U=0\)。
取 \(e=r-1-a h\)，则
\[
 Ae-\delta_\gamma(De)
 =\delta_\gamma[(1-a)C_0+a h C_0+a\,\iota_{C_0}H].
\]
这是因为 \(\delta_\gamma(hH)=h U-\iota_{C_0}H\)，二次负散度为零。
末项逐点垂直于 \(C_0\)，其平方期望使用
[原高斯核](../hodge_force/checked.json) 的 .00270054147058183 上端。
因此
\[
 \mathcal E(e)\le\gamma Ve^2+\sqrt{F_a\mathcal E(e)},\qquad
 F_a=(1-a)^2\mathcal E(h)+2a(1-a)\gamma h|C_0|^2+
 a^2(\gamma h^2|C_0|^2+.00270054147058183).
\]
回执用引用的更精细上端。取 \(a=.74\)，有
\(\mathcal E(h)=4.27157378073\ldots,\ \gamma h|C_0|^2=-.71771802345\ldots,\)
\(\gamma h^2|C_0|^2=1.00974308367\ldots,\ F_a<.566994621283\)。
若仅对这个 \(e\) 成立 \(\gamma Ve^2\le .74\mathcal E(e)\)，则
\(\mathcal E(e)\le F_a/.26^2\)。
对 \(\beta=.337>1/m\) 在每个特征值 \(L>0\) 完成平方得
\[
 \sigma^2=\|e+a h\|_2^2\le
 \beta\mathcal E(e)+a^2\sum_{L>0}\frac{\beta L}{\beta L-1}\|\Pi_Lh\|_2^2
 <2.855411 .
\]
末端数值需要该方向的未证形式界。前节的下限仅针对全体中心化函数。

## 5. 图和算术复算

[lift.py](lift.py) 的三、四个顶点各承载一份 \(h\)，每顶点 1 到 4 条腿，
按 \(\prod_i d_i!/\prod_{i<j}k_{ij}!\) 计无自环配对。
每条边携带 \(1/q_j\) 及两端相反的动量，每个顶点总动量为零。
同时计算额外标记一次 \(\sum_{\rm edges}q_j\) 的图。若有 l 个顶点，
对一个顶点施加 A 再平均其位置，就给该标记的 \(2/l\) 倍，
因为每条边遇到两个端点。由分部，
\(\gamma h^{l-2}|\nabla h|^2=\gamma h^{l-1}Ah/(l-1)\)，
所以三点图标记除 3、四点图标记除 6。

一、二、四次顶点系数为 \(e_0^{\rm force},e_1/2,-1/24\)。
三次顶点若接到双边或三重边，剩余至多一条腿，其壳值由多重边的总动量确定，
故可把该系数并入多重边的卷积。其余三次顶点直接查三个单边的壳值。
按生成森林解出树边动量，仅枚举非树边，第一条自由边在有符号轴置换轨道上求和。
立方对称性只用于这一条自由边。所有边和与查表使用平衡 19 进制，
多重边至多三腿需要非零合动量，分量绝对值至多 9。
四重边隔离成独立两点分量，合动量固定为零。
树边解始终是上述编码的整数线性组合，未对分量单独截断。
一组解如果通过所有边域查表并使每个顶点的编码和为零，
则每顶点至多四条原始腿，各轴分量和绝对值至多 12，严格小于 19。
此时逐次对 19 取模必得每轴和均为零。因此内部整数部分和即使超出
平衡编码的单轴规范范围，也不会带来伪解。
程序用独立三点式复核四阶、三阶主块，四点图按顶点置换由 500 个
有标号图归为 47 组。全程用整数、有理数，输出 15 位小数双侧外包。

仓库根目录运行

~~~powershell
python -B -X utf8 goal03_dynamic/density_form/verify.py
python -B -X utf8 goal03_dynamic/density_form/homogeneous.py
~~~

## 6. 空间点函数在齐次场上的额外障碍

若用逐点平方配方 \(V-\delta_\gamma F+|F|^2/\eta\le C,\ 0<\eta<1\)
证 (1)，且 \(F=\Pi f(X)+\alpha\Pi|\nabla X|^2\)，
先限制在齐次场 \(X=z\)。设 \(d=123,\ A_0(z)=((m-1)z-mb-z^3/6)/2\)。
主动项及其一阶导数都消失，导数迹对空间点函数产生因子 d，故必要
\[
 C\ge m(z-b)A_0(z)-d A'_0(z)-m(z-b)f(z)+d f'(z)+f(z)^2/\eta .
\]
对任意满足高斯分部条件的 \(f\)（例如连同导数至多多项式增长），
将此式在纯解析权 \(z\sim N(0,s),s=23\) 下积分，分部后对 \(f\) 完成平方。
[有理验算](homogeneous.py) 给
\[
 C\ge
 \tfrac12\{m[(m-1)s+b^2m-s^2/2]-d(m-1-s/2)\}
 -\tfrac\eta4[m^2 b^2+s(m-d/s)^2]
 >263.052935365887-33.902869856858\,\eta.
\]
因此 \(I>263.052935365887\)。这个辅助高斯只用于对全场点态上确界作下估。
该结论不限制可以区分零模与非零模导数的矩阵值分配。
