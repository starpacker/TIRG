# 用原生成元消去密度估计中的常数方向

原三维连续主动稳态相对于固定高斯的密度梯度能量满足
\[
 \boxed{\mathcal E\le 542.245455981484402,\qquad
 \sigma\le2.024113016513699,\qquad \mu V\le3.990073220565924.}
\]
此处 \(V\) 是相对漂移的高斯负散度之半，\(\sigma\) 是密度差的二范数。
这给真实静态多项式的有符号均值一个误差半径，不能单独给出相机 KL 或临界指数。

## 1　把已证势能界保留为二次型

沿用 [density_form 第 1 节](../density_form/PROOF.md) 的有限盒和尾界，
\(Y=X-.824 e_0,\ q_i=K_i+2.974,\ K_i=9|i|^2,\ |i|\le3\)，
\(\gamma=N(.824e_0,q^{-1})\)。取 \(H=-\Delta+qY\cdot\nabla\)，
\(D=B+qY,\ L=-H+D\cdot\nabla,\ V=\delta_\gamma D/2\)。
真实连续生成元为 L，稳态为 \(\mu=r\gamma\)，令
\[
 Z=\gamma r^2=1+\sigma^2,\qquad
 \mathcal E=\gamma|\nabla r|^2=\gamma V r^2 .
\]
真实密度比和导数均有足够尾性，以下测试可先截到大球再取极限。

[density_gauge 的证明](../density_gauge/PROOF.md) 给出同一组场向量 A 和
\(\lambda=1.36522958,\ I_*=127.594439232931036\) 使
\(\delta_\gamma(D-A)+|A|^2/\lambda\le(2-\lambda)I_*\)
在几乎每个场点成立。对任意实 f，分部和 Young 给
\(\gamma[f^2\delta_\gamma A]=2\gamma[f A\cdot\nabla f]\le
\lambda\gamma|\nabla f|^2+\gamma[f^2|A|^2]/\lambda\)。
因此不需要 f 满足稳态方程，即有
\[
 \eta=\lambda/2,\quad b=(1-\eta)I_*,\qquad
 Q(f,f)=\gamma[f(b+\eta H-V)f]\ge0 .
\]
本处 b 是常数费，和高斯中心不同。由 [density_band 的谱消元](../density_band/REPORT.md)，
\(Z\le C+\mathcal E/R,\ C=51/50,\ R=133\)。记
\[
 \ell=1-\eta-b/R>0,\qquad Q(r,r)=bZ-(1-\eta)\mathcal E
              \le bC-\ell\mathcal E .
\]
若只用 \(Q(r,r)\ge0\)，则 \(\mathcal E\le3202.159\)。

## 2　固定试向量与稳态测试

取两个多项式 \(g=1+u\) 和 \(\psi\)，记
\[
 P=(b+\eta H-V)g+L\psi,\quad
 a=\gamma P,\quad p^2=\gamma P^2-a^2,\quad d=Q(g,g).
\]
其中 \(d\) 只用 g。由 \(\mu L\psi=0\)，有 \(Q(g,r)=\mu P\)。
故 \(\mu P\ge a-p\sigma\)，正半定型的 Cauchy 不等式给
\[
 bC-\ell\mathcal E\ \ge\
 \frac{(a-p s)_+^2}{d},\quad s^2=C-1+\mathcal E/R\ge\sigma^2.       \tag{1}
\]
先用上取整的 p 替换实际 p。在 \(ps<a\) 内，左边移到右边得到
\(A s^2-2Bs+D_0\le0\)，其中
\[
 A=\ell R+p^2/d,\quad B=ap/d,\quad D_0=a^2/d-bC-\ell R(C-1).
\]
[resolve.py](resolve.py) 用有理数和整数平方根上包较大的根，核对该点严格在
\(ps<a\) 内，二次式为正且递增。越过 \(ps=a\) 后移项所得函数仍递增，
因而不存在第二个允许区间。计算使用 a、d 的精确有理值，回执中的有限小数只供阅读。

令 \(h=2H^{-1}V=\sum_{k=1}^4 h_k\)，其中 \(h_k\) 是 k 阶 Wick 部分。
取 \(f_{ik}=H^i h_k\)，保留 \((i,k)=(0,1)\) 和
\(i=0,1,2,\ k=2,3,4\)。一次项只有零动量，重复的两列已去掉。
[split.json](split.json) 中 basis 给出十个方向的顺序，
coefficients 依次是常数 1、u 的十个系数、\(\psi\) 的十个系数。
这些固定有理数给
\(a\simeq38.73448,\ d\simeq40.30549,\ p<.763990\)，
再由 (1) 得到页首的 \(\mathcal E,\sigma\) 以及 \(Z\le5.097033503620184\)。
仅取 \(u\in\operatorname{span}(h,Hh,H^2h)\) 且 \(\psi=0\)
对应 [checked.json](checked.json) 里的 \(1100.235\) 上端。

附带地，另取 V_control 的十个系数构成 \(\psi_0\)。
置 \(P_0=b-V+L\psi_0\)，则
\[
 \mu V=b-\mu P_0\le b-\gamma P_0+\sigma\sqrt{\operatorname{Var}_\gamma P_0}.
\]
这给页首第三个数，未用任何速度或辅助抽样结论。若有独立上端 \(\mu V\le v_*\)，
也可在 P 右边加 \(t(V-v_*),\ t\ge0\)，保持 \(\mu P\le Q(g,r)\)。
固定其余系数时 \(a-p s\) 关于 t 凹，在零点的右导数为
\(-v_*+s\operatorname{Cov}_\gamma(P,-V)/p\)。用本证书给出的 s 上限，
第二项小于 3.252。因此 \(v_*\ge3.252\) 时不采用此附加方向。
这里没有宣称全局最优。

## 3　有向导数边的精确 Wick 配对

计算采用有序复 Fourier 词，\(\gamma Y_iY_j=1_{i=-j}/q_i\)，
每个闭合顶点的动量和为零。设 \(h_k\) 的对称系数为 \(c_k\)，
\(D^{(k-1)}\) 的有序核除以 k 为 \(d_k\)，把输出腿标作 0。
沿用 [原漂移核](../density_form/PROOF.md)，对 \(k=1,2,4\)
有 \(d_k=c_k=e_0^{\rm force},e_1/2,-1/24\) 分别成立。
对三腿有
\[
 d_3(i;j,k)=\frac{(K_j+K_k-K_i)/100-.824/2}{3},\qquad
 c_3=\frac{\sum_i q_i d_3(i;\text{其余两腿})}{\sum_i q_i}.
\]
施加 H 即乘该顶点所有腿的 \(q_i\) 之和。令 \(J_{ik}=D\cdot\nabla f_{ik}\)。
在图中以两个顶点表示 J，第一顶点当作漂移，第二顶点当作 f。
二者之间标记一条配对边，乘该边的 \(q_i\)，并将第一顶点的 \(c_k\)
改为以该腿为输出的 \(d_k\)。乘 \(q_i\) 正好消去配对的 \(1/q_i\)。
对所有可能的标记求和。若两顶点的度为 a、b，之间有 l 条边，
普通配对重数中的 \(a!b!/l!\) 乘 l 再除 a 得
\((a-1)!\,b(b-1)!/(l-1)!\)，即实际的有序漂移腿数乘导数重数。
两个 J 各标一条边时顶点互异，规则独立应用。
无额外 Wick 收缩限制，未标记的边仍允许连接同一对顶点。

[rates.py](rates.py) 和 [marks.py](marks.py) 沿用 [lift.py](../density_form/lift.py)
的无自环多重图。顶点度 \(d_v\)，边重数 \(n_e\) 给出普通重数
\(\prod_v d_v!/\prod_e n_e!\)。按图同构压缩后，实际顶点角色对全部排列平均，
再乘该图的有标号图数。每组多边先按动量和卷积。与多边相接的三腿顶点若剩一条单边，
它的动量由多边总动量决定，因此定向的 \(d_3\) 也可在该卷积内完成。
若标记在多边内，对每个候选输出腿求 \(q_i d_3(i;\cdot)\) 之和。
若在外，则该多边只乘以已定输出的 \(d_3\)。
单边及多边总动量用生成森林消元，第一自由动量按带符号轴置换压缩。
编码 \(361i+19j+k\) 在求解最后一条边时其余各腿不超过三条，单分量和绝对值不超过 9。
四重边只能总动量为零，各连通分支根点的最终和各分量至多 12，整数编码为零时向量必为零。
每条边的频率用 \(500q_i\) 的整数表示，顶点频率的幂按多项式展开，
同一多边上出现的幂累加后查矩表，最后统一除回刻度。

[blocks.json](blocks.json) 的六位键依次为顶点数、标记数、i、j、k、l。
三点无标记时是 \(\gamma[(Hh)f_{ik}f_{jl}]\)，一标记时为
\(\gamma[J_{ik}f_{jl}]\)。四点无标记时是 \(\gamma[(Hh)^2f_{ik}f_{jl}]\)，
一标记时为 \(\gamma[J_{ik}(Hh)f_{jl}]\)，二标记时为 \(\gamma[J_{ik}J_{jl}]\)。
二点量按 Wick 正交直接枚举，另有 \(\gamma J_{ik}=\gamma[(Hh)f_{ik}]\)。
这些量覆盖 \(P^2\) 的全部项，因为 \(L f_{ik}=J_{ik}-H f_{ik}\)。
[split.py](split.py) 逐对核对
\[
 \gamma[J_{ik} f_{jl}+J_{jl} f_{ik}]=\gamma[(Hh) f_{ik} f_{jl}].
\]
marks.py 还核对三、四点无标记总和、含标记的乘积法则及全部三腿核，
rates.py 回对上游四项总矩的有理包围。检查和证书不依赖浮点优化器。

## 4　复算

在仓库根目录依次运行

~~~powershell
python -B -X utf8 goal03_dynamic/density_resolve/rates.py
python -B -X utf8 goal03_dynamic/density_resolve/resolve.py
python -B -X utf8 goal03_dynamic/density_resolve/marks.py
python -B -X utf8 goal03_dynamic/density_resolve/split.py
~~~

所有脚本默认只读，已有回执会与当前精算结果比对。只有显式附加 --write 才创建新回执，
文件已存在时拒绝覆盖。已有原始图表时只需末行做最终有理核验。可选 split.py --pilot 用浮点线性代数
寻找候选，control.py 为没有按阶拆分时的中间数值对照。所有物理输入为原连续有限盒。
此计算无抽样、初态或步长误差。有限试向量只用于正半定不等式，未截断密度；
所有正交余量均由 (1) 的实际方差支付。它不覆盖原始开发数据的其他误差账目。
