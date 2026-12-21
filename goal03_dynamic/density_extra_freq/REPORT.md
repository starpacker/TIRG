# 真实稳态第九阶及以上的联合能量

在原连续三维主动盒上，稳态密度的所有九阶及以上 Wick 分量共同满足
\[
     E_{\ge9}=\sum_{|I|\ge9}\lambda_I r_I^2
       \le 9.5934714584505333 .
\]
这给同刻任意此类源 \(A\) 的真实稳态均值上端 \(\sqrt{E_{\ge9}\sum_I A_I^2/\lambda_I}\)。它没有给 \(A\) 的均值定号。处于同一空间的一组源要先相加再平方，不能把同一预算重复使用。该界不依赖新的抽样或时间推进，不能单独验收整段历史或 KL。

## 1　伴随的方向和有符号的逆

沿用[四阶试探](../density_adjoint4/certificate.py)中的 \(g\)，它是给定格点的多项式，\(\gamma g=1\)，允许变号。令 \(L\) 是原物理生成元，\(L^\dagger\) 为比较高斯 \(\gamma\) 下的伴随，\(H=-L_0\) 为正 OU 算子。写
\[
 V=\tfrac12L^\dagger 1,\qquad
 (L+L^\dagger)/2=-H+V,\quad R=L^\dagger g,\quad e=r-g.
\]
其中 \(r=d\mu/d\gamma\)，\(\mu\) 为真实稳态。内积均取实不变 Wick 轨道的比较高斯内积。由弱稳态方程 \(L^\dagger r=0\) 和[全场形式](../density_compensate/energy.json)，
\[
 \langle e,R\rangle=\langle e,(H-V)e\rangle,\qquad
 Q=b+\eta H-V\succeq0,\quad b=43.27802432937124,\quad\eta=.632310375.
\]
也可只用 \(\langle r,Vr\rangle=\langle r,Hr\rangle\)、\(\langle r,Lg\rangle=0\) 展开两边，因此没有以 \(r\) 充当未经核准的平稳多项式。特别注意 \(R\) 的符号是正的。设
\[
 k=b/144,\quad\ell=1-\eta-k>0,\quad \alpha=\ell/k,\qquad
 D=H-144+146.88\Pi_0 .
\]
因 \(\gamma e=0\)，上式的右侧等于
\(Q(e,e)+k\langle e,De\rangle+\ell\langle e,He\rangle\)。
令 \(N=\{1\le |I|\le8,\lambda_I<144\}\)，\(P=\{1\le|I|\le8,\lambda_I>144\}\)。
只在 \(P\) 上令 \(D'=D+\alpha H\)，其余保持 \(D\)。所有九阶及以上仍保有完整 \(\ell H\) 预算，且 \(g_I=0\)。不能在这些阶也加 \(\alpha H\) 后再对同一成本报价。

令 \(B\) 为[频带证书](../density_high/REPORT.md)的 7959 个 \(L U_i\) 列，已含其正归一化。
\(B^*e=-B^*g\)。由于 \(D'\) 只增大正行，原矩阵满足
\[
  M'=-B^*(D')^{-1}B\succeq M\succ 2^{-13}I .
\]
\(D'\) 负指标恰为 7959，因此在 \(\ker B^*\) 上非负。对任意源 \(S\)，令
\(c=B^*(D')^{-1}S+2k B^*g\)。
则 \(e_*=(D')^{-1}(S+B(M')^{-1}c)/(2k)\) 与 \(e\) 满足相同仿射约束。扣掉 \(k\langle e-e_*,D'(e-e_*)\rangle\) 得
\[
  4k(\langle e,S\rangle-k\langle e,D'e\rangle)
  \le \langle S,(D')^{-1}S\rangle+c^\top M^{-1}c .                  \tag{1}
\]
这里修补中必须是 **加** \(2kB^*g\)。低频直接项则保持负号。

## 2　低频中心与全场非负项

取任意实 \(v,l,t,s\)，令 \(f=tg+s\)。利用低频余量和 \(Q(e-f,e-f)\ge0\)，有
\[
\begin{aligned}
 -\ell\langle e,H\Pi_N e\rangle
 &\le l\langle e,\Pi_N R\rangle+\frac{l^2}{4\ell}
     \sum_{I\in N}R_I^2/\lambda_I,\\
 -Q(e,e)&\le -2\langle e,Q f\rangle+Q(f,f).
\end{aligned}
\]
\(2Q=2b-2(1-\eta)H-L-L^\dagger\)。
其中 \(L f=t Lg\) 在 \(e\) 下的内积严格为 \(-t\langle g,R\rangle\)。又因 \(e\) 没有常数分量，允许任意变动源的常数。在 (1) 中取
\[
 S=R+v\,1+l\Pi_N R
    +t\{R+[2(1-\eta)H-2b](g-1)\}+s L^\dagger1 .
\]
从而
\[
\begin{split}
 4k\ell E_{\ge9}\ \le\ &
 \langle S,(D')^{-1}S\rangle+c^\top M^{-1}c
 + l^2\alpha^{-1}\sum_{I\in N}R_I^2/\lambda_I \\
 &\quad +4k\{Q(f,f)-t\langle g,R\rangle\}.                          \tag{2}
\end{split}
\]
剩余的小矩阵完全由 \(Q(g,g)=b\|g\|^2-(1-\eta)\langle g,Hg\rangle-\langle g,R\rangle\)、\(Q(g,1)=b-\langle g,L^\dagger1\rangle/2\)、\(Q(1,1)=b\) 组成。无须 \(g\) 恰好解任何离散方程。这是与 [small-k](../density_small_k/direct.py) 中 \(Q\) 同源的正项，只用了一次。

[有理回代](checked.json)逐行给上端，首行单独复算了原四阶伴随估计。最后一行用 \(10^{12}(v,l,t,s)=(-486847007659,-89674478885,-92574602508,83250815663)\)。

|放开的系数|直接项含小矩阵|逆修补上端|能量上端|
|---|---:|---:|---:|
|无|−15.60161993|16.53272553|11.534594|
|\(v\)|−15.58480099|16.43026024|10.473602|
|\(v,l\)|−12.80999726|13.64822008|10.383956|
|\(v,l,t\)|−12.41773872|13.24629956|10.264263|
|\(v,l,t,s\)|−10.28259747|11.05701012|9.593472|

## 3　复核和舍入

[project.py](project.py) 读取 [fixed.json](../density_adjoint4/fixed.json)，六到八阶仅有 \(R\) 和 \(\Pi_N R\) 出现。每档的直接项是一个实线性组合的平方除以带符号 \(d'_I\)，故负档用平方下端，正档与 Fenchel 费用用上端。五阶及以下沿用有理投影并从原 \(LU_I\) 的常数行独立提取 \(L^\dagger 1\)。各源相交权均按正交轨道内积计算。新增的小源在各行取
\(\sqrt{|D_I|}S_I/d'_I\) 向零截至 \(10^{-12}\) 格，原频带每格 \(2^{-40}\)，故两整数相乘逐项绝对误差至多两者绝对值之和再加一。\(t\) 列继承 \(R\) 列时显式扣掉其中的 \(2k B^*g\)。\(\Pi_N R\) 用仅保留负行的整数前缀重算。[solve.py](solve.py) 使用[有符号定点矩阵乘](../density_outer/signed.py)和给定 \(10^{-18}\) 格试解 \(x\)。保留每列右端包络后对线性组合得到 \(\epsilon\ge\|c-Mx\|\)，于是
\[
 c^\top M^{-1}c\le
 \big(\sqrt{x^\top Mx}+\epsilon/\sqrt{\lambda_{\min}^{\rm lower}(M)}\big)^2 .
\]
所有开根上取整。浮点只用于选择五个固定试解和四个参数。[probe.py](probe.py) 是非认证筛查，对全部低频系数分别调节时给 10.37708，和只调 \(v,l\) 的 10.38396 相近。因此保留两个低频参数，进一步转向全场正项。

[audit.py](audit.py) 用不同的生成元次序重建所有负频六至八阶系数。记 \(\bar a_H=(\prod_{i\in H} q_i)\langle a,U_H\rangle\)，\(U_H\) 为未白化轨道平均，令 \(J=L^\dagger 1\)。由 \(R=Jg-2Hg-Lg\)，六至八阶中 \(Hg\) 不贡献。遍历 **带标签** 的子集 \(A\subset H\)，\(C=H\setminus A\)。无收缩项为所有两组分别闭合、各不超过四阶的 \(\bar J_A\bar g_C\)。只有六阶有额外的单对收缩。对每个三腿集合 \(A\)，若其总动量 \(p\) 在原截球内，合并 \(-Lg\) 未收缩的三次漂移顶点，得到附加项
\[
  \left(1+\frac{\bar J_{A,-p}}{q_p}\right)\bar g_{C,p}.
\]
这里的 1 来自 \(3!\times 1/6\)，正号来自 \(-Lg\)。[复核](audit.json)涵盖 917、563、712 个对应低频轨道，逐词最大差 41.74408 格，已付 200 格。逐频平方落在原有理包络内。合计全部 2775 个一至八阶低频行，逐列核对 7959 个修补向量分量。此核验不把试探数值当作证明。

## 4　复算

在仓库根目录，令 $band 指向按 [144 频带程序](../density_high/verify.py) 构造的原分桶目录，保留 p0 至 p127、mat 和 head.json。先验证 [四阶伴随固定回执](../density_adjoint4/certificate.py)，再执行

~~~powershell
python -B -X utf8 goal03_dynamic/density_extra_freq/project.py $band
python -B -X utf8 goal03_dynamic/density_extra_freq/audit.py $band
python -B -X utf8 goal03_dynamic/density_extra_freq/solve.py $band
~~~

默认逐项比对已存输入和结果。仅空目标允许以 --write 生成新文件。编译器及数值库沿用前述项目。对固定三维连续盒的这一联合高阶上界没有增加统计风险。它不覆盖其余动态、初态、离散步长差异或完整相机似然，不能作为近四维预测的三维验证。
