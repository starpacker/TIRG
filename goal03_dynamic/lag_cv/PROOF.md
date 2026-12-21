# 真实有限盒中零模权的半群上界

对原三维连续主动盒和任意初始场，令 \(Y=X_0-.824\)，\(\phi=X-X_0 e_0\)，\(\delta=.115\)，\(U=Y^2+\delta\|\phi\|^2\)。真实生成元同时满足
\[
 \mathcal L U\le30.41,\qquad \mathcal L U\le30.46-.27U.
\]
以下无需稳态得分、抽样或高斯近似。仅在最后用于滞后联合矩时需要原连续稳态。

## 漂移配方

用[原盒定义](../t228/PROOF.md)，\(K=-\Delta_{\rm space}\)，
\[
 B=-(I+K)X-\Pi X^3/6+.02\Pi|\nabla_{\rm space}X|^2,
 \qquad \mathcal L=\Delta_{\rm field}+B\cdot\nabla_{\rm field}.
\]
令 \(y=Y,\ z=y+.824,\ v=\|\phi\|^2,\ G=\langle\phi,K\phi\rangle,\ m=y+3\delta z\)。空间平均归一化。因场空间有 1 个实零模和 122 个非零实方向，场 Laplacian 对 \(\mathcal L U/2\) 的贡献为 \(1+122\delta\)。由空间分部 \(2\int\phi|\nabla_{\rm space}\phi|^2=\int\phi^2 K\phi\)，精确展开得
\[
\begin{aligned}
 \mathcal L U/2={}&1+122\delta-yz-yz^3/6
 -[\delta+z(y+\delta z)/2]v+(-\delta+.02y)G\\
 &+\tfrac16\langle\phi^2-v,(.06\delta K-m)\phi\rangle
 -\tfrac\delta6\|\phi^2-v\|^2-\tfrac\delta6 v^2.
\end{aligned}
\]
这里使用 \(\int\phi=\int K\phi=0\)，乘积 \(\phi^2\) 不截回原球。两个三次项先合并再完成平方，保留无条件的负项 \(-\delta v^2/6\)。正项至多为
\[
 \frac{\|(.06\delta K-m)\phi\|^2}{24\delta}
 \le \frac{m^2 v}{24\delta}+
 \left(-.005m+.01215\delta\right)G ,
\]
因为 \(K^2\le81K\)。没有限制场幅或均匀模的符号。

## 全实轴有理认证

欲证 \(\mathcal L U\le A-bU\)，设
\[
 L(y)=A/2-1-122\delta+yz+yz^3/6-by^2/2,
\]
\[
 g_k(y)=-\delta+b\delta/2-z(y+\delta z)/2+m^2/(24\delta)
      +k[-\delta+.02y-.005m+.01215\delta].
\]
若 \(v>0\) 则 \(k=G/v\in[9,81]\)，只需对 k 的两个端点验证
\[
 L(y)\ge\max_{v\ge0}\{g_k(y)v-\delta v^2/6\}
       =\tfrac{3}{2\delta}\max(g_k(y),0)^2.
\]
若 \(v=0\) 只需 \(L\ge0\)。[check.py](check.py) 对 \((A,b)=(30.41,0),(30.46,.27)\) 各作以下有理验证。

1. L 在整条实轴上无根，领先系数为正。
2. \(g_k\) 的二次系数为正。\(k=9\) 取区间 \([-5/2,3]\)，\(k=81\) 取 \([-12,6]\)。两端 \(g_k\) 均为负，因此区间内非正。
3. 对两条外射线，\(L-3g_k^2/(2\delta)\) 的端点和无穷远符号均正，且各自无根。

实根计数由有理 Sturm 序列完成，即以多项式及其导数开始，迭代取带负号的欧氏余式至非零常数。程序核对每个区间两端的符号变化数相同。具体数值见 [checked.json](checked.json)。

## 传播至滞后权

\(\|\nabla_{\rm field}U\|^2=4(y^2+\delta^2 v)\le4U\)，所以对正整数 j，
\[
 \mathcal L U^j\le j(A+4(j-1))U^{j-1}-jb U^j .
\]
写 \(e=e^{-bt},\ r=(1-e)/b\)，若 \(b=0\) 取 \(r=t\)。令
\[
 Q_j(t,U)=\sum_{i=0}^j \binom ji e^i r^{j-i}U^i
              \prod_{k=i}^{j-1}(A+4k).
\]
则 \(P_t U^j\le Q_j(t,U)\)。验证方法为逐项微分，\(Q_j\) 是一维算子 \((A-bU)\partial_U+4U\partial_U^2\) 的多项式解，初值 \(U^j\)。所有系数非负，故 \((\partial_t-\mathcal L)Q_j\ge0\)。将 \(Q_j(t-s,U(X_s))\) 停在出球时刻应用 Itô，再用非负性和 Fatou 即可。第一条漂移上界和 U 的径向增长也保证不爆炸。

对 \(h=(c+U)^\ell,\ c>0\)，用原二项式展开得
\[
 P_t h\le\sum_{j=0}^\ell\binom\ell j c^{\ell-j} Q_j(t,U)
 \le[c+eU+(A+4(\ell-1))r]^\ell .
\]
\(t\le.012\) 时用第一组参数，\(\ell=2,3\) 的简化上包在根号内分别只需加 .41292、.46092。回执的 asc_U_powers 给出 \(t=.012\) 时 \(Q_j\) 的有理系数，按 U 升幂排序。第一组参数的系数随 t 非减。

若 \(X_0^{\rm time}\sim\mu\) 为原连续稳态，\(p,q>1,\ 1/p+1/q=1\)，在时距 t 对两个观测量按末时刻权作 Hölder 即得
\[
 |E[F(X_0^{\rm time})G(X_t)]|
 \le [\mu(|F|^p P_t h)]^{1/p}
      [\mu(|G|^q h^{-q/p})]^{1/q}.
\]
该结论仍需各静态加权矩上端。它没有计算有符号相关的下端，也没有包含从原制备及离散步长转移的误差。

运行 python -B goal03_dynamic/lag_cv/check.py 核对回执，只依赖 Python 标准库。
