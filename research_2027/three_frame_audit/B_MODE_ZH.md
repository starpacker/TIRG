# B 组周期环的全波数静态界

取 [B 组静态矩界](B_STATIC_ZH.md) 的 Gibbs 环，$m=4/5,\ \kappa=9/20,\ u=2/5$。
记 $C_j=E(x_i x_{i+j})$，$\theta=2\pi k/N$，
$$
 x_k=\sum_{j=0}^{N-1} C_j e^{ij\theta},\qquad
 d(\theta)=2.36-0.9\cos\theta.
$$
这里 $x_k$ 表示协方差的 Fourier 特征值。对 **所有 $N\ge9$ 和所有波数** 有
$$
 \boxed{0.000066232527477\ \le\ d(\theta)x_k-1\ \le\ 0.001196867389553,
 \qquad C_1\le0.091013428083351.}
$$
给定同目录的 [b_static.py](b_static.py)，运行
`python3 b_mode.py` 可复现 [分数判据](b_mode.py) 的 [输出](b_mode.txt)。
不需要对角度抽样，也不需要把有限环替换成无限链。

## 1. 传递核与主谱部分

沿用前文的角向传递核 $T_\ell=T_{-\ell}$、径向变量 $s=|z|^2/2$、
测度 $\nu$、乘法算子 $S$ 和配分函数 $Z$。用 $t_l,s_l$ 分别表示
$\operatorname{tr}T_l,\operatorname{tr}(S T_l)$ 的上界。取 $p=8$，
$A_j=\operatorname{tr}(T_0^j)$，按前文取 $L\le A_p/A_{p-1}$，
$H\ge A_p/L^{p-1}$，于是 $0<L\le\lambda=\|T_0\|\le H$。
记 $P$ 为最大特征向量 $\psi$ 的单位正交投影，取
$$
 \gamma=t_0-L,\qquad
 g\ge\gamma/L,\qquad q\ge\max(t_1,t_2)/L,\qquad q_2\ge\max(t_2,t_3)/L.
$$
程序核验 $0<g<q<1$ 和 $0<q_2<q$。由正谱以及前文同奇偶模式的对角递减，
零模式余谱之和至多 $\gamma$，所有非零模式的范数至多 $q\lambda$，
$|\ell|\ge2$ 时至多 $q_2\lambda$。

定义 $c_j=\langle S^{1/2}\psi,(T_1/\lambda)^j S^{1/2}\psi\rangle$，
$j\ge0$。因 $\lambda P\le T_0$，$c_0\le s_0/L$。令
$$
 J_0=\operatorname{tr}(S T_0^p),\qquad
 J_j=\operatorname{tr}(S^{1/2}T_1^jS^{1/2}T_0^p)\quad(j=1,2).
$$
正谱分解给出
$$
 0\le J_0-\lambda^p c_0\le\gamma^{p-1}s_0,\qquad
 0\le J_j-\lambda^{p+j} c_j\le\gamma^p t_1^{j-1}s_1\quad(j=1,2).
$$
第一式用 $T_0^p-\lambda^pP\le\gamma^{p-1}T_0$，第二式用
$T_0^p-\lambda^pP\le\gamma^p I$。这就给出程序中的三组双边区间。

各迹采用前文的径向矩分数区间和截断 $0\le n\le10$。对 $J_j$ 的上界，
把单边迹上界 $D$ 与单边截断尾界 $E$ 都取为模式 $0,1$、权重 $1,s$
四种情形的最大值。这两个界同样覆盖权重 $\sqrt{s}$，因为
$\sqrt{s}\le(1+s)/2$。指定一条尾边后，对每个顶点用加权 Cauchy 不等式，
尾边两端各至多 $\sqrt{DE}$，余点各至多 $D$，故长 $n$ 的混合环迹
截断误差至多 $n D^{n-1} E$。该估计允许同时有两处 $\sqrt{s}$ 插入。

## 2. 三个主谱矩控制整个 Fourier 级数

固定 $C=0.458661,\ R=0.19843<q$，定义
$$
 X_*(v)=\frac{C(1-R^2)}{1-2Rv+R^2},\qquad v=\cos\theta .
$$
$T_1/\lambda$ 的谱在 $[0,q]$ 内，故 $c_j$ 是同一正测度在此区间上的
$j$ 次矩。特别地，$c_j\le c_2q^{j-2}$ 对 $j\ge2$ 成立。取
$$
 e_0\ge |c_0-C|,\quad e_1\ge|c_1-Rc_0|,\quad
 e_2\ge c_2-2Rc_1+R^2 c_0 .
$$
将 $t^j$ 在 $R$ 处展开到一次项，积分余项绝对值至多
$\binom j2 q^{j-2}e_2$（$j\ge2$）。对所有正负频次求和，
$$
 \left|c_0+2\sum_{j\ge1}c_j\cos(j\theta)-X_*(v)\right|
 \le e_0\frac{1+R}{1-R}+\frac{2e_1}{(1-R)^2}
      +\frac{2e_2}{(1-q)^3}=:E_{\rm main}.
$$
程序直接由上一节的区间构造三个 $e_j$。这一步控制了每个高阶矩的偏差，
避免分别放大两条几何尾和。

## 3. 有限环的全部余项

取 $U_j\ge\sum_{\ell\ne0}\operatorname{tr}(S^j T_\ell)$，$j=0,1$，
$V\ge\sum_{|\ell|\ge2}\operatorname{tr}(S T_\ell)$。程序从
$E_\nu[s^j e^{2\kappa s}]$ 的上界减去已排除模式相应迹的下界。
具体地，设 $b_k=(2\kappa)^k M_{k+j}/k!$。由前文矩递推，
$$
 b_{k+2}/b_k\le(2\kappa)^2/(2u(k+1))\quad(j=0,1).
$$
所以前 22 项精确区间求和后，从第 22、23 号项分别起算两个几何尾，
公比上界 $(2\kappa)^2/(46u)<1$，第一项编号为 0。

令 $z_N=Z/\lambda^N-1$，则
$$
 0\le z_N\le z:=g^N+q^{N-1} U_0/L .
$$
归一化前的零距项 $(1+z_N)C_0$ 减去 $c_0$ 的余量非负，至多
$g^{N-1}s_0/L+q^{N-1} U_1/L$。对 $1\le j<N$，角积分给出
$$
 (1+z_N) C_j=\lambda^{-N}\sum_{\ell\in\mathbb Z}
 \operatorname{tr}(S^{1/2}T_{\ell+1}^j S^{1/2} T_\ell^{N-j}).
$$
其中 $\ell=0,-1$ 的主谱项分别为 $c_j,c_{N-j}$。第一项的非负余量
至多 $(s_1/L)g^{N-j}q^{j-1}$，第二项对换 $j,N-j$。这两类余量
在 $1\le j<N$ 上的总和至多
$$
 \frac{2s_1}{L}\frac{g q^{N-1}}{q-g}.
$$
对 $\ell\ge1$，用 $T_\ell^{N-j}\le(q\lambda)^{N-j}I$ 以及
$T_{\ell+1}^j\le(q_2\lambda)^{j-1}T_{\ell+1}$，可将该模式的余量
控制在 $q^{N-j}q_2^{j-1}\operatorname{tr}(S T_{\ell+1})/L$ 以内。
$\ell\le-2$ 的贡献交换 $j,N-j$ 即同样。两类求和时
$2\sum_{l\ge2}\operatorname{tr}(S T_l)\le V$，故全体这类余量之和至多
$$
 E_{\rm ang}=\frac{V q^{N-1}}{L(1-q_2/q)} .
$$
也可直接对 $j=1$ 合并上述估计。因 $1+z_N\ge1$，得到
$$
 C_1\le c_1+c_2 q^{N-3}+E_{\rm ang}
        +(s_1/L)(g^{N-1}+g q^{N-2}).
$$

## 4. 统一判据

利用 $e^{iN\theta}=1$，有限环上的 $c_j+c_{N-j}$ 给出
$2\sum_{j=1}^{N-1}c_j\cos(j\theta)$。与第 2 节的双边级数相比，
漏掉的尾部至多 $2c_2 q^{N-2}/(1-q)$。因此
$$
 \begin{aligned}
 |(1+z_N)x_k-X_*(v)|&\le E,\\
 E&=E_{\rm main}+\frac{2c_2 q^{N-2}}{1-q}
 +\frac{g^{N-1}s_0+q^{N-1}U_1}{L}
 +\frac{2s_1 g q^{N-1}}{L(q-g)}+E_{\rm ang}.
 \end{aligned}
$$
所有涉及环长的上界均在 $N=9$ 最大。由于 $X_*(v)>0$，可得
$$
 x_k\le X_*(v)+E,\qquad
 |x_k-X_*(v)|\le E'=E+zC\frac{1+R}{1-R}\le0.000006663032984 .
$$
写 $D_0=2.36,D_1=0.9$。程序核验 $2RD_0>D_1(1+R^2)$，故
$(D_0-D_1v)X_*(v)-1$ 在 $[-1,1]$ 上递增且凸。下界可取
$(D_0+D_1)(X_*(-1)-E')-1$。上界可取
$(D_0-D_1v)(X_*(v)+E)-1$ 在 $v=\pm1$ 两端的较大值，
因为加上线性项后仍凸。代入上述分数区间即得到开头的界。

