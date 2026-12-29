# 二阶密度的有号扣除和全残差界

沿用 [second.md](../../TIRG_Phase03_Agent3_Propagation/path/second.md) 中平移后的有限 R3 仿射族及其所有记号。这里 $s_5$ 为 [core](../core) 的实际生成元试探，$d=s_5-p$，$e=s-s_5$。由下述核心首列残差证书得

$$
 \|\nu-\operatorname{ctr}_\mu b\|_{2,\mu}<215,
 \quad \|\nu\|_{2,\mu}<608,\qquad
 \|\rho(\nu-\operatorname{ctr}_\mu b)\|_{2,\gamma}<664,
 \quad \|\rho\nu\|_{2,\gamma}<1875 .
$$

因此任意 $N$ 的 $\mu(\nu N)$ 可用 $1875\operatorname{sd}_\gamma N$ 定价。保留 $\operatorname{Cov}_\mu(b,N)$ 后只付 $664\operatorname{sd}_\gamma N$。若 $\mu N=0$，保留项就是 $\mu(bN)$。结果只估计二阶稳态系数，有限时长传播的其余误差另付。

## 1. 用真实扩散平滑误差

令 $r=Ae$，$R=1.284$。core/check.cpp 首列给 $\sqrt{9.526}\|r\|_{2,\gamma}<R$ 及 $\|D A_\gamma^{-1}r\|_{2,\gamma}<.028617$（defect 0 的 negative 列）。沿用主线的密度梯度估计。令 $a=\|\phi^2-9\|_2$，$y=a^2/24$，则 $\rho\le9.526 e^{-y}$，因常场 3 达到全局峰值。单位带限 $v$ 有 $\|v\|_4^2\le\sqrt{123}$，故
$$
 36|DW|^2\le a^2\sup_{v}\int\phi^2v^2\le a^2(9+\sqrt{123}a).
$$
对 $ye^{-y},y^{3/2}e^{-y}$ 各取极大值得 $\rho|DW|^2<170$。由真实谱隙 1 和高斯分部积分，
$$
 \|De\|_{2,\mu}^2=\gamma(D A_\gamma^{-1}r\cdot D(\rho e))
 \le .028617(\sqrt{9.526}+\sqrt{170})\|De\|_{2,\mu}.
$$
因此 $\|e\|_{2,\mu}\le\|De\|_{2,\mu}<.463$。右边两个密度界亦保证 $\rho e$ 属于高斯一阶 Sobolev 空间。

取 $m=3,4,5,6$，$q=2m/(m-1)$，$h=\operatorname{arctanh}(1/m)$。真实 Gibbs 势 Hessian 至少为单位阵，故 Bakry–Émery 对数 Sobolev 不等式和 Gross 超收缩给
$\|P_t f\|_{q,\mu}\le\|f\|_{1+(q-1)e^{-2t},\mu}$，$P_t=e^{-tA}$。
残差为至多七阶高斯多项式，故 $\|r\|_{4,\mu}\le9.526^{1/4}3^{7/2}\|r\|_{2,\gamma}<27R$，且 $\|r\|_{2,\mu}<R$。
由 $e=P_h e+\int_0^h P_t r\,dt$，后项在二、四范间的插值参数恰为 $2\tanh(h-t)$。因此
$$
 \|e\|_{q,\mu}\le .463+R\int_0^h e^{6.6t}\,dt.
$$
用 second.md 的迹矩程序算加权 $V$ 的 $2m$ 范，Hölder 取最优给 $\|eV\|_{2,\mu;w}<61$。脚本对 $h$ 和指数取正级数上端。

## 2. 有号合并零模

由 second.md 的式 (1)，令 $Z=dV+pE-T_3$，则
$$
 \nu-\operatorname{ctr}_\mu b=\mathcal P(eV+Z).
$$
trial.cpp 读取 core 的同一组 p、lo、coef，按轨道系数和的约定，乘两个不变 Wick 多项式时固定首个代表，将第二个代表作 48 次相对旋转反射后平均。Wick 乘法逐个收缩反号腿，每对权重 $1/q_i$。用
$$
 E_0=\alpha+\sum_i c(i,0)X_{-i}(DW)_i,\qquad
 T_{0,3}=\Pi_3\sum_i c(i,0)X_{-i}(Dp)_i
$$
先合并 $Z_0$ 再平方。$DW$ 是 core/source.cpp 的 W 行。$Dp$ 由 second.md 第一节的二次系数给出。计算 $t_k$ 时，$X_{k-i}$ 乘 $(Dp)_i$ 的一阶系数来自常数项及收缩 $X_{i-k}$ 一次，若同一腿重复则计两次。得到
$$
 \|Z_0\|_{2,\gamma}<42.3,\qquad
 \operatorname{sd}_\gamma b<127.2,\quad
 (\|d_j\|_{2,\gamma})_{j=1,3,5}<(.011,.289,.053).
$$
$b$ 的常数对标准差无影响。其中心化真实二范可直接取 $\sqrt{9.526}\operatorname{sd}_\gamma b$。

## 3. 非零模

$p^2$ 的 0、2、4、6 阶高斯二范依次小于 $76,125,177,172$。对 $|E_k|^2$ 的对应四层使用 second.md 的收缩上界及同一有理账本的外扩，逐层与前面四数点乘得到 $\gamma(p^2 |E_k|^2)$ 上界。加权求和、转真实范得非零行费用小于 $72.4$。$T_3$ 用 second.md 的高斯全行转移费用 $39.434$，平方后减去 $9.665\times14.85^2/2$ 再开根，因本次独立算出 $\|T_{0,3}\|_{2,\gamma}>14.85$。

对非零行 $V_k$，白化后的对称二次核为
$A_k(i,j)=1_{i+j=k}(-9i\cdot j-21)/\sqrt{q_iq_j}$。
设 $C=\sum w_k\|A_k\|_{HS}^2$，$K=\max w_k\|A_k\|_{HS}^2$，$B=\max_i\sum_{k,j} w_k|A_k(i,j)|^2$，均排除零行。乘 $d_n$ 后，按 $n+2,n,n-2$ 三层收取的加权高斯二范上端分别为
$$
 \|d_n\|_2\left(\sqrt{2C+4nB+n(n-1)K},\ 2n\sqrt B,\ \sqrt{n(n-1)K}\right).
$$
证明用对称张量单位范约定。双收缩系数为 $\sqrt{n(n-1)}$，不同 $k$ 的二次核支集互斥，故 Bessel 给出 $K$。单收缩系数 $2n$，作用一腿的矩阵在每个 $k$ 都是部分置换乘对角，平方和由 $B$ 控制。零收缩的对称化平方按左右两个二次核之间配对数 2、1、0 分组。对应系数分别为 $2,4n,n(n-1)$，可由选择右侧两条位置后再乘 $2!$ 得到。三组分别为核全范、单腿作用平方、双收缩平方，复共轭使荷变号，权重不变。由此得式。相同输出层先相加再正交合并，转真实范后非零行 $dV$ 费用小于 $28.7$。

最后零行和非零行作平方和，零行权重 $1/2$。加回第 1 节未取整的费用，再用 second.md 的奇向量 Witten 界。check.py 直接用有理上端核验所有总价，最终转对偶范再乘 $\sqrt{9.526}$。复算时在 core 的同一临时工作目录、首列残差检验后运行 trial.cpp 编译产物及 python -B check.py，编译选项同 core。
