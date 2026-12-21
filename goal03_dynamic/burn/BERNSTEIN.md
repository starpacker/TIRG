# 原连续有限盒的全局收缩

**定理。** 在归一三维环面上取实 Fourier 投影 $\Pi$，保留 $i\in\mathbb Z^3,\,|i|\le3$，物理梯度是 $3\nabla_\theta$，$K=-\Delta$。对任意 $|g|\le.02$ 令
$$
 B(X)=-(I+K)X-\Pi X^3/6+g\Pi|\nabla X|^2 .
$$
则对球内任意实场 $H,D$，
$$
 \langle D,DB(H)D\rangle
 \le-\|D\|_2^2-\frac4{625}\|\nabla D\|_2^2 . \tag{1}
$$
此处 $H$ 任意大，不使用高斯律、稳态典型集或时间步近似。

**乘积引理。** 对任意两个次数至多为 3 的单变量实三角多项式 $h,d$，
$$
 \int_0^{2\pi}(h'(\theta))^2 d(\theta)^2\,\frac{d\theta}{2\pi}
 \ \le\ 46\int_0^{2\pi} h(\theta)^2 d(\theta)^2\,\frac{d\theta}{2\pi}. \tag{2}
$$
这里 $h'$ 是角坐标导数。以下给出有限有理证书。令
$h=\sum_{i=-3}^3 h_i e^{\mathrm i i\theta}$，
$d=\sum_{j=-3}^3 d_j e^{\mathrm i j\theta}$，负频系数为正频系数的共轭。对 $-6\le k\le6$，
$I_k=[-3,3]\cap[k-3,k+3]\cap\mathbb Z$，按 $i$ 升序排列 $z_k=(h_i d_{k-i}:i\in I_k)$。由 Parseval，(2) 的右侧减左侧为
$$
 \sum_k z_k^* A_k z_k,\qquad A_k(i,r)=46-ir ,
$$
其中 $ir$ 为两整数的乘积。$A_k$ 未必半正定。将它们换为 [gram.json](gram.json) 中的有理实对称矩阵 $G_k$，对负 $k$ 取 $G_{-k}$ 同时倒序两轴。以下两项完全确定证书的校验规则。

1. 对每组无序频率对 $\alpha=\{i,-r\}$、$\beta=\{k-i,r-k\}$，把所有相应有序项的 $G_k(i,r)-A_k(i,r)$ 相加，结果恰为零。因为对应的乘积都是 $h_i h_{-r}d_{k-i}d_{r-k}$，这些等式给出完整多项式恒等式。
2. 各个 $G_k$ 都正定。逐块取第一主元 $p$，递归地换成余下主块减去对应列向量与其转置的外积除以 $p$。全部 49 个主元均严格为正。

故 $\sum_k z_k^*A_k z_k=\sum_k z_k^*G_k z_k\ge0$。上述检验仅涉及 231 个有序系数和 72 个无序单项式。原系数和矩阵的逐项有理核验见 [bernstein.py](bernstein.py) 与 [回执](bernstein.json)。

另作实坐标交叉验证。取 $1,2\cos\theta,2\sin\theta,\ldots,2\sin3\theta$ 为实基底。将这些函数与其导数写成 $\cos\theta,\sin\theta$ 的多项式，对奇数幂积分取零，
$$
 \int \cos^{2p}\theta\sin^{2q}\theta\,\frac{d\theta}{2\pi}
 =\frac{(2p)!(2q)!}{4^{p+q}p!q!(p+q)!}.
$$
只用非负 $k$ 的七个块，正频贡献取两倍实部。独立程序 [real_audit.py](real_audit.py) 不使用第一套核验的代码或系数归类，展开两个七维实变量的全部 $28^2=784$ 个双二次系数，残差全为零。另由排列定义直接求出 28 个顺序主子式，均严格为正，见 [回执](real_audit.json)。换到归一实基底 $\sqrt2\cos,\sqrt2\sin$ 仅为可逆的变量缩放。[proposal.py](proposal.py) 的浮点搜索可生成候选表，不参与证明。常数 46 不声称最优。

**定理的证明。** 固定其余两坐标，$H,D$ 沿任一坐标的角频至多为 3。对三坐标分别应用 (2)，乘物理尺度平方并求和，得到
$$
 \|D\nabla H\|_2^2 \le 3\cdot 3^2\cdot46\ \|HD\|_2^2=1242\|HD\|_2^2 .
$$
这里的乘积保留全部频率。取内积时 $D=\Pi D$，所以非线性漂移中的正交投影可移去。记 $a=\|HD\|_2$，$b=\|\nabla D\|_2$，则
$$
 \langle D,DB(H)D\rangle
 =-\|D\|_2^2-b^2-\tfrac12a^2+2g\langle D\nabla H,\nabla D\rangle
 \le-\|D\|_2^2-(1-2g^2\cdot1242)b^2 .
$$
因 $1-2(.02)^2\cdot1242=4/625$，得 (1)。

**同步偏差与稳态后果。** 令 $X,Y$ 使用同一加性 $\sqrt2$ 布朗噪声，$H=(X+Y)/2,\ D=X-Y$。精确极化给
$$
 B(X)-B(Y)=DB(H)D-\Pi D^3/24 .
$$
令 $R=\|D\|^2$，则路径逐点有
$$
 R'\le-2R-\tfrac8{625}\|\nabla D\|^2-\tfrac1{12}\int D^4
 \le-2R-R^2/12,\qquad
 R_s\le\frac{24R_0}{24e^{2s}+R_0(e^{2s}-1)}
 \le\frac{24}{e^{2s}-1}. \tag{3}
$$
当 $R_0=0$ 由路径唯一性可取零。切向流本身满足 $\|J_t\|_{\rm op}\le e^{-t}$。对 $P_t$ 的光滑测试函数有
$|\nabla P_t f|^2\le e^{-2t}P_t|\nabla f|^2$，梯度此处在 123 维状态空间。原不变律 $\mu$ 由同步收缩及有限二矩可知 $P_t f\to\mu f$ 于 $L^2(\mu)$，先取有界 Lipschitz 函数再作稠密延拓。用生成元 $\Delta+B\cdot\nabla$ 的平方链式法则，
$$
 {\rm Var}_\mu(f)=2\int_0^\infty\mu|\nabla P_t f|^2dt
 \le\mu|\nabla f|^2,\qquad
 \|P_t f-\mu f\|_{L^2(\mu)}
 \le e^{-t}\|f-\mu f\|_{L^2(\mu)} .
$$
第二式由第一式应用于 $P_t f$ 后积分得到，不要求可逆。由 Markov 性，这也给出稳态两段记录之间 $e^{-t}$ 的最大相关系数上端，$t$ 为段间间隙。独立读出噪声不增加最大相关。这是固定物理盒的连续时间结论，不给出临界指数或时间箭头的正下界。

在仓库根目录复算

```powershell
python -B -X utf8 goal03_dynamic/burn/bernstein.py
python -B -X utf8 goal03_dynamic/burn/real_audit.py
```
