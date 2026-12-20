# 三角积分的一次非线性传播修正

固定原相机。有限曝光与原点之差在首个非零形式阶由三部分构成。有限传播里的一次非线性插入给正贡献，回溯二形式的变化抵消一部分。这里先把真实稳态写成精确有限恒等式，再单独给出能与旧 H 核比较的有理数。基准不能充当真实传播损失的符号。

## 原物理端点的恒等式

取 $y=X-.824e_0$，$Q_i=2.974+9|i|^2$，$\gamma=N(0,Q^{-1})$ 为 y 的比较律。$L_0=\Delta-Qy\cdot\nabla$，$D=B+Qy$，$\mathcal D^{(k)}$ 是向量场 D 作用于 k 形式的 Lie 导数，含系数导数和所有微分腿的导数。$R_0^{(k)}$ 是 OU 负生成元在 k 形式上的逆，零形式先去高斯均值。它只在多项式上使用，等于给每个 Wick 单项除以所有场腿与微分腿的速率和。以下保留真正连续稳态 $\mu$、平稳流 $v$、原漂移 $B$。

沿[有限三角区](../local/PROOF.md)，对原点、有限曝光或其差，把一形式记作 $\alpha$。为避免记号混淆，把未插入 D 的一形式记 $\alpha^{[0]}$，恰好插入一次记 $\alpha^{[1]}$。令 $E=\alpha-\alpha^{[0]}-\alpha^{[1]}$。每处标量传播 $P_t$ 均有精确的有限拆分
$$
 P_t=P_t^0+\int_0^t P_{t-r}^0\mathcal D^{(0)}P_r^0dr+
 \int_{r,s\ge0,r+s\le t} P_{t-r-s}\mathcal D^{(0)}P_s^0\mathcal D^{(0)}P_r^0\,drds .
$$
对嵌套乘积从最内向外展开并在第二次插入处保留真实前缀。原点用 $L=L_0+\mathcal D^{(0)}$。这给 E 一个有限定义，没有假设无穷级数收敛。有限时间导数与矩由[真实流的局部化](../current/PROOF.md)保证。

写
$$
 \mathcal Q(M)=\langle \mathrm dB,R_0^{(2)}\mathrm dM\rangle,\qquad
 q_\Sigma=Q_a+Q_c+2Q_d,\qquad
 U=\alpha^{[0]}/q_\Sigma,
$$
$$
 A=\alpha^{[1]}+\mathcal D^{(1)}U,\qquad
 S=\mathcal D^{(0)}R_0^{(0)}\mathcal Q(\alpha^{[0]}).
$$
四外腿没有相反对，故 $U=R_0^{(1)}\alpha^{[0]}$。真实生成元的交换式 $\mu(v\cdot[-\mathcal L^{(1)}N])=\mu\langle \mathrm dB,\mathrm dN\rangle$ 给任意多项式一形式 M
$$
 \mu(v\cdot M)=\mu\mathcal Q(M)+\mu(v\cdot\mathcal D^{(1)}R_0^{(1)}M).
$$
先用 $M=\alpha^{[0]}$，再用 $M=A$。$\mathcal Q(\alpha^{[0]})$ 是奇三次多项式，故高斯均值为零。由 $\mu L=0$ 有 $\mu\mathcal Q(\alpha^{[0]})=\mu S$。得到
$$
 \boxed{\mu(v\cdot\alpha)=\mu[S+\mathcal Q(A)]
 +\mu[v\cdot(E+\mathcal D^{(1)}R_0^{(1)}A)] .}\tag{1}
$$
对原读出取实部。静态组合最高五次。按 $\mu=\gamma+(\mu-\gamma)$ 分解前一项。后三种未纳入比较值的来源依次是静态迁移、有限段至少两次插入、回溯一形式的下一次插入。未引入初态替换或数值时间步。

## 可独立复算的首个形式系数

给 $D$ 暂乘参数 $\lambda$。$\mathrm dB=\lambda\mathrm dD$，$A$ 线性于 $\lambda$，$S,\mathcal Q(A)$ 二次于 $\lambda$。因而首个非零形式系数是
$$
 \gamma S+\gamma\mathcal Q(\mathcal D^{(1)}U)+\gamma\mathcal Q(\alpha^{[1]}).
$$
此处将参数按幂计数，无需断言 $\mu_\lambda$ 的解析性。按[三角区记号](../local/PROOF.md)，每个有序项取 $E_0=f_i,G=g_{ij}$ 的单项部分，$J=f_j$，$M=GJ$。第一臂是微分腿，第二臂是外层标量传播，第三臂是末端增量。在 $s=uh,t=vh$ 时原式去掉权和 $1/3$ 后为
$$
 \frac1{st}\int_0^s P_\ell[G(P_t-I)J]\,\mathrm dP_{s-\ell}E_0\,d\ell .
$$
$\alpha^{[1]}$ 分别在三处 $P$ 插入一次 $\mathcal D^{(0)}$。Wick 展开按速率积分，所有重率都允许。令 $\mathcal E_n(\mathbf q,t)$ 是 n 个单指数函数的时间卷积。卷积单纯形上指数积分的 Taylor 交错上下端为
$$
 \frac{\mathcal E_n(\mathbf q,t)}{t}
 =\sum_{m\ge0} (-1)^m h_m(\mathbf q)\,\frac{t^{m+n-2}}{(m+n-1)!},
$$
$h_m$ 是完全齐次对称多项式。25、26 阶按奇偶分别给下、上端。零插入的时间因子是 $\mathcal E_2(Q(M),Q(E_0);s)/s$ 乘 $(e^{-Q(J)t}-1)/t$，其中 $Q(M)$ 表示总速率。前两臂插入时前因子增加一条速率，第三臂插入时后因子变为 $\mathcal E_2(Q(J),Q(J');t)/t$，前因子改用新并入的单项。原点用这些因子的精确极限。

实场复模下 $\mathrm dB_{-i,-j}=2g(k_i-k_j)y_{i+j}$，$k_i=9|i|^2$，球外取零。OU 逆在高斯内积下自伴。于是 $\gamma\mathcal Q(M\,\mathrm dE_0)$ 可逐次选择 $i\in M,j\in E_0$，以
$$
 \frac{2g(k_i-k_j)}{Q_i+Q_j+Q_{i+j}}\,
 \gamma\left[y_{i+j}\prod_{\ell\text{ 未选}}y_\ell\right]
$$
求和。有序选择按重复次数计。静态部分 $\gamma S$ 则先将原四腿中 $i,j$ 换成 $i+j$，除 $q_\Sigma$ 后对三腿再作标量逆和一次 D。

对 $\gamma$ 的这一个系数，线性和三次顶点由奇偶性消去。常数只作用在零模，原外腿没有。二次顶点为 $-.02\cdot9p\cdot l-.824/2$，$p+l=k$。一次替换后共有五腿。若 Wick 收缩不为零，至少一个新腿与一条未替换原腿反向。原因是除了旋度所用的两腿和另一个配对腿，剩余两腿必须互为相反，原腿间无反向，新腿相反又要求 $k=0$。插入前后产生的 OU 收缩也满足同一条件。故只需枚举 $p=-j,l=k+j$，j 遍历其余外腿并对同一动量对去重。该删减只用于比较律平均，不能用于 $\mu$。

## 数值

单位 $10^{-6}$。各行按有限值减原点定向。运行仓库根目录下的 python -B -X utf8 goal03_dynamic/triangle2/finite.py，输出比对 [finite.json](finite.json)。不需样本或轨迹。

|位置|原点|有限帧距|差|
|---|---:|---:|---:|
|静态律|−17.676834|−17.570502|+0.106332|
|回溯二形式|34.486882|34.066378|−0.420504|
|微分臂|0|0.388535|+0.388535|
|外层标量臂|0|0.224723|+0.224723|
|末端增量|24.483729|24.993995|+0.510266|
|总计|41.293777|42.103129|+0.809352|

有限传播三个插入的差合计 $1.1235240552292271\cdot10^{-6}$。三类总差在 $[8.0935156068228512,8.0935156068228513]\cdot10^{-7}$ 内，独立复现[原 H 的合计](../../TIRG_Goal_03_Sigma.md)。三类各自的大小和符号依赖参考生成元。该系数没有定出有限相互作用的符号。
