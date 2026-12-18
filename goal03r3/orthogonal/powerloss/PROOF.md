# 两个试探的二矩与制备零模

沿用原三复模读出、读出误差、真实门和 Gibbs 启动。A 功率差的涨落中，可以扣除原拒绝门实际排除的一部分。A 和 B 都可在第 48 步用零模分部和奇偶误差的联合约束。没有加入轨迹、确认数据或新的统计事件。这里的 A 仍只见制备效应，平稳过程中首末功率的期望相同。

## 1. 试探奇多项式的零模与高矩

用 [steep](../../visible/shift/steep.md) 的高斯参照 $\gamma$，精度 $K+g$，$g=2.67010586735269$，白化成实标准高斯 $Z$。试探在时刻 48 的奇一次加三次多项式为

$$
u=lZ_0+f,\qquad f=\tfrac16\sum T_{ijk}:Z_i Z_j Z_k: .
$$

原频率表示中的 Wick 系数非负，配对只连反向动量。见 [逐步系数](../../weakdual/trialprice.py)。写 $T_i=(T_{ijk})_{jk}$，$V=\sum_i T_i^2$。因 $T$ 全对称，$V_{ij}=\operatorname{tr}(T_iT_j)$，平移对称使其在实 Fourier 基对角。写 $\partial_0 f=\sum B_i(Z_i^2-1)$。$z=E_\gamma u^2=l^2+\operatorname{tr}V/6\in[.03137,.03138]$。

### 1.1 高斯分部

对任意正偶数 $p$，一阶和三阶混沌的生成元特征值分别为 1 和 3，故

$$
E_\gamma u^p=(p-1)E_\gamma[u^{p-2}(z+H_2+H_4)],
$$
$$
H_2=\sum_i c_i (Z_i^2-1),\quad c_i=(4l B_i+V_{ii})/3,\qquad
H_4=\frac1{12}\sum_{iabcd}T_{iab}T_{icd}:Z_aZ_bZ_cZ_d:.
$$

这就是 $\nabla(lZ_0+f/3)\cdot\nabla u$ 的 Wick 展开。$E H_2^4=3(2\sum c_i^2)^2+48\sum c_i^4$。令 $v_2=\operatorname{tr}V^2,\ r=\|V\|^2/v_2$。对四阶给出

$$
\|H_4\|_4\le(3+636 r)^{1/4}\sqrt{v_2/6}.
$$

证明如下。先去掉张量的除数 12。未对称化张量 $A_{abcd}=\sum_i T_{iab}T_{icd}$ 的 HS 范数平方是 $v_2$。在 $ab|cd$ 切分，算子范数等于 $\|V\|$。在交错切分，矩阵作用可写为 $X\mapsto\sum_i T_i X T_i$，与任意 $Y$ 的 HS 内积由 Cauchy 上包为 $(\sum_i\|T_iY\|_{\rm HS}^2\sum_i\|XT_i\|_{\rm HS}^2)^{1/2}\le\|V\|\|X\|_{\rm HS}\|Y\|_{\rm HS}$。在单腿对三腿切分，矩阵乘自身转置为 $\sum_{ij} V_{ij} T_iT_j\le\|V\| V$，因 $V$ 对角。所有切分的上下端对置换一致，对称化不增。于是任一切分的 Schatten 四次幂至多 $\|V\|^2 v_2$。用 [steep 的 Wick 四顶点计数](../../visible/shift/steep.md) 中的 $96+108+432=636$，所有乘积先用未归一 HS 和 Schatten 上端，最后除 $12^4$，得到所述结果。

在旧高斯矩上端 $M_p$ 上，令 $k=4(p-2)/3,\ t=2\lfloor k/2\rfloor,\ d=(k-t)/2$。用 Hölder 和矩的对数凸性更新，

$$
M_p\gets\min\left(M_p,(p-1)
\left[z M_{p-2}+(\|H_2\|_4+\|H_4\|_4)
      (M_t^{1-d}M_{t+2}^d)^{3/4}\right]\right).
$$

[p=6,8,10,12 的复算](moments_h2.py) 迭代 24 次。每一步单独有效，无须假设迭代收敛。

### 1.2 回 Gibbs 测度

令 $D=\log(d\pi/d\gamma)-E_\gamma\log(d\pi/d\gamma)=R S_2/2-U_4$，沿 [steep](../../visible/shift/steep.md) 的记号。$E_\gamma e^D\ge1$ 且 $\|e^D-1+U_4\|_2\le\eta+C d_4^2=\rho$。用 $u^p-E_\gamma u^p$ 与 $e^D-1$ 配对。由 Wick 符号保留 $E_\gamma[u^p U_4]$ 的纯零模下端 $B_p$，得

$$
E_\pi u^p\le x+\max\{0,\rho\sqrt{M_{2p}-x^2}-B_p\},\qquad x=E_\gamma u^p .
$$

程序验证相应表达式至 $M_p$ 递增，并验证右端余项在 $M_p$ 为正。对 $p=2$ 再单独去掉零模平方。$r=u^2-l^2 Z_0^2=2l Z_0 f+f^2$，其 Wick 配对仍有 $E_\gamma r U_4\ge0$。由 $E_\gamma Z_0^3 f=2B_0$，$E_\gamma Z_0^2 f^2=\operatorname{tr}V/6+4\sum B_i^2$，

$$
E_\pi u^2\le l^2 g\cdot.395551+\operatorname{tr}V/6+
\rho\sqrt{M_4-3l^4-2l^2(\operatorname{tr}V/6+4lB_0+4\sum B_i^2)} .
$$

这里对 $E_\gamma[e^D r]$ 整体使用正的上端再除以配分；$.395551$ 是 [023 递推](../readout/pair.py) 的零模二矩上端。下端用物理坐标的 $E_\pi G_0 u=E_\pi\partial_{X_0}u$。令 $W_{i,-i,0}$ 为未白化的有序 Wick 三次系数，$A_0$ 为一次系数，则

$$
E_\pi \partial_{X_0}u=A_0+3\sum_iW_{i,-i,0}
 \left(E_\pi |X_i|^2-(K_i+g)^{-1}\right)>.26789845 .
$$

逐项采用 $(K_i+1+3.36944/2)^{-1}$ 下端，再由 $E_\pi G_0^2\le 1+3.36944/2$ 得 $v=E_\pi u^2\ge l_2=.026732$。[结果](moments_h2.txt) 和[原八次矩](../../visible/shift/moments.py) 合用，记上端

$$
m_2=.037867,\quad m_4=.006400,\quad m_6=.004260,\quad m_8=.00587 .
$$

## 2. 共用制备误差

沿 [原窗口](../WINDOW.md)，辅助核 H 的第 48 步相对密度偶奇部为 $e,o$，第 48 至 64 步完整提议和门的偶似然为 $E_T$。沿用第 48 步加性试探 T4 的误差 $n_e^2+n_o^2\le N^2$。[radii.py](radii.py) 在 $n_e/N$ 的 128 个等宽子段上同时定价，每段对 $n_e$ 取右端、对 $n_o$ 用圆约束在左端的上包，绝不将两种误差当成独立事件。令 $a=1-z/2,\ \delta=.001375$，中间试探取 $e_0=1+(u^2-v)/2,\ o_0=u$。$\delta$ 沿用 T4 径向修正的二范。由 $E_\pi e=1$，有

$$
\begin{aligned}
\|e-1\|_2&\le q=n_e+\delta+\sqrt{a^2(m_4-l_2^2)/4+a(m_6-l_2^3)/24+(m_8-l_2^4)/576},\\
\|o\|_2&\le b=n_o+\sqrt{a^2m_2+a m_4/3+m_6/36},\\
\|e-e_0\|_2&\le d_e=n_e+\delta+\sqrt{(z/4)^2(m_4-l_2^2)+(m_8-l_2^4)/576},\\
\|o-u\|_2&\le d_o=n_o+\sqrt{m_6/36+z^2m_2/4-z l_2^2/6}.
\end{aligned}
$$

第一行先去均值，利用 $\operatorname{Cov}(u^2,u^4)\le m_6-l_2^3$。第三行交叉项非正，因为同一非负变量及其平方协方差非负。第四行保留负的四次项。

记 $C_t=\cosh(2t),S_t=\sinh(2t),D=.225$。沿 [被动钟](../../adjoint/power_window.md) 和 [可见投影](../WINDOW.md) 计算 $J(t),D_{\rm vis}(t)$，中间试探所需偶次矩用 $1+(u^2-l_2)/2$ 和 $u$ 的正系数上端。记 $\lambda=.564$。在每一子段可取

$$
\begin{aligned}
r^2 &= \min_t\left[C_t(1+q^2)-1+S_t b^2+
\left(\sqrt{2J(t)}+\sqrt{(C_D-C_t)d_e^2+(S_D-S_t)d_o^2}\right)^2\right],\\
\rho_{\rm vis}&=\min_t\sqrt{D_{\rm vis}(t)+2\lambda J(t)}
              +\sqrt{\lambda[(C_D-1)d_e^2+S_D d_o^2]}.
\end{aligned}
$$

第一式在 $.037$ 至 $.054$ 的表内千分位切点取小，第二式检查所有表内切点。两项分别上包 $\|E_T-1\|_2$ 和其创新在给定起点及第一壳噪声后的投影二范。

[B 的单侧价格](../stop/PROOF.md) 继承原 $1.07$ 铰点、$t=.043$ 和全部标量支持。此处原中间偶部 $\alpha=1+(u^2-c)/2,\ c=.042764$，所以 $E(e-\alpha)=(c-v)/2$。中心化范数仍由 $d_e$ 控制，$\alpha\le1+(u^2-l_2)/2$。沿原稿写 $A,B$ 为误差系数，$r_i$ 为六次多项式系数。把原稿的线性残差 $P d$ 写为 $(P-p)d+pd$，其中 $p=.025$ 对应代码 H.L0。因而正部半径 $s$ 可取

$$
\begin{aligned}
s^2={}&r_0+r_1 m_2+r_2m_4+r_3m_6+3.2 J(.043)
 +\max(A d_e^2+B d_o^2)\\
 &+\max_{x=l_2,m_2}\left[p(c-x)/2+A(c-x)^2/4+r_1(x-m_2)\right].
\end{aligned}
$$

第一最大值沿圆约束用 512 个子段，第二项因凸性取端点。取 [复算输入](radii.txt) 时，$q<.062229075,\ r<.112845052,\ \rho_{\rm vis}<.057284897,\ s<.091122561$。均未忽略初态律。

## 3. 两个原读出

[A 矩](price_a.py) 用 [JUMP](JUMP.md) 的 $\mu$、$\operatorname{Var}F$ 和 $ED^2$ 分别替换 [原共中点公式](../../pupil/audit/CENTERED.md) 的边端。原 $E F D^2$ 上端仍可用。$EF^2$ 两端直接由 $\operatorname{Var}F+\mu^2$ 得出，重算 $EF^3$ 下端和 $S=|X-hG/2|^2$ 的矩。三腿算术平均上，$E\overline F\,\overline D=4\mu/3$，因为同腿 $EFD=2\mu$、异腿由分部为 $\mu$，所以 $E(\overline S)^2$ 中一阶项是 $-8h\mu/3$。

从单步未门控二矩上端扣除 [拒绝下端](rejection.txt)，得到 $j_1<.000334608317$。在被动可逆谱上，沿 [十六步公式](../../adjoint/power.md) 得

$$
a=2v_F\{1-[1-j_1/(2v_F)]^{16}\}<.004567728268,
\qquad v_F=.007742365.
$$

其余按原共中点四矩计算。同一 $\alpha,c$ 内，所有费用按第 2 节的同一误差子段合计后取最大值，包括读出噪声。取 50 组确定性上端中的最小值时，$\alpha=.930,\ c=.080$。保留 $.000748$ 噪声和 $2.36^2\cdot3.26155\cdot10^{-8}$ 换核，得 [A 二矩](price_a.txt) 小于 $.005571753795$。

[B 矩](price_b.py) 沿用 [readout](../readout/PROOF.md) 的同一被动三角涨落、读出及换核。只换入第 2 节的 $r,s$。得 [B 二矩](price_b.txt) 小于 $6.328776923\cdot10^{-6}$。均值用原停钟下端乘 $.004$ 再扣原误差，脚本的停钟下端以除过 $.004$ 的单位给出。两者只用于原启动，时间步固定为 $.001$。

## 4. 复算

在本目录独立运行各解释器。给定参数是制备段第 0 至 47 步偶奇平方和除 64 再开方的上端和向下截取的停钟值。正式组合应传同一试验的全精度值。

    python -B -X utf8 check.py
    python -B -X utf8 single.py
    python -B -X utf8 rejection.py
    python -B -X utf8 moments_h2.py
    python -B -X utf8 radii.py .000122194020911 .000240310953896
    python -B -X utf8 price_a.py .000122194020911 .000240310953896
    python -B -X utf8 price_b.py .000122194020911 .000240310953896 .002029564305
    python -B -X utf8 sensitivity.py .0034384722 .0103871893

[符号检验](check.py) 使用 SymPy。在单个余弦正弦平面，令 $F=r^2/2$，势能为 $q F+F^2/4$。先按端点联合密度的定义展开，核对中点两个对数与功率跳跃恒等式。再以 $E F^{k+1}=2k E F^{k-1}-2q E F^k$ 对 $k\ge1$ 精确消去高次幂，逐个核对倾斜分部公式。另在三维白噪声多项式上直接算所有偶次矩，核对零模析出和四阶收缩。[回执](check.txt) 是独立模型上的代数核验，不参与 Gibbs 人群计价。

[sensitivity](sensitivity.py) 在 [固定试探诊断](../floor/PROOF.md) 中改用新的被动 $a$ 和给定两个参照上端，B 保留 $4.0672163873\cdot10^{-6}$。固定存档整数和，把抽样风险和尾部等所有可删除费用都去掉，公式给出的下端至多为 $3.895745\cdot10^{-8},5.038541\cdot10^{-5}$。对给定上端，$W_R$ 仍至少为 [22.04532](sensitivity.txt)。只能用于判断通过删除同类费用会改善多少。改变统计量、被动价格、上端、存档或计算表示后，无法直接沿用这一结论。

共同的抽样、截尾、初态及原始输入计算条件仍见 [下界风险](../../lower_fix/SOURCES.md)、[更正后的原始事件](../../source_fix/SOURCES.md)、[分段试验](../../timeblock/freeze.md)。以上仅比较离散相机总体区间，未外推到连续时间或三维临界指数。
