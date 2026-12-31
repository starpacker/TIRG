# 只用生成元系数的联合有号响应上下界

对照[主线 R116](https://github.com/starpacker/TIRG/blob/200ac43962dae65b4bf9b95ed1f93533788ba455/final_20261231/ROUND_116_JOINT_SCHUR_MULTIPLE_WARDS/REPORT_ZH.md)。原三维 M1、尖球、零场、$0\le\beta=-\tau\le.234$、$a=.18\sqrt3$。固定任意原盒 $R$，$V=R^3$，$D=1/V$。以下所有有限维问题都使用原漂移 $b$ 和原生成元 $L=b\cdot\partial+D\Delta_X$。结论是固定盒上收敛的解析判据，没有获得体积一致的收敛次数。

**定理。** 对任意有限组多项式漂移方向 $B_i$，包括
$$
 B_F=e_0,\qquad B_a=P|\nabla X|^2,\qquad B_\tau=-X,
$$
存在仅依赖原生成元、这些多项式和[显式常数](POINCARE_ZH.md)的嵌套半正定规划。对每个固定盒，其可行的响应向量外包收缩到
$$
 R_i=E_\mu\langle B_i,\partial\psi\rangle,\qquad
 -L\psi=q-E_\mu q,\quad q=\int X .
$$
任何实线性组合都有单调收敛的上下界。输入不需要真实密度、得分、Stein 核、任何逆算子或实测动态时钟。存在不等于低阶可用。特别是本证明没有假定低阶矩闭合。

## 1. 有限矩阵

取 $n=N/V$，N 为真实实模维数，$Z=\|X\|^2$。取 $d\ge 2+\max_i\deg B_i$。未知量为线性矩泛函 $M$（至 $2d$ 次）、有号泛函 $Y_i$（至 d 次）。令 $v_d$ 为实坐标中所有至 d 次单项式列，$H=M[v_d v_d^T]$，$U_{ji}=Y_i[(v_d)_j]$，$G_{ij}=M[B_i\cdot B_j]$。取 $P_*$ 或任意固定的较大显式外包。施加
$$
 M[1]=1,\qquad Y_i[1]=0,\qquad
 \begin{pmatrix} H&U\\ U^T&V P_* G\end{pmatrix}\succeq0.       \tag{1}
$$
对所有相应单项式 p 添加
$$
 M[Lp]=0\quad(\deg p\le2d-2),\qquad
 Y_i[Lp]=-M[B_i\cdot\partial p]\quad(\deg p\le d-2).           \tag{2}
$$
目标是 $Y_i[q]$，或同一规划中若干此类量的指定线性组合。还可加入以下显式上界。令 $m_k=M[Z^k]$，
$$
 m_1\le 9\beta+\sqrt{81\beta^2+18n},\qquad
 m_{k+1}\le 18(\beta m_k+(n+2D(k-1))m_{k-1}),\quad 1\le k<d.    \tag{3}
$$
若要连同 $\chi=V(M[q^2]-M[q]^2)$ 报告，可各自严格包围前两矩，再用区间算术。没有把平方当作线性约束。

## 2. 为什么真实值必在其中

对任意中心化 $g\in L^2(\mu)$，令 $p=(-L)^{-1}g$。由稳态平方和 (1) 所用的真实 Poincaré 界，
$$
 D E\|\partial p\|^2=E[p g]
   \le\sqrt{D P_* E\|\partial p\|^2}\ \|g\|_2,\qquad
 E\|\partial p\|^2\le V P_* E g^2 .
$$
所以 $Y_i[g]=E[B_i\cdot\partial p]$ 对任意 g 先去均值后有界，满足 $Y_i[1]=0$。对 $g=Lp$ 取逆给 $-p+Ep$，因此 (2) 的符号为负。把任意实线性组合 $\sum c_i B_i$ 代入 Cauchy 就得 (1) 的联合矩阵，不要求 H 可逆。真实 M 取稳态期望即可。

空间分部给 $a\int X|\nabla X|^2\le(\int X^4-Z^2)/18+(9a^2/8)\int|\nabla X|^2$，从而 $\langle X,b\rangle\le\beta Z-Z^2/18$。对 $L Z^k$ 作稳态平均给出 (3)，首式由 $m_1^2\le m_2$。有限盒多项式矩与分部见[真实尾部](../fixed_test/CONDITIONAL_OBSTRUCTION_ZH.md)。

## 3. 固定盒收敛证明

每一级的投影包含下一层。对固定 R，(3) 蕴含 $m_k\le C_R^k k!$，例如取 $C_R\ge 2+18(\beta+n+2D)+9\beta+\sqrt{81\beta^2+18n}$ 直接归纳。$Z^k$ 的单项式平方展开及 H 半正定控制每个单项式的二次矩，其余混合矩用 Cauchy。由 (1) 同样控制 $Y_i$。故每层集合紧，任意逐阶可行点列均有全阶矩收敛的对角子列。以下考察任意极限。

先证明极限 M 必是一个真概率。对 $t\in\mathbb R^N$ 展开 $\varphi(t)=M[e^{it\cdot X}]$ 的幂级数。上述阶乘界使指数的 Taylor 级数在 M 给出的二范数中绝对收敛，在复紧集上也一致，因为第 k 项范数至多 $(\sqrt{C_R}|t|)^k/\sqrt{k!}$。这里 $(t\cdot X)^{2k}\le |t|^{2k}Z^k$ 的差本身为平方和。双重展开给 $\varphi(t-s)$ 为这两个向量的 Gram 元。因此 $\varphi$ 连续正定且 $\varphi(0)=1$。由 Bochner 定理得到概率测度。对每个坐标的 $[2\sin(hX_i/2)/h]^{2k}$ 取期望，再由指数展开和 Fatou 可知每阶矩有限，微分特征函数还原所有混合矩。该概率满足 $E e^{\epsilon Z}<\infty$，其中 $\epsilon<C_R^{-1}$。

再证明唯一性。对光滑紧支撑函数 $\phi$，其梯度、Hessian 和函数本身可在带固定任意多项式权的 $L^2(M)$ 中由同一列多项式逼近。先对 Fourier 反演截频并作有限和，任意固定阶导数由快速衰减及支配收敛控制，再对有限和的指数函数取 Taylor 多项式，因有高斯尾，带权范数依然收敛。因此 $M[L\phi]=0$。有限维原漂移局部光滑且非爆炸，这个弱稳态等式给出实际不变律。具体可用 $\phi$ 的 $P_t\phi$ 带半径截断作测试，有限 t 时 $P_t\phi$ 和一阶梯度有界（共同度量），$LP_t\phi=P_t L\phi$ 有界，截断产生的漂移和导数项由尾部控制。于是 $M[P_t\phi]$ 不随 t 改变。真实椭圆过程不变律唯一，故 $M=\mu$。

最后，(1) 保证极限 $Y_i$ 可连续延拓到 $L^2(\mu)$。在 (2) 中，$Lp$ 的闭包为全部中心化二范数空间。证明时先取光滑紧支撑 f，
$$
 p_T=\int_0^T P_t f\,dt,\qquad Lp_T=P_T f-f\to Ef-f .
$$
固定 T 先截断空间再按上一段作多项式逼近，同时控制 $Lp_T$ 和梯度。时间极限由固定盒 Poincaré 与方差耗散成立。因此 (2) 和 $Y_i[1]=0$ 唯一确定极限，恰为第 2 节真实响应。所有极限相同，故有限层目标上下界收敛。使用有理向外舍入时应逐级收紧误差，不能把未核验的浮点优化器输出当作证明。

## 4. 实际误差和限制

对任意试探多项式 p 还有直接的有限阶证书。写 $r=q+Lp$，则
$$
 |R_i-E[B_i\cdot\partial p]|^2
       \le V P_* E\|B_i\|^2\operatorname{Var}(r).                  \tag{4}
$$
对 $A-\sigma X$ 应在平方前先合并 B。两端都是静态矩，可只用 (1)–(3) 的 M 部分外包。真实反对称流的贡献留在 L 中。所有 p 的极限都取同一原物理盒。

有限阶约束随盒长和次数快速增长，$P_*$ 在固定深负点仍可能指数大。可利用平移及立方对称性减少单项式，仍不保证有体积一致的低阶证书。未对真实大盒宣告数值收敛，未新增积分，未访问确认集。本方法使未知投影矩阵从输入中消失，尚未证明原极限中目标严格为正。

