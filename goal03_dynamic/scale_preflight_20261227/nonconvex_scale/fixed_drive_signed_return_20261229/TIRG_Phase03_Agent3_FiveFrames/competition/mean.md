# 条件均值回返与原非恒定乘子

以下使用 [两线合并文](README.md) 的模型、真实权、壳和功率下端。$m_x=E[X_x\mid\mathcal A]$ 是工程壳均值。$m_R$ 仍指参照精度而非某一 Fourier 分量。原球指示为 $I$。对 $r=j'+k', x=z+r$ 定义

$$
\begin{aligned}
 f_{x,d}&=\frac{-18|x|^2+36 x\cdot d}
 {18|x|^2+3m_R-18x\cdot d+18|d|^2},\\
 D^f_r(z)&=I(x-j') f_{x,j'}-I(x-k') f_{x,k'} .
\end{aligned}
$$

## 1　内部共线块含全部均值仍为正

取 $j=2b,k=b,q=3b$，**只取** $\mathcal Q=\{q,-q\}$，$P_W=E[W|X_q|^2]$，$r=-q$ 时 $j',k'$ 同时取负。$T_W,T_W^f$ 的 $1/2$ 不变。此为原 A 四腿内部荷 $2b=a+c_A$ 的回返子项，没有新增探测器。质量窗 $\tau\ge-1$ 下有

$$
 \liminf_R \frac{1250\,\alpha}{\pi_{\rm circ}m_{\rm abs}P_W}
   \left[2u_R g_R^2 T_W^f(C^\pi+mm^*)\right]\ge .887783 .
 \tag{3}
$$

协作者 [LINE 第 5 节](https://github.com/starpacker/TIRG/blob/f6c6492179118655f0382ef18353f1039dac689d/reports/TIRG_BOUNTY_D-B04_worker/LINE_ZH.md) 给出常数掩码对 $mm^*$ 的正号。直接用 $D^f-m_{\rm abs}D=O(R^{-1})$ 与径向尾只能得 $O(P_W)$ 误差。这里把误差的负部降为 $O(P_W/R)$。

先看中心部分。实场共轭关系允许取 $r=q$ 行而去掉 $1/2$。记 $D(x)=I(x-b)-I(x-2b)$，由球凸性 $D(x)\ge0$。若 $l=-q$，$x-6b$ 也在球内，故 $D(x)=0$。对角 $D=1$ 的格点数除以 $\pi_{\rm circ} R^2$ 趋于 $|2b|-|b|=\sqrt2$。用两线文式 (1) 的单位坐标投影和，$\rho=1$，得 $\sqrt2 G(1,0)>.887783$，见 [check.py](check.py)。中心块的乘子误差为 $O(P_W/R)$。

对 $mm^*$，令 $A_x=18|x|^2+3m_R,\ f_{0,x}=-18|x|^2/A_x$。在固定壳内对固定 $d$ 一致有

$$
 f_{x,d}=f_{0,x}+B_x x\cdot d+O(R^{-2}),
 \quad B_x=(36+18f_{0,x})/A_x>0,\quad B_x=O(R^{-2}).
$$

且 $f_{0,x}=-m_{\rm abs}+O(R^{-1})$。若 $|y|=|x|+O(1)$ 则 $B_x-B_y=O(R^{-3})$。

**对角。** $l=q$ 时配对 $x,-x$，因 $|m_{-x}|^2=|m_x|^2$ 可对系数取平均。若至少一端 $D=1$，该端系数为 $m_{\rm abs}+O(R^{-1})$，另一端即使 $D=0$ 也至多损失 $O(R^{-1})$，总和非负。若两端 $D=0$，在每端两个掩码或同为 1 或同为 0。两端都保留时奇项抵消，均不保留时为零。只在 $x$ 端保留时，$x+b$ 在球外而 $x-b$ 在球内，故 $x\cdot b>0$。留下的 $B_x x\cdot b$ 非负。对 $-x$ 端同理。因此配对后的负部至多 $O(R^{-2})$。

**交叉。** $l=-q$ 时 $x'=2q-x$ 与 $x$ 同在壳内，配对是壳交集上的对合。
$m_x\bar m_{x-2q}=m_xm_{x'}$ 不变。凸性确保两端各自两个掩码均保留。故两端系数和为
$$
 B_x x\cdot b+B_{x'}x'\cdot b+O(R^{-2})=O(R^{-2}).
$$
这里必须按 $x'$ 配对，单用 $x\mapsto-x$ 不能同时保留交叉列。

合起来
$$
 T_W^f(mm^*)\ge
 -C R^{-2}E[W|X_q|^2\|m\|^2]\ge -C'P_W/R .
$$
最后一步用 Jensen 和 $W|X_q|^2$ 的 $\mathcal A$ 可测性换回真实场，$\|PX\|^2\le R Z$，再用径向尾及 $P_W$ 有限幂下端。恢复两处低腿和两个驱动的 $2u_Rg_R^2=1/1250$ 即得 (3)。

## 2　实际非共线两线的均值负部只需一个方向

回到两线文各列的四个荷。对每个块用列
$u=(X_r)_{r\in\mathcal Q_z},\ v=(D_r^f(z) X_r)_{r\in\mathcal Q_z}$，仅取壳上有效指标，$m_z^{\rm vec}=(m_{z+r})_r$。两向量内积必实。定义

$$
 n_z^-=\tfrac12(\|u\|\|v\|-\langle u,v\rangle),\qquad
 e_z^-=\frac{v/\|v\|-u/\|u\|}{\|v/\|v\|-u/\|u\|\|}.
$$

若 $n_z^-=0$ 则相关项置零。正部以两处减号改加号。由二阶矩阵的精确分解

$$
 T_W^f(mm^*)=\tfrac12 E\left[ W\sum_z
 \left(n_z^+|\langle e_z^+,m_z^{\rm vec}\rangle|^2-
 n_z^-|\langle e_z^-,m_z^{\rm vec}\rangle|^2\right)\right].
$$

因此对主表正格 $\gamma$，只需
$$
 \limsup_R\frac{\alpha E[W\sum_z n_z^-|\langle e_z^-,m_z^{\rm vec}\rangle|^2]}
 {2\pi_{\rm circ}m_{\rm abs}P_W}<\gamma
 \tag{4}
$$
即可把该格正号转给整个未中心化四荷子和。也可先减去正部再比较。此处 $n_z^\pm$ 已含原非恒定系数和各行不同的两处掩码，壳内没有表面损失的块也照算。仅用中心化后验的方向估计控制不到 (4)。

**为什么不能逐路径丢掉负部。** 取正整数 $R,n$ 使 $R^2-5n^2=9$，可取 $R+n\sqrt5=3(9+4\sqrt5)^t$。对 $j=c_A,c_B$ 分别取 $x=(2n,-n,0),(n,-2n,0)$，$k=a$。则 $x\cdot j=0,\ x\cdot a\ge n$，故 $x\pm j$、$x-a$ 在球内而 $x+a$ 在球外。仅令 $m_{\pm x}$ 和 $X_{\pm(j+a)}$ 非零，交叉列因固定平移接不到另一高频而消失。$x,-x$ 的系数和为 $-m_{\rm abs}+O(R^{-1})$，严格负。检查脚本还对两台相机各六个整数对在 $m_R=1$ 上用有理数验证。这个例子检验了掩码矩阵的不定性，没有构造真实稳态的均值分布，更不能充当 M1 的物理反证。

式 (3) 不包含内部荷 $3b$ 向 $b$ 或其他线的反馈。(4) 仍是实际低历史间均值的充分条件。固定薄壳真实协方差中保留所有内部散射，但未控制另一种相对掩码的宽带完整逆、实际时间核或 $J_B/p_B$ 的独立标定。
