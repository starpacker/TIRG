# 比较密度的四顶点估计和两个加强的曲率界

沿用邻包 TIRG_Phase03_Agent3_FixedGap/gap/curvature.md 第 3 节的比较高斯 $\gamma$。$\Sigma=\sum_i1/q_i,\ q_i=K_i+5/2,\ d=\Sigma/2-3/2>0$。令
$$
 W=\int\left(\frac{:\phi^4:}{24}+\frac d2:\phi^2:\right),\qquad
 C=27/8+\Sigma^2/8-3\Sigma/4.
$$
$W$ 在高斯均值处中心化。由 $\int\phi^4\ge(\int\phi^2)^2$，有 $W\ge-C$。写 $m_n=\gamma W^n$。本包把三、四矩也计入，得到
$$
 Z=\gamma e^{-W}>1.01458,\quad \rho=e^{-W}/Z<9.526,\qquad
 \gamma(\rho-1)^2<.09441,\qquad \gamma\rho^4<11.711.
$$

## 复算

令 $s(i)=1_{i\in B_3}/q_i$，$S_k=s^{*k}$，$S_0$ 是原点单位质量。为计算 $m_n$，在四个有标号的顶点上枚举六条边的重数 $e_{ij}\in\{0,\ldots,4\}$。前 $n$ 个顶点度数为 2 或 4，余下为零。Wick 规则不许自环。每个重数配置有 $\prod_i \deg(i)!/\prod_{i<j}e_{ij}!$ 个配对。与势中阶乘抵消后，权重为 $d^{\#\{\deg=2\}}/\prod e_{ij}!$。每条边贡献协方差核的幂，空间积分要求各顶点的 Fourier 指标守恒。给边 01、02、12 赋总荷 $x,y,z$，余下三条边由守恒唯一确定。总贡献是此权重乘
$$
 \sum_{x,y,z} S_{e_{01}}(x)S_{e_{02}}(y)S_{e_{03}}(x+y)
 S_{e_{12}}(z)S_{e_{13}}(x-z)S_{e_{23}}(y+z).
$$
可置换四顶点选择最小枚举，并按立方群归并 $x$。所有项非负，故把每个 $s(i)$ 乘 $10^9$ 后下取整，或再加一，即可作上下端。density.py 给
$m_2<.036195,\ .02108195<m_3<.02108197,\ m_4<.035138$。

对 $a=2,4$，由四阶积分余项的单调性，
$$
 \gamma e^{-aW}\le 1+\frac{a^2m_2}{2}-\frac{a^3m_3}6
 +m_4\frac{\exp(aC)-\sum_{j=0}^3(aC)^j/j!}{C^4}.
$$
$Z$ 使用 $1+m_2/2-m_3/6$ 下界。代码给正指数求和到 59 阶，剩余不超过第 60 项的两倍。所有比较在有理数上完成，打印值不作输入。

## 曲率

把上面的密度估计与 path/second.md 的 $\|\rho s\|_{2,\gamma}<42.3$ 一并代入前包式 (4)。若 $R=A u-P,\ B_0=V\cdot Du-Aw$，则
$$
 |\mu(sP)-\gamma B_0|\le\sqrt{.09441}\operatorname{sd}_\gamma B_0
 +42.3\operatorname{sd}_\gamma R.
$$
这是因为 $\mu s=0$ 且 $\mu(s Au)=\mu(V\cdot Du)$。对两个 $P$ 分别运行邻包的双重 Poisson 试探。首次筛选数从 155 提到 650，再加入零模三次字，第二次从 42 提到 160。有限子空间只用于选试探，残差在全部生成的 Wick 字上求和。第一项是单独三角，第二项是相机 A 的完整二阶曲率，多出 $36\Re X_b^2X_{-2b}$。

| $P$ | $R$ 的键数 | $4\mu(sP)$ 严格开区间 |
|---|---:|---:|
| $54\Re X_aX_eX_{-b}$ |657236|$(-2.631,-1.867)$|
| 两项之和 |671554|$(-2.837,-1.999)$|

第一行定价 contact.md 中的 $216 U$。第二行即 $f''(0)$，用于 path/bound.py 及 path/second.md。static_e.cpp 仍打印前包二阶矩粗值作为基线，实际两个费用使用本包常数。运行时打开断言，使用 IEEE binary64，禁止 fast-math 和乘加收缩。
