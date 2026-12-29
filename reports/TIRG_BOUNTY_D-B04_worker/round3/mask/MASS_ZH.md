# D-B04　快速弛豫区内，未中心化回返的主项和两相机的抵消

**在同批 FIXED_MASS_ZH.md 的充分大固定正质量区，原掩码下 A、B 各自的 $c\pm a$ 两线未中心化回返均严格为正。归一到各自的低功率以后，两相机的共同主项精确相消。** 这一次包括全部四荷交叉、均值项和整条非零内带。不需要 JOINT_ZH.md 第五节的强制响应阈值。质量区不同，不能向原临界窗外推。特别是方向标记平方在这个快速弛豫区可能太小，不能默认为满足本文的低权条件。

## 1　结果

沿 JOINT_ZH.md 第 1 节的 $X,\tau,V,\tilde g,j_i,k_i,r_i,d_i^R,m_{\rm abs,R},T_R,P_*$，此处 $\delta=\tau^{-1/2}$ 充分小且固定。在任一驱动臂的连续真实不变态上 $X=\sqrt R\,\delta u$，$u$ 服从 FIXED_MASS_ZH.md 式 (1)。用 $S_x=V E|\hat u_x|^2$ 仅指 $x\ne0$。取立方对称的确定频集 $\mathcal P\subset B_R\setminus\{0\}$，包含 $R-12\le|x|\le R$。内半径可以保持原薄壳、取任意固定比例、缩至常数或包含所有非零频率。式 (1) 中的 $H$ 和 $I_z$ 相应使用 $\mathcal P$。两相机使用同一 $\mathcal P,m_R$。

写 $L_i=X_{r_i}$，$P_d=\frac12 \sum_i d_i E[W |L_i|^2]$。原系数 $d_i=1$ 时 $P_d=P_*$。定义
$$
 M_R(j)=\frac{\delta^2}{R^2 m_{\rm abs,R}}
 \sum_{x\in\mathcal P} 1_{x-j\in B_R} f_{x,j} S_x,\qquad
 \mu_R=M_R(c_A)-M_R(a).
$$
仅差有统一上界。对 $0\le W\le1$，设 $P_*>0$，$b_R=2+\log_+(\delta^2/(R^2P_*))$。下证
$$
 \boxed{\quad T_R(HH^*)=\mu_R P_d
 + O\left(\delta^2 P_*
 \left[\frac{\sqrt{b_R}}{R}+\frac{b_R}{R^2}\right]\right),\qquad
 \mu_R=\pi_{\rm circ}\delta^2(\sqrt5-1)+O(\delta^4+\delta^2/R).\quad}
 \tag{1}
$$
$W$ 可依赖实际轨迹、探测噪声、放映顺序及任意额外历史。有限幂下端时第一项误差相对为 $O(\sqrt{\log R}/R)$。更一般只要 $b_R=o(R^2)$，原系数和 JOINT_ZH.md 的两种正 Hodge 比例均给严格正下端。尤其原系数下
$$
 \left|\frac{T_{R,A}}{P_{*,A}}-\frac{T_{R,B}}{P_{*,B}}\right|
 \ \le\ C\delta^2\big(\sqrt b/R+b/R^2\big),\qquad b=\max(b_{R,A},b_{R,B}).
 \tag{2}
$$
此处甚至允许两台相机使用完全不同的权。两个驱动号由 $u\mapsto-u$ 变换对应，不影响 $\mu_R$。恢复原外因子 $m_{\rm abs,R}/1250$ 时等式两侧同乘。未归一时保留 $\mu_R(P_{d,A}-P_{d,B})$，不能把不同低功率判成相等。

## 2　把非中心化、内带和跨线同时放入二次型

对 $y=x+r_l-r_i$，令
$$
 G_{il}=\sum_{x,y\in\mathcal P:\ y=x+r_l-r_i}
       d_i^R(x-r_i)\,X_x\bar X_y .
$$
则 $T_R(HH^*)=\tfrac12\Re \sum_{i,l}E[W\bar L_i L_l G_{il}]$。给定包含低荷与 $W$ 的信息，$HH^*$ 可等效换为 $C^\pi+mm^*$。下文只对两者的**总和**取平均。任意真实权都留在原位置。

四荷互异。平移不变性严格给 $EG_{il}=0$ 当 $i\ne l$，而 $EG_{ii}=d_i[M_R(j_i)-M_R(k_i)]$。$S_x$ 具有立方对称性，$f_{x,j}$ 仅依赖长度和内积，故 $M_R$ 在每一立方轨道上是常数。所有 $j_i$ 同轨道，所有 $k_i$ 也同轨道，从而 $EG_{ii}=d_i\mu_R$。这里只对**已拆开的一项**变换坐标。整体变换 $(c_A,a)$ 并不能同时得到 $(c_B,a)$，也没有将 $r_i$ 或 $W$ 旋转。

还须控制权与 $G_{il}$ 的相关性。将 $G_{il}$ 写作 $R\delta^2$ 乘 $\hat u$ 的二次型，其矩阵 $K$ 每行列至多一个元素。对固定 $j,k$ 有
$$
 \|K\|_{\rm op}\le C,\quad \|K\|_{\rm HS}^2\le C R^2.
 \tag{3}
$$
事实上
$$
 f_{x,j}=\frac{-|x|^2+2x\cdot j}{|x|^2-x\cdot j+|j|^2+m_R/6}.
$$
分母至少为 $(|x|^2+|j|^2)/2$。在 $|x|\le R-12$，两掩码均为一，$f_{x,j}-f_{x,k}=O(1/|x|)$。由按整数径向壳计数，内带的平方和仅 $O(R)$，外壳 $O(R^2)$。$0\le m_R=O(R^2)$ 足以保证 $m_{\rm abs,R}$ 有正下端。


## 3　带稀有权的浓缩

记 $[Y]_p=(E|Y|^p)^{1/p}$。由同批 FIXED_MASS_ZH.md 第 2 节，稳态作为两侧噪声的函数，其一阶 Cameron–Martin 导数在二范上的算子范数至多 $C/\sqrt V$。对 $p\ge2$ 和光滑 $F(u)$，有
$$
 [F-EF]_p\ \le\ C\sqrt{p/V}\ [\|\nabla_u F\|]_p .
 \tag{4}
$$
沿两份独立同分布高斯噪声之间的四分之一圆积分，角速度与当前位置独立，条件下方向导数的 $p$ 范至多为 $C\sqrt p$ 乘噪声梯度范，再用链式法则。系数不依赖 $p$，所需仅为全场收缩，无需对无限多个 $p$ 施加小 $\delta$ 条件。可由有限窗柱逼近或对两噪声的插值直接取极限。

对 $\|K\hat u\|$ 用 (4) 时其均值至多为 $C\|K\|_{\rm HS}/\sqrt V$，因为 $K$ 的零频列为零，稳态在所有非零频率均值为零，且协方差作为算子由 (4) 的线性测试给出。其 Lipschitz 常数至多 $\|K\|_{\rm op}$。同理适用于 $K^*$。再对二次型用 (4)，复数分实虚部，得到
$$
 [G_{il}-EG_{il}]_p
 \le C R\delta^2\frac{\sqrt p}{V}
        \big(\|K\|_{\rm HS}+\sqrt p\|K\|_{\rm op}\big)
 \le C\delta^2\left(\frac{\sqrt p}{R}+\frac{p}{R^2}\right).
 \tag{5}
$$
$K$ 在实场子空间上的压缩只减小算子范数。即使 $x,y$ 与某个 $r_i$ 重合，(5) 也是对整个二次型的估计。

取 $A=W(|L_1|^2+|L_2|^2)$，有 $W|\bar L_i L_l|\le A$，$[A]_1=P_*$，且由 (4) 的单频测试 $[A]_2\le C\delta^2/R^2$。故插值给
$$
 [A]_{p/(p-1)}\le P_*\left(\frac{C\delta^2}{R^2P_*}\right)^{2/p}.
$$
取 $p=b_R$ 后括号的幂一致有界。与 (5) 用 Hölder，逐项相加即得 (1) 第一个断言。整个估计不把 $W$ 与高频分离成独立变量，也没有假设 $EG_{il}=0$ 就能推出带权非对角等于零。

## 4　确定主项，保留真实非恒定乘子

先说明对所有非零 $x\in B_R$ 有 $S_x=1+O(\delta^2)$，常数与 $x,R$ 无关。令
$$
 F=a_{\rm act}\delta^3\Pi |Du|^2-c_{\rm cub}\delta^4\Pi u^3
$$
为 FIXED_MASS_ZH.md 式 (1) 的非线性两项。点值的中心四阶矩由 (4) 和带限评价范数 $O(\sqrt V)$ 一致控制。均值由平移不变与 $E\|u\|^2\le C$ 控制，后二范界来自收缩与 Itô 公式。因而 $E\int|u|^4\le C$。对 $\hat F_x$ 的单位变分 $w$，用 $\|Dw\|\le1$ 得
$$
 |\partial_w\hat F_x|\le C\delta^3(\|Du\|+\|u\|_4^2).
$$
应用 (4) 和平移不变得到 $[\hat F_x]_2\le C\delta^3/\sqrt V$。单频稳态二矩方程
$$
 (1+9\delta^2 |x|^2/R^2)S_x=1+V\Re E[\bar{\hat u}_x\hat F_x]
$$
的末项为 $O(\delta^3)$，因 $S_x$ 已有统一上界。

在 $|x|\le R-12$ 上写 $t=|x|^2,\ \lambda=m_R/6,\ v=x\cdot j,\ b=|j|^2$。直接相加得
$$
 \frac{f_{x,j}+f_{-x,j}}2=
 \frac{-t(t+b+\lambda)+2v^2}{(t+b+\lambda)^2-v^2}
 =-\frac{t}{t+\lambda}+O(1/t).
 \tag{6}
$$
其中 $|v|\le(t+b)/2$，$v^2\le tb$，余项一致。$S_x=S_{-x}$，两掩码均为一，首项在 $j,k$ 相减时消去。$\sum_{0<|x|\le R}|x|^{-2}=O(R)$，所以全部内带的有号均值只付 $O(\delta^2/R)$。这一步去掉了绝对值和会保留的同阶项。

在外壳上 $f_{x,j}=-m_{\rm abs,R}+O(R^{-1})$，点数 $O(R^2)$。于是
$$
 \mu_R=\frac{\delta^2}{R^2}\sum_{x\in B_R}
 \big[1_{x-c_A\notin B_R}-1_{x-a\notin B_R}\big]
 +O(\delta^4+\delta^2/R).
$$
对固定整数 $j=mj_0$，$j_0$ 本原，沿 $j_0$ 的平行格线投到垂直平面，得到余体积 $1/|j_0|$ 的二维格。投影半径 $R$ 内格点数为 $\pi_{\rm circ}R^2|j_0|+O(R)$，可用固定基本平行四边形包围圆周。半径 $R-1$ 内每条线有至少 $m$ 个球内格点，每条贡献 $m$，余下 $O(R)$ 条至多贡献 $m$。故损失量为 $\pi_{\rm circ}|j|R^2+O(R)$，得到 (1) 的第二个断言。立方轨道相消 (2) 用的是有限 $R$ 的精确 $\mu_R$，不遗留 $O(\delta^4)$ 差。

## 5　边界

同一证明适用于任意固定有限组两两不同的非零荷，假设外壳宽度超过所有固定 $|j|,|k|$，低权使用相应的总功率。对应的对角系数是 $\pi_{\rm circ}\delta^2(|j|-|k|)+O(\delta^4+\delta^2/R)$。若不同分解具有同一个荷，必须先在同荷内合并，不能把等频交叉当零。若另有 $N$ 条只作为内列的不同荷，则 (5) 对各列统一，但相加时按 Cauchy 至少在此证明中要付 $\sqrt N$ 乘相应低功率范数，不能据此覆盖广播到全体 $O(R^3)$ 条内荷的情况。

本文的内带是同一真实二次型中 $x,y$ 均进入 $\mathcal P$ 的延伸。没有把另一内掩码下的势 Hessian 逆替换为该二次型。零频不在 $\mathcal P$ 内，真实主动的零频均值不能忽略。若仅 $W$ 有有限幂质量下端，沿 LINE_ZH.md 式 (3) 还需核对可见荷读出代价。对方向标记在快速弛豫区的指数小权，本文 (1) 只给绝对误差公式，不能声称严格正的相对下界。这里没有判定原临界族的 $J^2$ 与 $Jp$ 之比或开 Gate D。没有生成新轨迹或使用确认集。

