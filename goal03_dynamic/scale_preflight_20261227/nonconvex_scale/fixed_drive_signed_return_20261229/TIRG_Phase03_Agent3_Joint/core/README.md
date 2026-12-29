# 真实零时距斜率与原帧距的联合标量投影

保持 [上轮的原 123 自由度、零模平移、相机 A 与双线性配对](../../TIRG_Phase03_Agent3_Current/core/README.md)。$R=3,\ r=u=1$，
$F=X_{(1,0,0)}X_{(-1,-1,0)}^2,\ G=X_{(1,2,0)}$，
$f(t)=[g^2]\Re\mu_g(FP_t^g G-GP_t^g F)$。设 $h=1/250$。本轮区间为
$$
 .01529767<f'(0)<.06175417,\qquad
 .00700033<C_h<.03445410.                                         \tag{1}
$$
第一项是**真实导数**，已包含真实稳态分数、全部无散投影和相互作用。第二项是**一次插入后的有号部分**，不是整段真实传播。证据见 [有理数末步](certified.txt)。

## 1. 分解

令 $A$ 为真实被动正算子，$\delta$ 为 $\mu$ 的散度伴随，$B=V\cdot D$ 为平移后的主动扰动，$B_0=-DW\cdot D,\ B_1=B$，故被动生成元为 $-A_\gamma+B_0$。$s,\nu$ 为相对稳态密度的一、二阶系数，
$As=\delta V,\ A\nu=\delta(sV)$，$j_1=V-Ds,\ j_2=sV-D\nu$。上轮已证
$$
 \Psi_i=[g^i]\int_0^h(P_{h-t}^g F)D(P_t^g G)\,dt,\qquad
 \tfrac12 f(h)=\Re\mu(j_2\cdot\Psi_0+j_1\cdot\Psi_1).
$$
按 $A_\gamma$ 率 $r$ 分组，$\lambda_F=52.5,\lambda_G=47.5$。取
$$
 \begin{split}
 c_h&=(e^{-\lambda_G h}-e^{-\lambda_F h})/5,\\
 I(r)&=\int_{u,v\ge0,\ u+v\le h}
 e^{-\lambda_F u-rv-\lambda_G(h-u-v)}du\,dv,\\
 U_i&=\sum_r I(r)[(B_iF)_r DG-(B_i G)_r DF]/c_h,\qquad
 W_\gamma=FDG-19D(FG)/40 .
 \end{split}
$$
OU 两臂给 $c_h FDG$，分别在任一臂插入一次给 $c_h U_i$，这里允许相差一个梯度，因 $\delta j_k=0$。右臂的负号来自 $F DZ=D(FZ)-ZDF$。记
$$
 C(Y,Z)=\Re\mu(j_2\cdot Y+j_1\cdot Z).
$$
零时距用 $Y=W_\gamma,Z=0$ 得 $C=f'(0)/2$。原帧距用 $Y=W_\gamma+U_0,Z=U_1$ 得 $C=C_h$。精确剩余为
$$
 \boxed{ f(h)/(2c_h)=C_h+\Delta_h,\quad
 \Delta_h=C(\Psi_0/c_h-Y,\Psi_1/c_h-Z).}                        \tag{2}
$$
即使原五帧四时距全部消失，仍须有 $-.03445410<\Delta_h<-.00700033$。此处已将投影修正和第一层真实传播合在同一个区间内，不再欠上轮单独的静态修正。更高插入仍可能满足该负值条件。

## 2. 投影和稳态密度的有号消元

$\operatorname{av}$ 为完整标量的 48 元立方群平均，含反演。任取实不变压力多项式 $\varphi$，写
$$
 N=\operatorname{av}\delta Y-A\varphi,\quad
 H=\operatorname{av}(V\cdot Y-\delta Z)-B\varphi,\quad
 J=\operatorname{av}(V\cdot Z).
$$
因 $A\nu=\delta(sV)$，有 $\mu N=0$，且
$$
 C=\mu(J+sH-\nu N).
$$
$H$、$N$ 的减号必须一致。对实不变奇试探 $u$ 和偶试探 $v$ 令
$$
 R_1=H-Au,\quad R_2=J+Bu-Av-t_0,\quad t_0=\gamma(J+Bu-Av).
$$
真实分部积分给
$$
 C=t_0-\gamma(b_0N)+\mu(sR_1)+\mu R_2-[\mu(\nu N)-\gamma(b_0N)] .
$$
$b_0=b-\gamma b$ 取 [密度篇](../density/README.md) 的二阶试探。由该篇式 (1) 和 [上轮式 (3)](../../TIRG_Phase03_Agent3_Current/core/README.md) 得三个误差上端。设 $r_i=\|R_i\|_{2,\gamma}, d_i=\|\Pi_{\le5}R_i\|_{2,\gamma}$，
$$
\begin{split}
 E_1&=8.71d_1+1.92|\gamma(pWR_1)|+
 (1.92\cdot6.577+\sqrt{9.526}\,d_s)r_1,\\
 E_2&=.2d_2+.235r_2,\\
 E_\nu&=313\|N\|_{2,\gamma}+\min(2690H(N),402\operatorname{sd}_\gamma N).
\end{split}
$$
$d_s$ 为 $\|s-p\|_{2,\mu}$ 上端。使用密度篇第二节的 $\epsilon=h_0-A^{-1}g_0$ 和谱隙 1，可取
$$
 d_s=\sqrt{9.526}\left(.002182+\sqrt{.011^2+.289^2+.053^2}\right)
       +\sqrt{124.650}\cdot.028617<1.24 .
$$
$H(N)$ 只对高斯中心化残差取负一阶，第一项则明确加回高斯均值。原帧距三项分别低于 $.004793,.001144,.007792$。零时距三项分别低于 $.004063,.000959,.006594$。


## 3. 复算和高阶完整性

在本目录运行 bash replay.sh。需要同级前包 TIRG_Phase03_Agent3_Current、g++ C++17、Python、NumPy、SciPy，临时空间留 6 GB 以上。脚本依次生成两个问题，首列 $s_5$ 必须逐数相等。快速复核见上级 check.sh。原始区间记录分别为 [lag.txt](lag.txt) 和 [slope.txt](slope.txt)。显示为 13 或 14 位有效数字，末步沿用上轮相对 $10^{-10}$ 加绝对 $10^{-95}$ 外扩。[certify.py](certify.py) 的断言阈值留有数值复现裕量，(1) 引用的是本次区间本身。

1. [pair.cpp](pair.cpp) 把旧的 $V\cdot W_T$ 从联合源中扣去，加回 $V\cdot W_\gamma$，随后逐臂求 $V\cdot U_0,\delta U_0$。$\delta_\gamma$ 采用 Wick 产生，余项与 $DW$ 普通乘积。所有时间核用上轮 lag.cpp 的单纯形余项规则。零时距直接用 base、divergence，无 direct 项。
2. [pre.py](pre.py) 与 [rank.cpp](rank.cpp) 在原 2,304 个压力轨道上预解，按残差对高斯负一阶平方的贡献补入 2,400 个六阶及 4,000 个八阶。此排序和 GMRES 只产生试探，不参与证明的浮点精度假设。
3. [fullop.cpp](fullop.cpp) 按上轮整数截断规则同时生成 $-A$ 和 $B$。至八阶用每腿七位的键，九阶仍可放入 63 位。十阶总荷零，故用最高位标记并由排序后前九腿恢复末腿，比较键时前九腿相同已强迫第十腿相同。九、十阶均无收缩，分母 1500。十阶乘重数阶乘与稳定子时 $48\cdot10!<2^{31}$。其余带符号运算开溢出陷阱。
4. [couple.cpp](couple.cpp) 合并 $N,H$ 的所有输出。十阶 $N$ 按键先加再平方，取每个系数绝对上端，故输出下端只具非负性。零时距和原帧距分别有 13,013,582 和 13,000,803 个十阶键。$b_0$ 到六阶，故与 $N$ 的高斯交叉在低块精确完成。$H$ 九阶层单报。
5. [solve.py](solve.py) 和 [refine.py](refine.py) 在上轮基上补 3,500 个七阶及 2,000 个六阶。[check_joint.cpp](check_joint.cpp) 独立重建除了 $H$ 的九阶层外的全部残差。若该次奇残差总范为 $r$，其中七阶及以下的高块范为 $d$，则未计 $H_9$ 的九阶范至多 $\sqrt{r^2-d^2}$。所以
$r_1^2\le r^2+\|H_9\|^2+2\|H_9\|\sqrt{r^2-d^2}$。$pW$ 只至七阶，与 $H_9$ 正交。这里没有假定两个九阶贡献正交，也未省略六阶偶列产生的八阶输出。
