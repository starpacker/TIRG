# 压力残差与二阶稳态密度的配对

沿用 [二阶密度分解](../../TIRG_Phase03_Agent3_Propagation/path/second.md) 和 [前包的二阶试探](../../TIRG_Phase03_Agent3_Current/dual/README.md)。$R=3$，保留全部 123 个实自由度，$q_i=9|i|^2+5/2$，$A=A_\gamma+DW\cdot D$，$\mu=\rho\gamma$。对任意实标量压力残差 $N$，令
$$
 H(N)=\|DA_\gamma^{-1}(N-\gamma N)\|_{2,\gamma}.
$$
令 $b_0=b-\gamma b$，其中 $b$ 由 [bpoly.cpp](../core/bpoly.cpp) 生成。若 $\mu N=0$，则
$$
 \boxed{|\mu(\nu N)-\gamma(b_0 N)|
 \le 313\|N\|_{2,\gamma}
 +\min\{2690\,H(N),402\operatorname{sd}_\gamma N\}.}             \tag{1}
$$
第一项必须计入 $\gamma N$。用于原五帧时 $N=N'$，应由上游真实散度恒等式检验 $\mu N'=0$。这里保留 $\gamma(b_0N)$ 的符号，未给真实传播另加假定。

## 一、把试探余项交给高斯负一阶范数

记 $s_5$ 为真实生成元试探，$\epsilon=s-s_5$，$d=s_5-p$。记 $n=\nu-\operatorname{ctr}_\mu b$。由二阶密度分解式 (1)，
$$
 n=A^{-1}\delta_\mu Y,\qquad Y=Z+\epsilon V,\qquad Z=dV+pE-T_3 .
$$
定义 $w_k=(9|k|^2+2+9\|k\|_1)^{-1}$，$\|Y\|_{\mu,w}^2=\sum_k w_k\mu|Y_k|^2$，无权范数记作 $\|Y\|_\mu$。$Y_k$ 为荷 $k$ 的奇函数，故前包的梯度交织及奇扇区谱隙给 $\|n\|_{2,\mu}\le\|Y\|_{\mu,w}$。亦有 $\|Dn\|_{2,\mu}\le\|Y\|_\mu$。

以下各节验证三个上端。取 $R_*=9.526$ 为 [前包真实密度界](../../TIRG_Phase03_Agent3_Current/core/README.md)，令 $a$ 为下节的 $\sup\rho|DW|^2$ 上端，则
$$
 a<124.650,\quad \|Y\|_\mu<400.728,\qquad \|Y\|_{\mu,w}<130.081 .
$$
由 $D(\rho n)=\rho(Dn-nDW)$，
$$
 \|D(\rho n)\|_{2,\gamma}
 \le \sqrt{R_*}\|Y\|_\mu+\sqrt a\|Y\|_{\mu,w}<2690,\qquad
 \|\rho n\|_{2,\gamma}<402 .
$$
乘积公式可先在紧集上使用，这两个全空间范数界给出全局一阶 Sobolev 可积性。因 $\gamma(\rho n)=0$，对 $A_\gamma$ 分部积分和普通 Cauchy 分别给出式 (1) 的两个可取费用。剩下的是 $\mu(b_0 N)-\gamma(b_0 N)$，见第四节。

## 二、先扣掉分数方程的高斯逆像

设 $y=\int(\phi^2-9)^2/24$，则 $\rho\le R_*e^{-y}$，因为常场 3 达到全局密度峰值。对实带限单位向量 $v$，令 $N_\ell$ 为有序模对 $i+j=\ell$ 的个数，$t_\ell=|(v^2)_\ell|^2$。Cauchy 给 $t_\ell\le1$ 及 $\sum_{N_\ell>0} t_\ell/N_\ell\le1$。大 $N_\ell$ 优先填满即可最大化 $\sum t_\ell$，在 [price.py](price.py) 中取该上界 $M<66.019$。故
$$
 36|DW|^2\le 24y\sup_v\int \phi^2 v^2\le 24y(9+\sqrt{24My}).
$$
设
$$
 L_j=\tfrac23\left(9j/\mathrm e+\sqrt{24 M}\,(3j/(2\mathrm e))^{3/2}\right).
$$
分别极大化两项给出 $\sup e^{-y/j}|DW|^2\le L_j$，故可取 $a=R_*L_1$，并有 $\sup \rho|DW|^4\le R_*L_2^2$。脚本将 $\mathrm e$ 向下取 $2.71828$ 并对开根向上取整。

令 $r=A\epsilon$，$h=A_\gamma^{-1}r$，$g=DW\cdot Dh$。这些标量均为奇函数，$r,h$ 的 Wick 阶数至多 7。由真实生成元首列残差的 double 和 negative 列，
$$
 \|h\|_{2,\gamma}<.002182,\qquad \|Dh\|_{2,\gamma}<.028617 .
$$
由 $Ah=r+g$，有 $\epsilon=h-A^{-1}g$。设 $G_2=\sqrt a\,.028617$，则
$$
 \|g\|_{2,\mu}\le G_2,\qquad
 \|g\|_{4,\mu}\le R_*^{1/4}\sqrt{L_2}\,3^3\,.028617<27G_2 .
$$
这里对每个六阶以下导数用高斯超收缩，再用 Minkowski 合并平方。取 $m=3,\ldots,6$，$q=2m/(m-1)$，$t_m=\operatorname{arctanh}(1/m)$。真实谱隙 1 给 $\|A^{-1}g\|_2\le G_2$。将
$A^{-1}g=P_{t_m}A^{-1}g+\int_0^{t_m}P_tg\,dt$
代入前包 dual 第 1 节的真实超收缩估计，插值参数为 $2\tanh(t_m-t)$。因 $\log 27<3.3$，得
$$
 \|\epsilon\|_{q,\mu}\le
 .002182\,R_*^{1/q}(q-1)^{7/2}
 +G_2\left(1+\int_0^{t_m}e^{6.6t}\,dt\right).
$$
脚本复用前包有理正级数上端。对 $\omega_k=1$ 或 $w_k$，将上式乘以
$\big(\sum_k\omega_k(R_*\gamma|V_k|^{2m})^{1/m}\big)^{1/2}$
并对 $m$ 取最小值，即由 Hölder 得 $\|\epsilon V\|_{\mu,\omega}$ 上端。两种费用依次小于 $108.277,29.597$。


## 三、非零行先有号相加再平方

零行的全量 $\|Z_0\|_{2,\gamma}<42.3$ 由 bpoly.cpp 已复算。非零行先计算
$$
 Z'_k=pE_k+(d_1+d_3)V_k-T_{k,3}
$$
的加权高斯平方和，保留三个交叉项。记 $K_{ij}=9i\cdot j$，$c_k(i)=2(q_k-q_i)/(q_i+q_k+q_{k-i})$，任何模越界取零，$d_W=\frac12\sum_i q_i^{-1}-\frac32$。对秩 $j$ 的核，使用“对所有有序输入求和后除以 $j!$”的规范。输入总荷为 $k$。核由 $Dp=V+\delta_\gamma M-\alpha e_0$ 及 $DW$ 的一次、三次层直接给出
$$
 \begin{aligned}
 V_{k,2}(i,j)&=-2(K_{ij}+21),\\
 (Dp)_{k,2}(i,j)&=V_{k,2}(i,j)+q_i c_k(i)+q_j c_k(j),\\
 T_{k,3}(i,j,l)&=\sum_{\rm cyc}c_k(k-i)(Dp)_{k-i,2}(j,l),\\
 E_{k,4}(i_1,i_2,i_3,i_4)&=\sum_{a=1}^4 c_k(k-i_a),\\
 E_{k,2}(i,j)&=d_W(c_k(i)+c_k(j))+\sum_l c_k(k-l)/q_l .
 \end{aligned}
$$
末项是 $X_{k-i}$ 与 $(DW)_i$ 的三次层收缩一次。

[vector.cpp](vector.cpp) 按三项顺序给 $E,V,T_3$ 编号 $0,1,2$。先用群平均乘法构造每个交叉项的外部多项式，例如 $p(d_1+d_3)$，再计算其每个 Wick 字与两个核的期望。因两核乘积已经对全部非零行加权求和，外部轨道可固定任一代表，系数是全轨之和。长度 $n$ 的外部字与秩 $a,b$ 两核配对时，两核间共有 $r=(a+b-n)/2$ 条边。选 $a-r$ 条有标号的外腿接第一核，其余接第二核，反荷相接，每条外腿给 $1/q_i$。共有边按模排序，第一核接 $i$，第二核接 $-i$，第一核总荷确定输出行。两核内位置排列除以 $a!b!$ 后共有边剩 $1/r!$，故排序后重数 $m_i$ 给 $\prod_i q_i^{-m_i}/m_i!$。这正是 shared 递推的除数。所有运算用前包向外取整区间。

唯一跳过的项是外部常数与 $E\bar E$ 的乘积。余项有号和在无权、加权下分别小于 $4673,107$。用 $\gamma p^2<76$ 和前包 ledger 中逐轨精确平方范数的外扩加回所跳项，得两种 $\|Z'\|$ 小于 $70.597,10.741$。剩余的 $d_5 V$ 使用前包 dual 第 3 节的 $C,K,B$，在每种权下重算。令
$$
 a_{ki}=\omega_k\frac{(K_{i,k-i}+21)^2}{q_i q_{k-i}},
 \quad C=\sum_{ki}a_{ki},\quad B=\max_i\sum_k a_{ki},
 \quad K=\max_k\sum_i a_{ki}
$$
（仅非零行、合法模）。三层正交给二范上端 $.053\sqrt{2C+120B+40K}$。合并非零行，再与零行平方相加，乘 $\sqrt{R_*}$ 转真实范，得 $\|Z\|_\mu<292.452,\ \|Z\|_{\mu,w}<100.485$。最后用未截位的上端加第二节费用，得到第一节所用的 $Y$ 界。

## 四、控制试探多项式的密度转移

令 $x=X_0,\ \psi=\phi-x,\ S=\int\psi^2,\ T=\int\psi^3,\ s_0=\gamma S,\ J=S-s_0$。把 $\phi^2-9$ 投影到 $1,\psi$ 得
$$
 24y\ge D=(S+x^2-9)^2+(2xS+T)^2/S .
$$
$S=0$ 时去掉第二项。取
$$
 \begin{aligned}
 Q={}&2.840-2.201J+5.0411J^2-.16228x^2+.11807x^4\\
 &\quad -1.19283Jx^2-.50558xT+.51069T^2.
 \end{aligned}
$$
下面证明 $(\rho-1)^2\le Q$，包括大振幅区。

函数 $G(D)=(R_*e^{-D/24}-1)_+^2$ 凸且递减，$(\rho-1)^2\le\max(1,G(D))$。在节点 $i/2,\ 0\le i\le80$，用 $\sum_{j=0}^{19}(i/48)^j/j!$ 代替指数分母给 $G$ 上端。最后一个节点上端小于 1。只需验证 $Q\ge1$ 及 $Q\ge u-vD$ 对所有相邻节点上端的割线成立。这些割线均有 $v\ge0$。

按上式顺序记 $Q$ 系数为 $a,b,c,d,e,f,g,h$。在 $Q-u+vD$ 中对 $T$ 配方取最小，剩下 $A z^2+B z+C$，其中 $z=x^2\ge0$ 且
$$
 \begin{aligned}
 A&=e+v,\\
 B&=d+fJ+2v(S-9)+4vS-\frac{(g+4v)^2 S}{4(hS+v)},\\
 C&=a+bJ+cJ^2+v(S-9)^2-u .
 \end{aligned}
$$
$A>0$。只需 $C\ge0$ 且 $B\ge0$ 或 $4AC-B^2\ge0$（后二者任一即可，前者始终要求）。[envelope.py](envelope.py) 用精确有理数检验所有 $S>0$，常数线取 $(u,v)=(1,0)$。具体在端点 $n_0/d_0,n_1/d_1$ 间代入 $S=(n_0+n_1t)/(d_0+d_1t)$，$t>0$，清掉正分母后检验多项式逐项系数非负。未通过时在 $(n_0+n_1)/(d_0+d_1)$ 二分。由 $(0/1,1/0)$ 出发，最深 8 层全部通过。端点由连续性给出，$S=0$ 时取 $T=0$ 的极限。

[weight.cpp](weight.cpp) 以 $b_0$ 依次乘 $1,J,x,x^2,T$ 并按 Wick 轨道平方内积。$J$ 为非零模对的正规序和，$T$ 即 $6(DW)_0$ 的三次层去除含零模输入的项，因为三条非零腿的荷为零时没有反号收缩。全部输出至多九阶。按八个系数的符号，对 $\gamma b_0^2$ 乘相应单项式的积分向所需方向取整，给出
$$
 (16176,11181,14758,72733,431411,45252,16522,49042).
$$
这些整数与对应系数点乘小于 $313^2$。故 $\|(\rho-1)b_0\|_{2,\gamma}<313$，从而由 Cauchy 完成式 (1)。

## 复算

在主计算的临时目录中，先完成真实生成元首列检查和 bpoly.cpp，确保 jointcoef 的首列就是受检的 $s_5$，额外行首列为零。设 DIR 为本目录绝对路径，PREV 为同级前包 TIRG_Phase03_Agent3_Current 的绝对路径，运行

```sh
for x in vector weight
do
  g++ -std=c++17 -O3 -ffp-contract=off -fno-fast-math -ftrapv \
    -I "$PREV/core" "$DIR/$x.cpp" -o "$x"
done
./vector jointcoef
./weight bpoly
python -B "$DIR/price.py" "$PREV/dual"
python -B "$DIR/envelope.py"
```

[vector.txt](vector.txt)、[weight.txt](weight.txt)、[price.txt](price.txt) 是一次复算输出。price.py 导入前包 check.py，开头几行会同时打印前包较宽的旧界。所有结论均由上端有理运算或区间断言检验，十进制显示只作核对。
