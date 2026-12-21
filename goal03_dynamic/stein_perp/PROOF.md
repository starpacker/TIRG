# 同一 Stein 耦合上的非零模位移

真实三维连续盒的非零模位移高阶矩小于把整体梯度耗散直接除以最低波数平方所得的上包。这里使用[新 Stein 构造的共同弱耦合](../stein/PROOF.md)。所有期望 E 都在该同一耦合上；比较端的边缘是 $\gamma$，物理端的边缘是原连续稳态。未与其他构造的位移矩拼接。

记 $W=X-Z=d e_0+u,\ w=\|u\|,\ s=\|W\|,\ T=\langle u,Ku\rangle$，$K_i=9|i|^2$。下表第一列数值为原 [block](../stein_diss/block.json) 的 $(E s^{p-2}T/9)^{1/p}$ 上界。新界均向上取整。

| p | 原直接上界 | $\|w\|_{L^p}$ 新上界 | $E[w^{p-2}T]$ 新上界 |
|---:|---:|---:|---:|
|4|.174286|.138380|.004772869|
|6|.300653|.221847|.001580767|
|8|.430130|.309569|.001141292|
|10|.566682|.403927|.001717411|
|12|.709285|.504964|.004493227|
|14|.857525|.611119|.017804662|

关键是将 $s^p$ 逐步换成 $w^p$。在同一联合生成元中加入所有混合多项式，中间的 $s^{p-2j}w^{2j}$ 用于控制下一阶的零模交叉项。没有新增概率事件。

## 1　去掉零模后的三次力

在每个空间位置令 $r=W/d,\ z=Z/d$，先假设 $d\ne0$。记 $b=r(r-1)$。逐点有
$$
 \frac{u[(Z+W)^3-Z^3]}{6d^4}+.15 z^2
 =\frac{b(3z^2+3rz+r^2)}6+.15z^2
 \ge \frac{r^2 b(b+1.2)}{24(b+.3)} .
$$
这是对 z 完成平方，$b+.3\ge .05$。右边减去 $.02(r-1)^4+(r-1)/6$，所得为
$$
 \frac{(r-1)^2}{3000(b+.3)}
 \left[65r^4+180r^3-48r^2-254r+132\right]\ge0.
$$
方括号为 $65(r^2+18r/13-7/5)^2+(122/13)r^2-2r+23/5$。余下二次式判别式为负。乘回 $d^4$ 后线性项 $d^3u/6$ 的空间积分为零，$d=0$ 由连续性覆盖。因此
$$
 \int u[(Z+W)^3-Z^3]/6\ \ge\ .02\int u^4-.15d^2\|Z\|^2 . \tag{1}
$$
这里同时保留了 $u^4$ 耗散并去掉了单独取绝对值时需要的 $d^2\phi$ 力矩。

## 2　位移方向和最低频率

对非零球内输出 l 及输入 $i,j$，若 $i-j$ 不在非零球内，令 $d_{ij}=2$，否则为 1。对 $0\le\kappa<9$ 取
$$
 R_\kappa^2\ge\max_l\sum_{i+j=l}
 \frac{K_l}{d_{ij}(K_i-\kappa)(K_j-\kappa)} .
$$
按每一输出 Cauchy，不计入的输入对 $(i,-j)$ 恰好能支付权 2 多出的一份，因为实场正负两侧模长相同。故
$$
 \|\nabla\Pi u^2\|\le R_\kappa(T-\kappa w^2).
$$
相对零平移可以改善 $T$ 接近 $9w^2$ 时的费用。程序逐有符号轴置换轨道计有理和，不混同 $K=81$ 的两种轨道。

令 $\Delta=B(X)-B(Z)$，$G=\|\nabla Z\|$，$h=.02 H$。自驱动项 $\int v|\nabla v|^2/50\le .09\sqrt{T\int v^4}$ 对 $v=W,u$ 均成立。与 Z 的交叉项为 $.02\int\nabla Z\cdot\nabla v^2$，在 $G\wedge H$ 上用上述卷积界，对 W 还要加 $2h|d|\sqrt T$。溢出部分至多 $.18(G-H)_+\sqrt{\int v^4}$。设三次耗散系数 $\alpha_s=1/24,\alpha_w=.02$，对任一系数 $\alpha$ 定义
$$
 c_\alpha=1-hR_\kappa-\frac{.09^2}{4\alpha(1-\beta)},\quad
 E_\alpha=\frac{.18^2}{4\alpha\beta}(G-H)_+^2,\quad 0<\beta<1 .
$$
两种估计可独立选取 $H,\beta,\kappa$。对整体方向以 $\nu>0$ 支付 $2h|d|\sqrt T\le\nu d^2+h^2 T/\nu$。选择 $c_s\ge h^2/\nu$、$c_w>0$，得到
$$
 \begin{aligned}
 -W\cdot\Delta&\ge a s^2+b w^2-E_s,\qquad
 a=1-\nu,\quad b=\nu+hR_\kappa\kappa+9(c_s-h^2/\nu),\\
 -u\cdot\Delta&\ge A w^2+c_w T-E_w-.15 d^2\|Z\|^2,\qquad
 A=1+hR_\kappa\kappa .
 \end{aligned} \tag{2}
$$
下标 s、w 表示相应的 $\alpha$ 和参数。允许 $a<0$，$b$ 始终为正。溢出项的 $L^{p/2}$ 范数用[完整 Gamma 尾积分](../stein_diss/PROOF.md)，即同一 exc 函数。

## 3　混合多项式递推

令 $r=w^2/s^2$，在原点取零。以下的 r 与第一节无关。定义
$$
 A_j=E[s^p r^j],\qquad B_j=E[s^{p-2}r^j T],\quad
 \lambda=2j/p,\quad P_j=s^p r^j/p .
$$
对偶数 $4\le p\le14$ 及 $2\le j\le p/2$，$P_j$ 是联合生成元可用的多项式。令 $N=\sqrt{I+M}-I$，记
$$
 C_v=\|\|N\|_{\rm HS}\|_p^2+(p-2)\|\|N\|_{\rm op}\|_p^2+\|E_v\|_{p/2},
 \quad v=s,w .
$$
范数代入[谱分离](../stein/signed.json)和[条件矩阵上端](../stein_op/checked.json)中已证明的较小值。联合二阶项至多为
$$
 s^{p-2}[(1-\lambda)r^j+\lambda r^{j-1}]
 \left[\|N\|_{\rm HS}^2+(p-2)\|N\|_{\rm op}^2\right].
$$
确实，写 $l=2j,\ k=p-l$，混合 Hessian 的两份交叉积之和用
$2sw\le s^2+w^2$ 上包；分别与 $k(k-2)$ 和 $l(l-2)$ 两项相加后变成 $k(p-2)$ 和 $l(p-2)$。常向量漂移误差为纯零模，故只作用在含 W 的径向项。

已有 $Y\ge A_{j-1}$，记 $x=A_j$。利用 $A_{j+1}\ge x^2/Y$ 和 $T\ge9w^2$，将 (2) 代入 $E\mathscr L P_j=0$，
$$
\begin{aligned}
 (1-\lambda)(a x+b x^2/Y)+\lambda(Ax+c_w B_{j-1})
 &\le (1-\lambda)\left[C_s x^{1-2/p}+R x^{1-1/p}\right]\\
 &\quad+\lambda\left[C_w Y^{1-\lambda}x^{(2j-2)/p}
 +.15 E(F\|Z\|^2)\right],\\
 F&=s^p r^{j-1}(1-r),\qquad R=.00141911 .
\end{aligned} \tag{3}
$$
第一行 Hölder 用 $r^j\le r^{j(1-2/p)}$。第二行用
$s^{p-2}r^{j-1}=(s^pr^{j-1})^{1-\lambda}(s^p r^j)^{(2j-2)/p}$。端点 $j=p/2$ 无需 $A_{j+1}$。式 (3) 的每一步都保留同一 $\pi$，不使用位移与高斯腿独立。

## 4　对交叉项作指数估计

令 $R_q\ge E s^{q-2}T/9$。在 $q\le14$ 直接读 [block](../stein_diss/block.json) 的 $\epsilon=0$ 行；在 $q=16,18,22,28$ 则用[同一真实比较力的完整径向耗散](../stein_diss/PROOF.md)和相应矩阵范数，从多项式 $s^q/q$ 求新价，参数见 extended。由 $A_1\le R_p$ 开始递推。

对 $q>p$，$\rho=q/p$，选
$$
 Q\ge R_q\max_{0\le t\le1} t^{(j-1)\rho-1}(1-t)^\rho .
$$
则 $EF^\rho\le Q$。记 $v=EF=A_{j-1}-x\le Y-x$。对 $0<2h_0<m=2.974$，
$$
 L=\log E_\gamma e^{h_0\|Z\|^2}
 =\frac{h_0(.824)^2}{1-2h_0/m}-\frac12\sum_i\log(1-2h_0/q_i).
$$
在密度 $F/v$ 下，由 Jensen 两次（先对指数，再对 $\log(F/v)^{\rho-1}$）有
$$
 E F\|Z\|^2\le
 \frac{v}{h_0}\left[L+\frac{\log Q-\rho\log v}{\rho-1}\right].
$$
若 $v=0$，左端为零。右侧关于 v 凹，取任意 $t>0$ 的切线并将负斜率截为零。写 $n=\rho/(\rho-1)$，得
$$
 E F\|Z\|^2\le
 n t/h_0+\max\left(0,\frac{L+(\log Q-\rho\log t)/(\rho-1)-n}{h_0}\right)(Y-x).
 \tag{4}
$$

## 5　认证过程与文件接口

[coupled.py](coupled.py) 以 $B_{j-1}\ge9x$ 先证 $A_j\le X$。假设 $x\ge X$，取 (4) 的 $t=Y-X>0$，在 (3) 两边除以 x。左侧不减，右侧不增，所以在 $x=X$ 处验证左侧严格较大就得到矛盾。程序按顺序以 $A_1\le R_p$ 开始，用新上端作为下一步的 Y。若只保留单一 $w^p$，上述链中的角向费用会全部退回到整体半径。

[weighted.py](weighted.py) 另用 (3) 计算 $B_{j-1}$。将 $x\in[0,X]$，对移到右侧的 $-b x^2/Y$ 和各正系数幂函数在 $z\in(0,X]$ 处取上切线，(4) 取 $t=Y-z$。全部替换后是仿射函数，只需核查 $x=0,X$。幂函数 $x^\alpha$ 的切线 $(1-\alpha+\alpha x/z) z^\alpha$ 中，括号非负，故 $z^\alpha$ 向上取根安全。所有浮点优化只选参数，最终不等式用有理数、开根后整数幂及对数的 atanh 级数核验。原耦合与这些上包都是解析的，无离散步长或初态近似。尚不能由此确定相机相关的符号或临界标度。

* [checked.json](checked.json) 的 bounds[p].new 是 $\|w\|_p$ 上端，bounds[p].steps[j].value 是 $A_j$ 上端。
* [weighted.json](weighted.json) 的 [p][j].bound 是 $B_j=E[s^{p-2-2j}w^{2j}T]$ 上端。

~~~text
python -B -X utf8 goal03_dynamic/stein_perp/coupled.py
python -B -X utf8 goal03_dynamic/stein_perp/weighted.py
~~~
