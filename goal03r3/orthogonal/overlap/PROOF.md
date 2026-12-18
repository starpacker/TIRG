# 零模平移、被动提议交叠与奇残差的寿命

原被动门使相距两个隐模位移的场仍有共同接受的终点。这给出一种只靠离散动力学就能控制平移后奇残差的方法。**本页是独立定理和可行性诊断。主报价不变。**

固定原步长 .001、驱动 .02 和被动 Gibbs 初态。令 $a=a_{27}=(2.28/2.68)(1-.99732^{27})$，位移仅沿常数实模。$P$ 是被动核，$K$ 是真实正号核，均保留完整被动门和原地原子。所有范数在 $\pi$ 下，$\Pi_o$ 指全场反号的奇投影，$g=5,\ N=48$。按 [原制备对偶](../../visible/common/functional.md) 的记号，令 $x=\rho_{48}-w_{48}$ 为真实制备密度减去冻结 T4 试探。

|对偶测试条件，均有 $\|h\|_\infty\le5$|$\sup_h [2\langle x,h\rangle-\text{惩罚}]$ 的条件上端|
|---|---:|
|旧式，不限对称性，惩罚 $\|h\|^2$|.00025113835|
|$\pi(z)h(z)=\pi(2a-z)h(2a-z)$，惩罚 $\|h\|^2$|.00022206672|
|不限对称性，惩罚 $\|Sh\|^2+2\|(I-S)h\|^2$|.00024349540|

未乘旧式的 $\tau=1.09$。第二、三行的左端较弱，尚不能支付第一行所需的全部代价。尤其不能把结论直接用于普通移位偶函数。

## 1　调和交叠控制加权投影

取 $Jz=2a-z$，令 $S$ 为投影到 $\pi h=(\pi h)\circ J$ 的正交投影。逐个两点轨道投影给

$$
(Sh)(z)=\frac{\pi(Jz)}{\pi(z)+\pi(Jz)}[h(z)+h(Jz)] .
$$

故 $\|Sh\|_\infty\le2\|h\|_\infty$。记 $\Delta=2a$，$w(z)=\pi(z)\pi(z+\Delta)/(\pi(z)+\pi(z+\Delta))$。由 $\pi$ 的偶性，对任意奇函数 $y$ 有

$$
\|S y\|^2=\tfrac12\int w(z)[y(z)-y(z+\Delta)]^2dz,\qquad
w(z)+w(z-\Delta)\le\pi(z).
$$

后式等价于 $\pi(z-\Delta)\pi(z+\Delta)\le\pi(z)^2$。最初尝试的 $h=h\circ J$ 投影在非均匀 $\pi$ 下不满足前式。[有理校准](check.txt) 给出两种投影的平方分别为 $15/56$ 和 $45/224$。这里始终对 $\pi h$ 加条件。

设两个转移律的密度为 $p,q$，取共同支配测度，定义调和交叠 $H=\int2pq/(p+q)$。对任意实 $u$，在 $(p+q)/2$ 下将 $u$ 中心化，与 $(p-q)/(p+q)$ 做 Cauchy，得到

$$
(E_p u-E_q u)^2\le 2(1-H)(\operatorname{Var}_p u+\operatorname{Var}_q u)/H .
$$

设 $\pi(B)\le\epsilon$，在 $z,z+\Delta\notin B$ 时 $P(z,\cdot),P(z+\Delta,\cdot)$ 的 $H\ge\rho>0$。写 $T=\sqrt{I-P^2}$。用 $u=P y$，$P$ 保持奇性，坏对的 $w$ 质量至多 $\pi(B)$，所以

$$
\|S P^2y\|^2\le(1-\rho)\|T P y\|^2/\rho+2\epsilon\|y\|_\infty^2 .
$$

加 $\|T^2 y\|$ 作三角不等式，再用二元 Cauchy 和 $\|TPy\|^2+\|T^2 y\|^2=\|Ty\|^2$ 得

$$
\|S y\|^2\le \rho^{-1}\|Ty\|^2+2\epsilon\|y\|_\infty^2/(1-\rho).       \tag{1}
$$

若 $h=Sh$，令 $u=\Pi_o h,\ y=\sum_{j=0}^{N-1}P^{2j}u$，$E=\sum_{j<N}\|P^j u\|^2=\langle h,Sy\rangle$。谱分解给 $\|Ty\|^2\le E$。由 (1) 和 $\|y\|_\infty\le Ng$ 解二次式得

$$
E\le\|h\|^2/\rho+F,\qquad F=2N^2g^2\rho\epsilon/(1-\rho).
$$

用 [交叠计算](HARMONIC.md) 的 $y_*=5.3,\gamma=260$，有 $\rho>.11729928,\ \epsilon<2.194\cdot10^{-10}$，故 $1/\rho<8.526,\ F<3.36\cdot10^{-6}$。这里的 $E$ 只涉及被动传播。

## 2　真核的联合二次型

取 $v_j=K^j h,\ w_j=P^j\Pi_o h,\ p>1$。用 $v_e,v_o$ 表示偶奇部。对 $c\ge1$ 定义

$$
\begin{aligned}
M(c)&=\begin{pmatrix}c&0&0\\0&c&1\\0&1&p\end{pmatrix},\\
D_c(v,w)&=(v_e,v_o,w)M(c)^{-1}(v_e,v_o,w)^t\\
&=(v_e^2+v_o^2)/c+(w-v_o/c)^2/(p-1/c)\\
&=v_e^2/c+(v_o-w/p)^2/(c-1/p)+w^2/p .
\end{aligned}
$$

固定早端场。用 $\ell_e,\ell_o$ 表示两号提议相对被动提议似然的均值、半差。方差参数为 $2A$，$A=10^{-7}\|F_{\rm drive}\|^2$，此处 $F_{\rm drive}=\Pi|\nabla z|^2$ 不含 .02。用原旗标补齐被动记录，则更新后三个分量等于下一场三个分量乘以下矩阵后的条件期望，

$$
L=\begin{pmatrix}\ell_e&\ell_o&0\\\ell_o&\ell_e&0\\0&0&1\end{pmatrix}.
$$

由 $E\ell_e=1,\ E\ell_o=E\ell_e\ell_o=0,\ E(\ell_e^2+\ell_o^2)=e^{2A}$ 得 $E L M(c)L^t=M(c e^{2A})$。条件 Cauchy 即得

$$
D_{c e^{2A}}(v_{j+1},w_{j+1})\le P[D_c(v_j,w_j)].
$$

这一步仅在给定早端下使用 Gaussian 二阶矩，不需要 $E_\pi e^{2A}$ 有限。

取 $d=k/10^5,\ c_j=e^{2jd}$。从 $c_j e^{2A}$ 改成 $C=c_{j+1}$ 时，按 $D$ 的最后一式，两个倒数的增量上端为 $2(A-d)_+/C$ 及 $2C(A-d)_+/(C-1/p)^2$。用 $\xi=(A-d)_+$，$S_0\ge E_\pi \xi,\ S_1\ge E_\pi \xi A$。逐步 Pinsker 在被动路径对真实路径的方向给

$$
|K^i h-P^i h|^2\le 2g^2\sum_{r<i}P^r A .
$$

因 $\xi$ 为偶，取奇投影不增加 $\xi\,d\pi$ 下二范。按被动平稳性，$E_\pi \xi P^r A\le E_\pi \xi A$，由同序重排或联合尾概率不超过两侧尾概率的较小者得出。于是对 $i=j+1$，

$$
E_\pi D_{c_i}(v_i,w_i)\le\|h\|^2+\sum_{l=1}^i b_l,\quad
b_l=2g^2\left[\frac{S_0}{c_l}+
\frac{c_l}{(c_l-1/p)^2}
(\sqrt{2l S_1}+(1-1/p)\sqrt{S_0})^2\right].
$$

初值采用 $w_0=\Pi_o h$。$S_0$ 用 [338](../../../research338/excess.csv) 相应行除 $64\cdot10^{36}$，依赖 [更正事件](../../gibbs_fix/PROOF.md) 与 [重建](../../source_fix/SOURCES.md)。$S_1=d E\xi+2\int_d^\infty E(A-t)_+dt$ 取上端，至 .047 用每段左端，再付 20 倍末行至 10。余下 $(A-10)_+^2$ 用 $A\le123\cdot10^{-7}Z^2,\ Z=\langle z,Qz\rangle$，由 $\|\nabla z\|_\infty\le\sqrt{123}\|\nabla z\|_2$。$Z$ 由裸 $\chi^2_{123}$ 支配，$A>10$ 意味 $Z>900$，以 $E Z^4e^{(Z-900)/4}$ 支付。

## 3　时间求和及与原对偶的距离

取 $\beta>0$，逐时检验 $\beta(pc_j-1)<1$。配方给

$$
v_e^2+(1+\beta)v_o^2\le c_jD_{c_j}(v,w)+a_j w^2,\quad
a_j=\beta c_j^2/[1-\beta(pc_j-1)] .
$$

$a_j$ 增，$\|w_j\|^2$ 减，故加权和至多 $\bar a\sum\|w_j\|^2$。令 $A_0=\sum_{j<N}c_j,\ B_0=\sum_{j<N}c_j\sum_{i\le j} b_i$，在 $h=Sh$ 时可用

$$
\sum_{j<N}(\|\Pi_e v_j\|^2+(1+\beta)\|\Pi_o v_j\|^2)
\le A_*\|h\|^2+B_*,\quad
A_*=A_0+\bar a/\rho,\quad B_*=B_0+\bar a F .
$$

任意 $h$ 时，写 $u=\|Sh\|,\ v=\|(I-S)h\|$。因 $\|Sh\|_\infty\le2g$，用三角得
$\sum\|w_j\|^2\le(\sqrt{u^2/\rho+4F}+\sqrt{N}v)^2$。用惩罚 $t=u^2+\lambda v^2$，$\lambda\ge1$，将 $(\sqrt{u^2+4\rho F},\sqrt\lambda v)$ 的二次型取最大特征值，可把同一左端界为 $A_* t+B_*$，其中

$$
A_*=\lambda_{\max}
\begin{pmatrix}
 A_0+\bar a/\rho&\bar a\sqrt{N/(\rho\lambda)}\\
 \bar a\sqrt{N/(\rho\lambda)}&(A_0+N\bar a)/\lambda
\end{pmatrix},\qquad
B_*=B_0+4\rho F(A_*-A_0).
$$

由 [制备二次余项](../../perimeter/PROOF.md) 和 [真核转换](../../visible/common/proof.md)，取 $r_e=8(.000106301158891+.000000495),\ r_o=8(.000223980912069+.000000955)$。由望远镜、逐扇区 Cauchy 和配方，所求上端为

$$
2\langle h,x\rangle-t\le 2\sqrt{(r_e^2+r_o^2/(1+\beta))(A_*t+B_*)}-t
\le (r_e^2+r_o^2/(1+\beta))A_*+B_*/A_* .
$$

[signed.py](signed.py) 取 $(k,\beta,p)=(572,.64,1.07)$ 的受限值和 $(560,.3,1.1)$ 的 $\lambda=2$ 值，见 [回执](signed.txt)。同一软式在 $\lambda=1$ 的三个示例都超过原价格。此诊断只报告列出的代入值。

原 [首场函数](../../visible/common/proof.md) 需要等权惩罚且允许任意 $h$。投影只看某种成对平均，但首场静态支撑还包含两号后验的费用 $f(t)$。即使两点均匀、残差为 $(.1,-.1)$，受限共轭也为零，原共轭为 .01。这只否定直接替换。若要让此改进作用于主证书，需要新的静态支撑对另一个分量的敏感性更低，并连同既有单场事件重新核算。目前不改 A 上端。

## 复算

    python -B -X utf8 harmonic.py
    python -B -X utf8 signed.py
    python -B -X utf8 check.py

[独立精确检查](check.py) 用二项可逆核验证交叠、坏集与投影，用符号算术核对矩阵。该程序不证明实际模型的拒绝概率。依据本轮既有静态与数值条件，不新增样本、轨迹或失效率。额外保留三个先导程序。passive.py 试算普通共同质量，active.py 试算先封帽再返真核，bellman.py 先以粗的逐步上界替换本页的 Pinsker 项。对应文本只作路线诊断。正式数值由本节三条命令生成。
