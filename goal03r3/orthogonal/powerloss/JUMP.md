# A 的可见功率跳跃中，拒绝掉了多少

单纯丢掉拒绝门会高估平衡参考下的涨落。原步长与门下，第一复模功率的单步未门控平方增量中至少有 $1.11795\cdot10^{-5}$ 被拒绝。这里所称平衡只指**被动参照**。下面给出 [single.py](single.py) 和 [rejection.py](rejection.py) 各项来由。

## 1. 单腿静态方差

实正交坐标 $x$ 与复 Fourier 模 $X_k$ 按 Parseval 对应。裸精度 $Q_k=1+9|k|^2$，$n=123$，$S_i=\operatorname{tr}Q^i$，$b_0=82=\|Q\|$。用空间平均积分。$B=\int x^2,\ V=\int x^4$，Gibbs 律 $\pi\propto\exp(-x^TQx/2-V/24)$，势梯度 $G$、Hessian $J=Q+H$，$H=\Pi M_{x^2/2}\Pi$，$\Pi$ 是原频带投影。可见腿 $j$ 的实平面投影为 $P$，$q=Q_j=10$，$F=|X_j|^2=\|Px\|^2/2$，$\mu=EF$，$D=x^TPG/2$。

沿 [配对证明](../readout/PROOF.md) 第 1 节，在白化坐标写 $Y=\sqrt q X_j$，$f=qF$，$m=Ef$，$v=\operatorname{Var} f$，$w=EB$，$a=1+w/(2q)$。沿用该文的 $M=M_j,V_r,s_j$。于是 $1/a\le m\le M$，$\operatorname{Var}(D-af)\le s_j$。还知道 $ED=1,\ \operatorname{Cov}(D,f)=m$。将径向 Hessian 分部恒等式保留两个有符号修正，

$$
C=\operatorname{Var}D=\frac{1+am}2+
 \frac{\operatorname{Cov}(f,B)+\Re E[\bar Y^2(x^2)_{2j}]}{4q}.
$$

在偶函数上，$E\|\nabla\cdot\|^2/2-\operatorname{Var}$ 非负，梯度用白化坐标。用 $f-m$ 和 $B-w-2(f-m)/q$ 配对，再用 $Y^2$ 和 $(x^2)_{2j}-Y^2/q$ 配对。两次的梯度交叉都为零，第二次使用复内积。剩余卷积按原上端逐项删去本腿。写 $t=v+m^2$，得

$$
\begin{aligned}
|\operatorname{Cov}(f,B)-2v/q|
 &\le \sqrt{(M-v)(V_0-4M/q^2)},\\
|\Re E[\bar Y^2(x^2)_{2j}]-t/q|
 &\le \sqrt{(2M-t)(V_{2j}-2M/q^2)} .
\end{aligned}
$$

由 $v\le(s_j+2am-C)/a^2$，右侧以 $C$ 的上述下端代入后对 $v$ 单减。二分时，若测试值大于此右侧即为上端。初始上端 1 来自 $v\le M$。另由 $v\ge m^2/C$ 反复更新 $C$ 上端。物理单位的 [回执](single.txt) 给 $\operatorname{Var}F\le.007742365,\ ED^2<2.027713$。

## 2. 在一步中点改测度

令 $h=.001$，从 $\pi$ 作被动提议 $y=x_- -hG(x_-)+\sqrt{2h}\xi$，联合律记为 $R_-$，交换律为 $R_+$。沿 [083](../../../research083/proof.md)，换成 $x_\pm=x\pm\sqrt{h/2} Z$ 两端，其中 $x_+=y$。参照取 $\pi(dx)\gamma(dZ)$，$\gamma$ 实标准高斯。写 $A=\log(dR_+/dR_-)$，$W=\log(\sqrt{dR_-dR_+}/d(\pi\gamma))$。有

$$
D_0=\Pi(xZ^2),\quad R=JZ+h\Pi Z^3/12,\quad
U=\sqrt 2 A/h^{3/2}=\tfrac13\int xZ^3-(G+hD_0/4)\cdot R ,
$$
$$
W=\tfrac h4(Z^T J Z-\|G\|^2)+h^2\int Z^4/32
-\tfrac{h^2}8(\|R\|^2+G\cdot D_0)-\tfrac{h^3}{64}\|D_0\|^2 .
$$

给定 $x$，取 $u=Px/\sqrt{2F}$，零点任取平面内单位向量。功率跃迁平方恰为 $4hF Z_u^2$。拒绝损失 $\mathcal L=E_{R_-}(1-e^A)_+(\Delta F)^2$ 的被积统计量关于交换对称，故

$$
\mathcal L=4h E_{\pi\gamma}F Z_u^2 e^W\sinh(|A|/2).
$$

将 $h Z^T Q Z/4$ 全部移入高斯协方差 $C_Z=(I-hQ/2)^{-1}$。写 $b=\|C_Z\|,\ b_j=(1-hq/2)^{-1}$，$n_z=\operatorname{tr} C_Z$。下标 $F$ 表示场按 $F/\mu$ 倾斜，星号表示除场倾斜外，给定场后再按 $Z_u^2/b_j$ 倾斜 $N(0,C_Z)$。将 $W$ 中非负的 $H$ 与四次项放去，定义

$$
W_1=\tfrac{h^2}8(\|R\|^2+|G\cdot D_0|)+\tfrac{h^3}{64}\|D_0\|^2 .
$$

若 $0<l\le E_*|U|,\ a\ge\|U\|_{2,*},\ B_1\ge\|W_1\|_{2,*}$，$G_2\ge E_F\|G\|^2$，$c\ge0$ 上包 $\operatorname{Cov}_*(|U|,\|G\|^2)$，由 $\sinh t\ge t$ 和 $|U|$ 加权 Jensen 有

$$
\mathcal L\ \ge\
4h\mu b_j \frac{h^{3/2}}{\sqrt 8}\,l
\exp\left[\tfrac12\log\det C_Z-\tfrac h4G_2
         -\tfrac{h c}{4l}-B_1 a/l\right].                         \tag{1}
$$

## 3. 倾斜后的 Gibbs 量

以下大写带星常数表示上包，代码中 B,V,V2 分别是 $B_*,V_*,V_{2*}$。$E_F B$ 由第 1 节的协方差上包；$\sigma_B\ge\sqrt{E_F(B-w)^2}$ 由 [pair.applied](../readout/pair.py) 的 $A_{j,0}/(q\mu)$ 开方。

对任一无向完整复平面或零模 $P_i$，维数 $d_i$，分部得 $E_F x^T P_i G=d_i+2\,1_{i=j}$，$E_F G^T P_i G=d_i(Q_i+E_F B/2)+2\,1_{i=j}/\mu$。分组 Cauchy 下包 $E_F x^T Q x$，再用 $E_F V=6(n+2-E_F x^T Q x)$ 得 $V_*<40.936$。按 [更正配分](../../source_fix/SOURCES.md) 和 $B\le\sqrt V$，

$$
E_F V^2\le V_{2*}=
\max_{r\ge0}\frac{r^4\exp(.3r-r^2/24)}{(q+.6)\mu\cdot.61713520}.
$$

最大点为 $1.8+\sqrt{3.24+24}$。还要用 $D_*^2\ge E_F\|Q^2x\|^2$，即 $\sum_k Q_k^3 B_{jk}/(q\mu)$，$B_{jk}$ 为 [pair.joint](../readout/pair.py) 的联合白化二次功率上端。

令 $\delta=\|G\|^2-\operatorname{tr}J$，则 $E[f\delta]=E[G\cdot\nabla f]$，$E_F\delta=2/\mu$。因 $\operatorname{tr}J=S_1+nB/2$、$\operatorname{div}J=nx$，

$$
\begin{aligned}
E_F\|G\|^2&\le G_2=S_1+nB_*/2+2/\mu,\\
E_F B\|G\|^2&\le S_1B_*+nV_*/2+2(n+2)+2w/\mu+4,\\
E_F\delta^2&=2E_F\operatorname{tr}J^2+n(n+2)+4(2q+w)/\mu+6n,\\
\operatorname{Cov}_F(\delta,B)&=2(n+2)+4+2(w-E_F B)/\mu .
\end{aligned}
$$

第三式先展开 $G\cdot\nabla(F\delta)$，用 $\nabla\delta=2JG-nx$ 和 $E[G^T J Px]=2q+w+2n\mu$，再对 $F G^T J G$ 分部。用 $E_F\operatorname{tr}J^2\le S_2+S_1B_*+nV_*/4$ 得 $\sigma_G\ge\operatorname{sd}_F(\|G\|^2)$，上包中取 $w-E_F B\le\sigma_B$。

### 3.1 主向量的一、二范

置 $L=JG-nx$。因 $L_i=\nabla^*(J_{i\cdot})$，取 $v=Q^2x/\sqrt{1+\|Q^2x\|^2}$，有

$$
E_F\|L\|\ge E_F L\cdot v
= E_F\frac{\operatorname{tr}(JQ^2)-v^T JQ^2 v}
                {\sqrt{1+\|Q^2x\|^2}}
 +E[v^T J Px]/\mu .
$$

由 [带宽四次界](../../../out/proof.md)，$\|H\|\le\sqrt{45V}/2\le45B/2$，故 $\operatorname{tr}(HQ^2)=S_2 B/2\ge v^THQ^2v$，脚本核验 $S_2>45b_0^2$。末项保留非负的 $Q$ 部分，其余用 Cauchy。Jensen 给

$$
E_F\|L\|\ge L_*=(S_3-b_0^3)/\sqrt{1+D_*^2}-\sqrt{45V_*/(2\mu)} .
$$

对 $A=I,P$，用 $T,T_j$ 分别上包 $E_F\|A L\|^2$。在使 $A$ 对角的实 Fourier 基上，$J_i$ 为第 $i$ 行，$J'_i=\nabla J_i$，记 $i\in A$ 为该投影所选的指标。由分部与 $[\partial_l,\nabla^*]J_i=J_{l\cdot}\cdot J_i$，

$$
E_F\|A L\|^2= E_F\operatorname{tr}(A J^3)
 + E_F\sum_{i\in A}\|J'_i\|_{\rm HS}^2
 + \frac1\mu E\sum_{i\in A}\big[\|P J_i\|^2+2J_i\cdot J'_i P x\big].
$$

令 $k=\operatorname{tr}A,\ t_a=\operatorname{tr}(AQ^a)$。各项按投影收缩控制，

* 第一项至多 $t_3+3t_2B_*/2+(2t_1+kb_0)V_*/4 + k\sqrt{45 V_* V_{2*}}/8$。二次交错项用 $H Q H\le b_0 H^2$，三次项用 $\|H\|H^2$。
* 第二项至多 $knB_*$。因为 $\sum_{i\in A}e_i(s)^2=k$，其中 $e_i$ 为实归一基，$J'_i=\Pi M_{x e_i}\Pi$。
* $\sum_{i\in A}\|P J_i\|^2\le\operatorname{tr}(PJ^2)$，交叉项用 $\sum_{i\in A}\|J'_i Px\|^2\le k\int x^2(Px)^2\le4 k B F$。最后括号除 $\mu$ 后至多 $J_2(P)/\mu+4\sqrt{kB_* J_2(A)/\mu}$，其中 $J_2(A)=t_2+t_1 w+34k/4$ 沿用 [082](../../../research082/proof.md) 的 $EV<34$。

## 4. 高斯倾斜和余项

在星号条件律下，同点偶数阶 $k$ 的 $Z$ 矩至多 $m(k)=(k-1)!! n_z^{k/2}(1+2k b_j/n_z)$。这是对 $Z_u^2$ 分部并用 $u(s)^2\le2$。不同点共 $k$ 次积的绝对矩用 Hölder 也可用该数。

用新协方差 Wick 排序。三阶量 $\int a :Z^3:$ 的系数中若至多有一条腿乘谱因子、因子上端 $m$（取 1 或 $b_0$），它在星号条件律下的二范至多 $C(m)\|a\|$，其中

$$
C(m)^2=6 b^3 m^2 N_3 + 2 b_j\cdot 2 b^2\cdot9m^2\cdot2 n .
$$

这里 $a$ 在原频带，$N_3=7009$ 是保留动量为和的有序三元组最大计数。首项为原高斯三阶等距。对 $Z_u^2/b_j$ 分部，二次导数和三阶原项正交，只加 $2b_j$ 倍一阶导数平方。导数有三个位置，若落在 $QZ$ 则 $Qu=qu$，否则谱因子仍保留。二阶动量和最多 $n$ 个，$\|a u\|^2\le2\|a\|^2$，给出末项。

[correction](rejection.py) 中 $e$ 上包 $\|U+L\cdot Z\|_{2,*}$，按以下六项求和，

1. $\sqrt{B_*} C(1)/3$，对应 $\int x:Z^3:/3$。
2. $(n_z-n)\sqrt{3 b B_*}$，对应新旧收缩差。
3. $(h/4)\sqrt{B_*}[C(b_0)+(n_z b_0+2\operatorname{tr}(Q C_Z))\sqrt{3b}]$，对应 $\int x Z^2 QZ$。
4. $(h/12)\sqrt{G_2}[C(1)+3n_z\sqrt{3b}]$，对应 $\int G Z^3$。
5. $(h/8)\sqrt{\sqrt{V_* V_{2*}}\,m(6)}$，对应 $D_0\cdot\Pi(x^2Z)$。空间 Cauchy 后用 $B V\le V^{3/2}$。
6. $(h^2/48)\sqrt{B_*m(10)}$，对应 $D_0\cdot\Pi Z^3$。

计算 $B_1$ 时令 $s_i=\operatorname{tr}(Q^i C_Z)$。则

$$
\begin{aligned}
\|\|QZ\|\|_{4,*}^4&=s_2^2+2\operatorname{tr}(Q^4 C_Z^2)+4b_j q^2 s_2+8 b_j^2 q^4,\\
\|\|R\|\|_{4,*}&\le \|\|QZ\|\|_{4,*}+
 (V_{2*} m(4))^{1/4}/2+(h/12)m(12)^{1/4},\\
\|G\cdot D_0\|_{2,*}^2&\le m(4) E_F B\|G\|^2,\qquad
E_*\|D_0\|^4\le V_*m(8).
\end{aligned}
$$

## 5. 只对依赖场的部分做有号分部

写 $g=\|C_Z^{1/2} L\|,\ \eta=\sqrt{2/\pi}$。给定 $x$ 后按一个高斯方向条件化，

$$
E_{*|x}|L\cdot Z|=\eta(g+b_j(L\cdot u)^2/g).
$$

零分母取零。故 $l=\eta L_*-e,\ a=\sqrt{b T+2 b_j T_j}+e$ 即可，条件绝对均值的二范上端为 $a_0=\eta\sqrt{b T+3 b_j T_j}+e$。$c$ 可取 $\sigma_G\sqrt{a_0^2-l^2}$。以下给出更好的值。

有 $\operatorname{sd}_F(g)\le s=\sqrt{bT-L_*^2}$。对 $\delta$ 分部，令 $g_c=g-E_F g$，则

$$
\operatorname{Cov}_F(g,\|G\|^2)
=E_F G\cdot\nabla g+E[g_c G\cdot Px]/\mu+\tfrac n2\operatorname{Cov}_F(g,B).
$$

后两项至多 $(\sqrt{2(2q+w)/\mu}+n\sigma_B/2)s$。首项用 $G\cdot\nabla L=J^2G+\Pi(xG^2)-nG$。对 $g$ 可先用 $\sqrt{g^2+\epsilon}$ 再取极限。由 $\|\Pi(xG^2)\|\le45^{3/4}V^{1/4}\|G\|^2$ 及 Cauchy 得上端

$$
\sqrt b\left[
 (b_0+\sqrt{45 V_*}/2)(\sqrt T+n\sqrt{B_*})
 +45^{3/4}V_*^{1/4}\sqrt{G_2^2+\sigma_G^2}+n\sqrt{G_2}
\right].
$$

把此协方差上端加 $\sqrt{b_j T_j}\sigma_G$，整体乘 $\eta$ 后加 $e\sigma_G$，就是 [signed](rejection.py) 的 $c$。在 [复算](rejection.txt) 中，(1) 的指数总计大于 −.239294，$l>3692.10$，扣减超过 $1.11795\cdot10^{-5}$。此为原门上的下界，未改变接受率。
