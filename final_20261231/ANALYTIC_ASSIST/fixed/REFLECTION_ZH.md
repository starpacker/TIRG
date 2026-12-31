# 全初态混合时间与真实记忆的显式体积指数上界

原 M1、尖球、零场、$a=.18\sqrt3$、$V=R^3$、$D=1/V$、$0\le\beta=-\tau\le .234$。对任意初态 x,y 构造同一原过程的反射耦合，相遇时刻记为 $\sigma$。以下常数一致于质量、盒长和起点。对所有充分大盒，
$$
 \sup_{x,y} E_{x,y}\sigma\le C V\exp(4.732 V\beta^2),
 \quad \int_0^\infty\|P_t-\mu\|_{2\to2}\,dt
 \le C' V\exp(4.732 V\beta^2).                                  \tag{1}
$$
这里 $\mu$ 在算子中指取稳态平均。这给出**全部真实归一化绝对积分相关时间**的上界，包括高维隐藏方向。高斯噪声仅作耦合，未更换任何边缘动力学。

连同[可观测时钟](../fixed_test/OBSERVED_CLOCK_ZH.md)，对零模有
$$
 T_m\le C V^2(1+\log V)\exp(4.732 V\beta^2).
$$
因此沿**任意** $\beta\to0$，包括比任何对数负幂都慢的路径，[时钟或载荷](../fixed_bias/CLOCK_OR_LOAD_ZH.md) 的 $E[G\kappa]$、$E[\Lambda\kappa]$ 下极限分别至少为 .3459、6.02447112。更强地，存在固定 $\beta_*>0$，对 $0\le\beta\le\beta_*$ 仍如此。事实上该文热尾概率 $\Pr(G<.3459)\le e^{-2c_0 V}$ 中 $c_0>0$ 与质量无关，$E\kappa^2=T_m/\chi$，$\chi$ 有一致正下界，取 $4.732\beta_*^2<2c_0$ 即可。这里没有给出 $\beta_*$ 的实用值。对固定 .15625、.234，上界仍随体积指数增长。

## 1. 同步差的三次恢复力

令 $s=.066$，$K=-\Delta$，$G_s=I-sK$，$H=G_s^{-1}$。写 $w=X-Y=G_s v$，$r^2=\langle w,H w\rangle$，$J=\langle v,G_s K v\rangle$，则 $\|w\|^2=r^2-sJ$，$0\le J\le r^2$。在中点 $Z=(X+Y)/2$ 精确展开，记 $b$ 为实际漂移，
$$
 b(X)-b(Y)=Db(Z)w-Pw^3/72.
$$
由[共同度量配方](../tangent/SYNC_HARDY_ZH.md) 的第一节，$\langle v,Db(Z)w\rangle\le\beta r^2-\delta J$，$\delta=9-6a^2/s>0$。此处不对随机 Z 取平均。

每个坐标方向的二阶带限 Bernstein 界给 $\|K u\|_4\le3\|u\|_4$，故 $v=\sum_{n\ge0}s^n K^n w$ 在四范数收敛。因 $\langle Kw,w^3\rangle=3\int w^2|\nabla w|^2\ge0$，保留一阶并以 Hölder 控制其余项，得到
$$
 \langle v,w^3\rangle/72\ge c\|w\|_4^4\ge c(r^2-sJ)^2,\qquad
 c=\frac{1-9s^2/(1-3s)}{72}.
$$
因此距离的径向漂移至多为
$$
 F(r)=\beta r-c r^3+(2sc r^2-\delta)_+r .
$$
置 $r_*^2=\delta/(2sc)> 90$。在 $[0,r_*]$ 上 $F=\beta r-cr^3$，过零点 $r_b=\sqrt{\beta/c}<5$ 后严格递减。超过 $r_*$ 后 $F=(\beta-\delta)r-c(1-2s)r^3$ 也严格递减，且 $r\ge10$ 时 $F\le-.005r^3$。

## 2. 反射距离的一维比较

在相遇前用 $dW$ 和 $(I-2ee^T)dW$ 分别驱动两个过程，$e=w/\|w\|$ 是原欧氏单位向量。相遇后同步。反射矩阵正交，离开对角线系数光滑，两个边缘各自非爆炸。若距离趋零，在首次相碰处连续接成同一路径。这可由停在 $r=\epsilon$ 的解取递减阈值极限，因反射噪声有界，有限时间内两条路径都可连续延拓。差噪声与 w 平行，距离的 Itô 二阶修正为零。一维噪声系数是 $\sqrt{8D}\,r/\|w\|\ge\sqrt{8D}$。

令 $B(r)=\int_0^r F(u)du$，$U(0)=0$，
$$
 U'(r)=\frac1{4D}\int_r^\infty
    \exp((B(z)-B(r))/(4D))\,dz .
$$
有 $4D U''+FU'=-1$，$U'>0$。$F\ge0$ 时直接得 $U''<0$，$F<0$ 时由之后单调递减有 $U'\le-1/F$，仍有 $U''\le0$。故实际耦合中 $U(r)$ 到相碰前的漂移至多 $-1$。停在 $\epsilon$、大半径和有限时间，依次去截断即得 $E\sigma\le U(\infty)$。

任意 $z\ge r$ 满足 $B(z)-B(r)\le B(r_b)=\beta^2/(4c)$，因为 F 的正部只在 $[0,r_b]$。对 $r\le10$，将积分分在 10，尾部用 $F(z)\le-5$，得 $U'\le(10/(4D)+1/5)e^{V\beta^2/(16c)}$。对 $r>10$ 用 $U'\le200/r^3$。积分即得 (1) 首式，$1/(16c)<4.732$。

## 3. 从相遇到有号与绝对时钟

取 $t_0=2U(\infty)$，由 Markov 不等式和耦合的 Markov 性，$\sup_{x,y}{\rm TV}(P_t(x),P_t(y))\le2^{-\lfloor t/t_0\rfloor}$。于是 $P_t-\mu$ 的无穷范数算子界为上述值的两倍，一范数算子界为 2，均相对于真实稳态。插值得二范数界，积分即得 (1)。归一化协方差由 Cauchy 控制，不要求自伴性。反射法在固定负质量仍留有正势垒，不能据此宣布体积一致混合或 Gate D 通过。

