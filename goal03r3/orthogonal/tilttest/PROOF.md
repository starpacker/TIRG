# 完整母函数下的仿射试探极限

原 A 截幅功率差和 B 截幅三腿差各自提供了一个带方向的观测。即使能精确积分这些统计量的完整分布，用它们分别作任意仿射 Donsker–Varadhan 试探，仍只能返回很小的 KL 下界。

这里沿用 [A 反向检验](../ceiling/PROOF.md) 和 [B 反向检验](../../weakdual/ceiling_b/PROOF.md) 的全部条件，含额外单侧风险合计 $3e^{-18}$、数值行双侧保护和存档对数精度。适用范围为原离散核、被动初态、48 步制备、16 步观测窗和带噪五帧。没有新抽样或时步外推。以下不限制全电影 KL、非线性试探或其他观测量。

## 1　结论

分别固定上述两个实际截幅统计量之一为 $C$，反演后等于 $-C$。令 $P$ 为正向电影的实际观测边缘。对任意 $tC+\text{常数}$，变分右端为

$$
F(t)=t\mu-\log E_P e^{-tC},\qquad \mu=E_P C.
$$

它凹，$F(0)=0$，$F'(0)=2\mu>0$，故只需上包 $t>0$。有

$$
\sup_t F_A(t)<9.42054\cdot10^{-8},\qquad
\sup_t F_B(t)<3.66933\cdot10^{-4}.
$$

这两项上包的是一个**下界公式的最大返回值**。[两矩最优通用不等式](../ceiling/PROOF.md) 限制的是只掌握前两矩时的推理。这里允许变分计算使用原分布的全部高阶矩。若上端固定取 $.0034384722,.0103871893$，则用这两组仿射下界时 $W_R>17.19136$，取[回执](tilts.txt)中未截短端点。此值只作分辨率例示。

## 2　A 端由边界点和一个内点控制

取 $u=1.280266\cdot10^{-5}, M=.0034999946,b=2.36$。由 [A 反向回执](../ceiling/reverse.txt) 知 $\mu<u,\ E C^2>M,\ |C|\le b$。记

$$
x=\frac{ub-M}{b-u},\quad
p=\frac{u-x}{b-x},\quad q=\frac{-u-x}{b-x}.
$$

这里 $-b<x<-u<0$。在 $x$ 以函数值和一阶导数、在 $b$ 以函数值，对 $f(z)=e^{-tz}$ 作二次插值。令

$$
Q(z)=f(x)\{1-t(z-x)+a(z-x)^2\},\qquad
a=\frac{e^{-t(b-x)}-1+t(b-x)}{(b-x)^2}.
$$

三阶插值余项由 $f'''<0$ 和 $(z-x)^2(z-b)\le0$ 得 $f(z)\ge Q(z)$。又 $0\le a\le t/(b-x)$，一次项系数与 $-t-2ax\le-t(b+x)/(b-x)<0$ 同号。因此以 $u,M$ 代入 $E Q(C)$ 给出下端。把这两个矩写成在 $x,b$ 上概率 $1-p,p$ 的二点律，即得

$$
E e^{-tC}\ge (1-p)e^{-tx}+p e^{-tb}.
$$

对此下端取负对数后加 $tu$，在倾斜后的右点概率等于 $q$ 时达到最大。上包值恰为 $q\log(q/p)+(1-q)\log[(1-q)/(1-p)]$。这也给出只用 $u,M,b$ 约束时的尖锐上端，二点律仅用于插值最优性。

## 3　B 端的偶凸下包

令 $Y$ 为原四边平均的三腿含噪读数，$C=\operatorname{clip}(Y,\pm b)$，$b=.48$。$X$ 是同一三腿在真实隐场上的无噪读数，即 $E[Y\mid\text{场}]$。用 [B 回执](../../weakdual/ceiling_b/reverse_b.txt) 的方向，取 $u=1.222227\cdot10^{-5}>\mu$。这里 $E C^2$ 的现有下端小于 $2ub-u^2$，仅照搬第 2 节会使 $q<0$。故需把二矩与单三角四矩通过同一个非负权联系。

记 $d(z)=e^{-z}-1+z$，$\phi_t(z)=d(t|z|)$。有 $d(tz)\ge\phi_t(z)$，$\phi_t$ 非负、偶、凸且为 $t$-Lipschitz。用 [原 TV 上端](../../adjoint/power_tv.md) $\delta=3.26155\cdot10^{-8}$ 从 K 换回 H 时只付 $tb\delta$，因 $\phi_t(C)\in[0,tb]$。对场与噪声同时反号，$\phi_t(C)$ 不变，可在 H 使用 [偶似然](../ceiling/PROOF.md) $W$。取 $k=.94062,\ s=.022949,\ V=\min(k,W)$，故 $\|k-V\|_{2,0}\le s$。下标 0 指可逆被动参考。由 $\phi_t(C)\ge0$，可在积分中把 $W$ 换成 $V$ 作下端。

因 $(r-b)_+\le27r^4/(256b^3)$ 对 $r\ge0$ 成立，先去截幅，再对独立读出噪声作条件 Jensen，得到

$$
E_K e^{-tC}\ge 1-t(u+c)+E_0[V\phi_t(X)],\quad
c=b\delta+\frac{27k}{256b^3}L,\qquad E_0 Y^4\le L.
$$

$V$ 只依赖被动参考记录。取 $L=4b^2\cdot2.608136\cdot10^{-8}$，来自 [B 原截幅损失程序](../../weakdual/ceiling_b/reverse_b.py) 中 clipcost 的未截幅四阶上端。由 [B 逆向四步传播](../../weakdual/ceiling_b/retained.py) 和 [十二三角价格](../capacity/PROOF.md) 有

$$
E_0 V X^2\ge m=k\cdot1.7023895\cdot10^{-6}-s\cdot1.80443\cdot10^{-5}.
$$

这里 $V$ 保持立方对称，可以先对同一轨道的十二个 $X^2$ 取平均，再用 Cauchy。不对实际读数作平均。第 4 节另给 $E_0 X^4\le l^2,\ l=4.17842\cdot10^{-5}$，此时必须是**单三角**四阶界。

用 $V X^2$ 加权归一化后的概率测度，$E|X|$ 至多 $\sigma=\sqrt{k l^2/m}$。函数

$$
\frac{d(tr)}{r^2}=\int_0^t(t-v)e^{-vr}\,dv
$$

在 $r\ge0$ 递减且凸，零点连续延拓。再次 Jensen 得

$$
E_0[V\phi_t(X)]\ge m d(t\sigma)/\sigma^2,\quad
F_B(t)\le tu-\log w(t),\quad
w(t)=1-t(u+c)+m d(t\sigma)/\sigma^2 .
$$

[区间脚本](tilts.py) 核对 $m>1.18720\cdot10^{-6},\ \sigma<.037193,\ c<3.722\cdot10^{-8}$。在 $0\le t\le T=165$，由 $0\le d(t\sigma)\le t\sigma$ 有 $|w-1|\le h=T\max(u+c,m/\sigma-u-c)<1$。在 $T$ 处 $Tu-\log w(T)<0$，由原 $F_B$ 的凹性，$t>T$ 不可能改善。先以 $\log w\ge w-1-h^2/[2(1-h)]$ 上包目标，用 $a=(2u+c)\sigma/m<1$ 得显式粗界

$$
\sup F_B\le \frac{m}{\sigma^2}[a+(1-a)\log(1-a)]+\frac{h^2}{2(1-h)}
 <.000372206.
$$

最后令 $g=u w-w'$，则 $g'\le u(m/\sigma-u-c)-m e^{-T\sigma}<0$，$g(0)>0>g(T)$。以 105 步二分夹住零点，在整个夹区间上评价 $tu-\log w(t)$，得到第 1 节的上端。

## 4　单三角四矩

[bound.py](bound.py) 采取 [capacity 第 2、3 节](../capacity/PROOF.md) 给定起场的完整接受次数分解。只保留一个实三角，故在相关公式中不存在跨三角的项，原对角项乘 12。在该文的 $p_2,u,b_2$ 记号下，单三角条件二矩的平方和条件方差两项分别使用

$$
\operatorname{diag}=(p_2+2u+b_2)/4,\qquad
\operatorname{var}=(2p_2+16u+5b_2)/4 .
$$

截条件质量时保留 $A V-B\,\mathrm{tr}^2$ 的负项，逐一验证 36 个系数非负才代入裸联合矩。单三角的条件二矩阵是一维，其平方的界同样采用 $\operatorname{diag}$。原八阶例外界和 [漂移余项](../FOURTH.md) 本已对单三角成立。最后用 [标量两次被动分块](../CONTRACTIONS.md) 的 $(1+\sqrt2)\sqrt{a^2+b^2}/8$，其中 $a,b$ 为单边四范平方及条件二矩的二范上端。[结果](bound.txt) 中第 5 组参数 $(5.6,265,2.2)$ 给出所用 $l$。全部八个切点采用既有确定性门上端。

## 5　复算

先按第 1 节所引 A、B 反向证书分别复算，再在本目录运行

    python -B -X utf8 bound.py
    python -B -X utf8 tilts.py
    python -B -X utf8 check.py

[独立有限检验](check.py) 在三原子分布上核对 Hermite 下包，另用带奇偏置、独立加噪和末端截幅的离散混合检验两次 Jensen 后的指数矩下端，各 250 个倾斜点。见 [回执](check.txt)。

这是一项沿用既有单侧检验的条件诊断。它对原统计量的全部方向倾斜同时成立，无需对 $t$ 加选择风险。两套反向检验的额外条件仍须保留。
