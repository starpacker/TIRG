# 固定负质量下真实全向量 Bochner 形式的反上界

原 M1 零外场，$a=.18\sqrt3$，$R\ge60$，$\beta=-\tau\in[.15625,.234]$，$G_s=I-sK$，$.0648\le s\le.15$。沿用同目录条件投影报告的记号，$P$ 为原尖球，$K=-\Delta$，空间积分归一，$D=R^{-3}$。在完整稳态 $\mu$ 下令
$$
 \begin{aligned}
 M_s(u)&=E\langle u,G_su\rangle,\qquad
 Q_s(u)=D E\|\partial u\|_{G_s,\mathrm{HS}}^2-E\langle u,Db\,G_su\rangle,\\
 \lambda_s&=\inf_{M_s(u)=1}Q_s(u),\qquad A=E\|X\|^2,\qquad m=A/6-\beta.
 \end{aligned}
$$
这里 $Db$ 是漂移的 Jacobian，$\partial$ 是场变量导数，$\|\partial u\|_{G_s,\mathrm{HS}}^2=\sum_j\langle\partial_j u,G_s\partial_j u\rangle$。$Q_s$ 正是 $-\Re E\langle u,G_s(L+(Db)^T)u\rangle$ 的实向量形式。允许任意全场自适应向量，复数取实虚部之和。

**结论。** 在上述整个参数窗，
$$
 \boxed{\quad \lambda_s\le A/6-\beta-2.18\times10^{-8},\qquad
       A/6-\beta<\beta+.544\le .778 .\quad} \tag{1}
$$
常量零模方向的商恰为 $m$。本结论给出真实全向量形式严格低于该商的体积一致差值，并给出一个确定的二维试探空间。较小的差值来自对试探向量对角元作保守上包。证明得到的实际交叉元至少 $.017$。**不能据此断言净底为负。** 所排除的是以平均随机势 $A/6$ 直接作为全切向质量修正的做法。没有假设可逆性、热力学极限或噪声解耦。无新积分和确认集访问。

## 1. 真实矩的必要约束

记 $n=DN$，$\bar k=\operatorname{tr}K/N$，$\bar p=\operatorname{tr}\sqrt K/N$，$G=E\|\nabla X\|^2$，$H=E\int X^4$，$d=H-A^2$。这里标量 $G$ 区别于矩阵 $G_s$。用真实稳态 score $S=\partial\log p$ 定义
$$
 J=E\|S\|^2/N^2=(9\bar k+m)/n,\qquad
 GJ\ge\bar p^2. \tag{2}
$$
第一式由 $E L\log p=0$ 或稳态概率流分部得 $D E\|S\|^2=-E\operatorname{div} b$，主动项以 $\sum_j e_j\nabla e_j=0$ 消失。固定盒上同目录条件投影报告式 (3) 的尾与 score 界允许先作截断，再用 $L\log p$ 的弱分部形式。第二式来自 $E\langle S,\sqrt K X\rangle=-\operatorname{tr}\sqrt K$ 及 Cauchy。

还可直接控制点值平方的离散程度。取点值方向 $\phi_y=N^{-1}\sum_j e_j(y)e_j$，满足 $\phi_y(y)=1$。在位置与稳态联合分布上，$\langle S,\phi_y\rangle$ 的平方期望为 $J$。对 $x=X(y)$ 用
$$
 h(x)=2\sqrt A\, x(x^2-A)/(x^2+A),\qquad |h(x)|\le |x^2-A|.
$$
由于 $A>0$，令 $q=x^2/A$，则
$$
 h'(x)/(2\sqrt A)=1+(q-1)/2-(q-1)^2(q+3)/(2(q+1)^2).
$$
对方向 $\phi_y$ 分部，以 $(q+3)/(q+1)^2\le3$ 和 $E q=1$ 得
$$
 dJ\ge4A(1-3d/(2A^2))_+^2. \tag{3}
$$

最后 $E L(\|X\|^2/2)=0$ 给 $9G-\beta A+H/18-a E\int X|\nabla X|^2=n$。主动项满足
$$
 E\int X|\nabla X|^2=E\langle X^2-A,KX\rangle/2\le\sqrt{dG}/2.
$$
故由 $9a\sqrt{dG}\le d/3+(243a^2/4)G$，令 $C=162-243a^2/4$，得
$$
 d\le(3/2)(18n+18\beta A-A^2-CG). \tag{4}
$$

## 2. 格点球中保留共同的模密度

对物理格点 $\xi\in R^{-1}\mathbb Z^3$，有
$$
 4\le n\le4.38,\qquad n(1-\bar k)\ge1.6718=:B,\qquad n(1-\bar p)\le1.0477=:P_0. \tag{5}
$$
关键是对两个带权和分别估计，保留共同的 $n$。取中心格点小立方体，半径 $\delta=\sqrt3/(2R)\le .01445$。第一式由半径 $1\pm\delta$ 的球给出。第二式比较 $(1-|\xi|^2)_+$ 的立方体求和与积分 $8\pi/15$。完全在球内的格子中点值不小于平均值。边界格子中，令小立方体均匀偏移为 $u$，平均值较中点值的增加至多 $E(-2\xi\cdot u)_+\le |\xi|/(\sqrt{12}R)$。全部这类格子都位于半径 $1\pm 2\delta$ 的壳内，故总损失至多
$$
 (4\pi/3)[(1+2\delta)^3-(1-2\delta)^3](1+\delta)/(\sqrt{12}R).
$$
第三式比较 $(1-|\xi|)_+$ 与积分 $\pi/3$。只须计球内中点。非零格点处中点比平均值至多高 $E|\xi+u|-|\xi|\le1/(8R^2|\xi|)$。因格内 $|\xi+u|\le(1+\sqrt3/2)|\xi|$，非零项求和至多增 $(1+\sqrt3/2)2\pi(1+\delta)^2/(8R^2)$，原点至多增 $\delta/R^3$。这些界覆盖非整数 $R$。

令 $l=m-\beta$，则 $A=6l+12\beta$。由 (2)、(4)、(5)，当 $l\ge.544$ 时
$$
 \begin{aligned}
 J&\le j(n,l,\beta)=(9+l+\beta)/n-9B/n^2,\\
 G&\ge g(n,l,\beta)=(n-P_0)^2/[(9+l+\beta)n-9B],\\
 d&\le d_*(n,l,\beta)=(3/2)[18n+36(2\beta^2-\beta l-l^2)-C g(n,l,\beta)] .
 \end{aligned} \tag{6}
$$
在 $l=.544$，$d_*$ 随 $n,\beta$ 上升。对 $n$ 的结论来自
$\partial_n g=(1-[(9B-(9+l+\beta)P_0)/((9+l+\beta)n-9B)]^2)/(9+l+\beta)$。
$j$ 随 $n$ 下降，随 $\beta$ 上升。当 $l\ge.544$ 增大时，$d_*$ 和 $d_*j$ 对固定 $n,\beta$ 都严格下降。确实，记 $W=18n+36(2\beta^2-\beta l-l^2)$，则 $\partial_l W\le-44$，$W\le83$，$j\ge1$，$\partial_l j\le1/4$，故 $Wj$ 严格下降，而 $gj=(1-P_0/n)^2$ 不变。在 $d_*\ge0$ 的可能区间内，$j$ 上升进而保证 $d_*$ 下降。

同目录 check_bochner.py 把 $n$ 划为 19 段宽 $.02$ 的区间，$\beta$ 划为 78 段宽不超过 $.001$ 的区间。每格取 $l=.544$，以 $n$ 右端与 $\beta$ 右端计算 $d_+$，以 $n$ 左端与 $\beta$ 右端计算 $j_+$，以 $\beta$ 左端计算 $A_-$。逐格有理复核 $d_+<0$ 或
$$
 d_+ j_+<4 A_-(1-3d_+/(2A_-^2))_+^2 .
$$
这与 (3) 矛盾，故 $l<.544$。特别地 $A<6.1$，由 (4) 还得 $H<160$。以下仅用这些初等外包和 (2)、(5) 给出的 $G$ 下界。

## 3. 消去未知均值的真实试探

写 $r=s/2$，$T=G_r$，$e_0=1$，$L_0=K G_s T^{-1}$，$b=b(X)$。记 $Q_s(u,v)$、$M_s(u,v)$ 为实对称极化。选择
$$
 c=(9\beta-A/2)/n,\qquad y=X+c b,\qquad v=T^{-1} y,\qquad
 F(u,v)=Q_s(u,v)-mM_s(u,v).
$$
$F(e_0,e_0)=0$。对于任意场向量 $z$，因 $(G_s+I)/2=T$，
$$
 F(e_0,T^{-1}z)=\tfrac16 E\langle X^2,z\rangle-(A/6)E\langle e_0,z\rangle-a E\langle X,L_0z\rangle. \tag{7}
$$
真实平均恒等式 $E b_0=0$ 给 $E\int X^3=18\beta E X_0+18a G$。再对 $\int X^3$ 与 $\langle X,L_0X\rangle/2$ 取生成元期望，得
$$
 E\langle X^2,b\rangle=-2nE X_0,\qquad E\langle X,L_0 b\rangle=-D\operatorname{tr}L_0.
$$
代入 (7)，$E X_0$ 系数恰好消失，主动项留下
$$
 F(e_0,v)=a\left[3G-E\langle X,L_0X\rangle+(9\beta-A/2)\operatorname{tr}L_0/N\right]. \tag{8}
$$
由 $0\le L_0\le K$，$\operatorname{tr}L_0/N\le\bar k-.0324\bar k^2$。用 $9\beta-A/2\ge3\beta-1.632\ge-1.16325$，$m<.778$，(2) 与 (5) 可在每个 $n$ 区间 $[u,w]$ 下界 (8)。记 $k_+=1-B/w$，则
$$
 F(e_0,v)\ge a\left[2\frac{(u-P_0)^2}{9.778u-9B}-1.16325(k_+-.0324k_+^2)\right]>.017 .
$$
此处 $(n-P_0)^2/(9.778 n-9B)$ 在 $[4,4.38]$ 上递增。$v$ 依赖全部场，未要求 $v$ 是某个观测的梯度。结论用于完整 Bochner 变分底。

## 4. 无需局域漂移四阶矩的对角元上包

以下 $\|\cdot\|_*$ 为稳态与空间联合二范数。$D$ 乘拉普拉斯时 $\Delta_X$ 表示场变量拉普拉斯。先给出所用的实际矩界。

每个方向 $\|\partial_j X\|_4\le\|X\|_4$，这里 $\partial_j$ 仅在本句与紧随的解释中表示空间导数。事实上，在 $-1\le\xi\le1$ 上把 $i\xi$ 以 $e^{i\pi(k+1/2)\xi}$ 展开，系数为 $(-1)^k/[\pi^2(k+1/2)^2]$，绝对值之和为 1。因此空间导数可由绝对权和为 1 的平移表示。记 $b_a=aP|\nabla X|^2$，由 $P$ 的二范数收缩有 $\|b_a\|_*^2\le9a^2H<144$。写 $b=-\partial U+b_a$，对 $U=9\langle X,KX\rangle/2-\beta\|X\|^2/2+\int X^4/72$ 用 $E LU=0$，便有
$$
 \|b\|_*^2=E\langle b,b_a\rangle+n(9\bar k+m)\le12\|b\|_*+28,\qquad
 \|b\|_*<14 .
$$
这里 $n(9\bar k+m)<28$，故最后严格。由实际 Jacobian 的线性、三次和主动三项，及 $D\Delta_X b=-nX/3+2a n\bar k e_0$，
$$
 D E\|Db\|_{\rm HS}^2\le3n(81+H/36+4a^2 G)<35^2,\qquad
 \|D\Delta_X b\|_*<5.4.
$$
因此 $|c|\le.53$，$\|v\|_*<11$，$D E\|\partial y\|_{\rm HS}^2\le430$。由 $T^2\ge G_s$，$D E\|\partial v\|_{G_s,\mathrm{HS}}^2\le430$。

关键在于 $B_j=-E\langle v,Db\,G_j v\rangle$ 的控制。对 $\langle y,T^{-1}y\rangle/2$ 取生成元期望，由 $Ly=Db\,y+(b-Db\,X)+c D\Delta_X b$ 得
$$
 B_r=D E\|\partial y\|_{T^{-1},\mathrm{HS}}^2+
 E\langle v,b-Db\,X+cD\Delta_X b\rangle <1450 .
$$
上界只用 $T\ge.925 I$ 和 $b-Db\,X=-2b+2(\beta-9K)X+b_a$。这一步支付了漂移试探的随机势，避免对局域加权漂移另作无根据假设。

由 $G_s-4T=-3I+sK$，乘积带宽至多 2 以及
$\langle X^2v,Kv\rangle=\|\nabla(Xv)\|^2-\|v\nabla X\|^2$，有
$$
 \begin{aligned}
 B_s-4 B_r
 &\le -9(3-s)\|\nabla v\|_*^2+3\beta\|v\|_*^2
       -s\|v\nabla X\|_*^2/6+6a\|v\nabla X\|_*\|\nabla v\|_*\\
 &\le 57\|v\|_*^2.
 \end{aligned}
$$
第一行丢去非正的 $(-3+4s)\|Xv\|_*^2/6$，第二行用配方和 $\|\nabla v\|_*\le\|v\|_*$。合并得
$$
 F(v,v)\le430+4\cdot1450+(57+.234)\cdot11^2<13200.
$$
取 $\eta=.017/13200$，用 $u=e_0-\eta v$，则
$$
 F(u,u)\le-.017^2/13200,\qquad
 0<(1-11\eta)^2\le M_s(u)\le(1+11\eta)^2.
$$
这证明 (1)。若有更精确的稳态矩，可直接在 (7)–(8) 和同一试探空间中改进上界。该证明没有验证固定负质量下的临界行为，也未排除小于此上限的正底。
