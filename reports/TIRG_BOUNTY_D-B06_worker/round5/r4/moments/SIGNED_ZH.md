# D-B06　零外场负质量窗中的有符号非零模反馈

**若原 M1 的零动量磁化率在 $-.25\le\tau\le 0$ 发散，非零模必须给零模提供严格正的反馈。只靠零模自己的非高斯涨落、三阶偏度或稀有第二相，无法实现这项发散。** 所需反馈在大盒中至少为 $.011-o(1)$，单位为 $s=9t_{\rm phys}$ 的逆时间。该条件允许有偏、多峰的零模边缘，允许非零模的平均补偿任意变号。

这是对真实三维连续稳态的解析必要条件。还没有证明实际反馈小于阈值。磁化率与原二阶矩长度仍须区分，本篇未定位临界点，未验证五帧信息标度。

## 1　定理

使用前轮 D-B06 的 SCALE_ZH.md 和 FEEDBACK_ZH.md 的几何。空间环面 Haar 测度归一，$D=\nabla/R$，实 Fourier 球 $|k|\le R$ 含零模，$V=R^3$，$\tau=r_R/R^2$。取正驱动 $a=.18\sqrt3$ 的原单臂，负驱动由反场等价。
$$
 d\psi=[9D^2\psi-\tau\psi-\Pi\psi^3/18+a\Pi|D\psi|^2]ds
       +\sqrt{2/V}\,dB.
$$
所有期望取上述原稳态。写
$$
 q=\int\psi,\quad m=Eq,\quad u=q-m,\quad S=Eu^2>0,\quad \eta=\psi-q,
$$
$$
 A=\int\eta^2,\quad X=EA,\quad C=\int\eta^3,\quad
 G=\int |D\eta|^2,\quad g=EG,\quad F=aG-C/18.
$$
$A,F$ 只由非零模构成。定义
$$
 T=\frac{\operatorname{Cov}(q,q^3)}S,\qquad
 \mathcal D=\frac{\operatorname{Cov}(q,F)-\operatorname{Cov}(u q,A)/6}{S},\qquad
 L=\tau+X/6+T/18.
$$
这里 $L$ 是一个速率，盒长另记 $L_{\rm box}=2\pi R/9$。$\mathcal D$ 就是 SCALE 第 2 节的非零模反馈，保留了 $A$ 乘 $q$ 的项。由零模漂移 $b_0=F-(\tau+A/6)q-q^3/18$ 及稳态测试 $u^2/2$，
$$
 L=\frac1{VS}+\mathcal D. \tag{1}
$$

**定理。** 只要 $\tau\ge-t$，下表所列各行均有 $L>\ell$。前八行对每个 $R\ge10^5$ 成立。后几行直接使用所列整数球的精确谱。$R\ge10^5$ 是几何余量的保守适用域，绝非建议模拟规模。

| 截断 $R$ | $t$ | $\ell$ |
|---|---:|---:|
| $\ge10^5$ | .26 | .002 |
| $\ge10^5$ | .25 | .011 |
| $\ge10^5$ | .24 | .015 |
| $\ge10^5$ | .20 | .040 |
| $\ge10^5$ | .15 | .065 |
| $\ge10^5$ | .10 | .100 |
| $\ge10^5$ | .05 | .135 |
| $\ge10^5$ | 0 | .170 |
| $3,6,7,8,10,12$ | .25 | .010 |
| $4$ | .25 | .003 |
| $5$ | .25 | .008 |

以 $\Lambda=\tau+E\int\psi^2/6$ 表示平均瞬时恢复率。上轮 FEEDBACK 的 $\mathcal B_0$ 包含纯零模的反馈，
$$
 \mathcal B_0=\mathcal D+\frac{3E q^2-T}{18}
 =\Lambda-\frac1{VS}.
$$
这次给出 $\mathcal B_0-\mathcal D<\Lambda-\ell$。即使零模偏度恰好朝抵消 $\Lambda$ 的方向变化，单靠它也不够。前轮 SCALE 第 4 节的 $.0097$ 要求平均补偿 $\bar F\ge-.010$，本表对 $R\ge10^5$ 的 $.011$ 和 $R=3$ 的 $.010$ 均已去掉这项假设。若 $\mathcal D\le\ell-\epsilon$，则 $VS<1/\epsilon$。若原 $r=S/S_1-1>0$，由 SCALE 的两模等式还得
$$
 \mathcal D+\Delta/r>\ell-1/(9\xi_{\rm 2nd}^2).
$$
没有估计 $\Delta/r$ 时，后式不能单独限制 $\xi_{\rm 2nd}$。

## 2　只需检查两个有方向的非零模统计量

令 $\zeta=uq-S$，$[x]_+=\max(x,0)$。写
$$
 d_F=\frac{[E(u F)]_+}{\sqrt S},\qquad
 d_A=\frac{[-E(\zeta A)]_+}{\sqrt{E\zeta^2}}.
$$
这两个分量分别至多为 $\operatorname{sd}(E[F\mid q])$ 和 $\operatorname{sd}(E[A\mid q])$。它们只取有利于零模放大的一侧。令 $c_j=Eu^j$。直接展开 $T=3m^2+3mc_3/S+c_4/S$ 并用 $c_4/S-S\ge(c_3/S)^2$，得到
$$
 T\ge S+3m^2/4,\qquad
 c_4-S^2\le4S(T-S),\qquad
 E\zeta^2\le\tfrac43 S(T-S). \tag{2}
$$
第二式和第三式分别用 $(2m+c_3/S)^2\ge0$ 和 $(3m+c_3/S)^2\ge0$。因此
$$
 L\sqrt S \le \frac1{V\sqrt S}+d_F+\sqrt{2(L+t)/3}\,d_A.
$$
用 $L>\ell$ 和 $\sqrt{L+t}/L$ 的单调性，
$$
 \boxed{\ \mathcal B_0\le\Lambda-\ell+
 \frac{d_F+\sqrt{2(\ell+t)/3}\,d_A}{\sqrt S},\qquad
 \sqrt S\le\frac1{\sqrt{\ell V}}+
 \frac{d_F+\sqrt{2(\ell+t)/3}\,d_A}{\ell}.\ } \tag{3}
$$
后式由二次根上界得到。例 $-.25\le\tau\le0$，$R\ge10^5$ 时，
$$
 \sqrt S\le 1/\sqrt{.011 V}+91d_F+38d_A .
$$
故 $VS\to\infty$ 要求 $d_F+\sqrt{.174}\,d_A\ge(.011-o(1))\sqrt S$。若两个条件均值的方差均为 $O(V^{-1})$，零模磁化率有界。若两者仅为 $o(1)$，则也足以排除不趋零的宏观 $S$。这两条均为条件推论，尚未证实这两个统计量在实际低质量极限中的大小。

## 3　反设恢复项很小，同时约束立方根和尾部

下证表中结论。反设 $L\le\ell$。令
$$
 k=18(\ell-\tau)-3X\ge T,\qquad P(y)=y^3-ky .
$$
则 $\operatorname{Cov}(q,P(q))\le0$。若 $|E P(q)|>2(k/3)^{3/2}$，立方方程 $P(r_*)=EP(q)$ 只有一根，且 $|r_*|>2\sqrt{k/3}$。但
$$
 (q-r_*)[P(q)-P(r_*)]=(q-r_*)^2[(q+r_*/2)^2+3r_*^2/4-k]
$$
的期望严格正，矛盾。由 $E b_0=0$ 得
$$
 18a g\le 2(k/3)^{3/2}+18\ell m+E C+3\operatorname{Cov}(q,A). \tag{4}
$$
同时 (2) 给 $E q^2\le4k/3$。把 $X$ 放入区间 $[x,x_+]\subset[0,6(\ell+t)]$，记
$$
 H=18(\ell+t)-3x,\qquad l=\ell+H/6,\qquad Z_+=6(l+t)=x+4H/3.
$$
于是 $k\le H$，$\Lambda=\ell-k/18+Eq^2/6\le l$，且 $z=E\int\psi^2=X+Eq^2\le Z_+$。全过程未设 $q$ 接近单相，亦未把 $c_4/S$ 当作小量。

## 4　只去掉非零模的得分

取 $Z=\int\psi^2$，$Y=E\int(\psi^2-z)^2$，$v^2=\operatorname{Var}Z$。沿实正交 Fourier 坐标 $e_i$，设 $f_i=-\partial_i\log\rho$，$I_i=Ef_i^2$，$h_i=9|k_i|^2/R^2$。用前轮 SCALE 第 4 节的方向得分恒等式，
$$
 E\|\nabla f_i+(V/2)\partial_i b\|^2=V^2 E\|\partial_i b\|^2/4,
 \quad E\partial_i f_i=I_i .
$$
这里 $b$ 为全场漂移。该恒等式来自微分稳态方程后以得分的截断作测试，截断放开的证明仍按 SCALE 第 4 节。有限维四次耗散、非退化噪声确保所需稳态矩、光滑密度与分部积分。由单向投影和 Jensen，
$$
 \frac{I_i}V\le c(h_i;\Lambda,Y,g),\qquad
 c(h;l,y,b)=\frac{h+l+\sqrt{(h+l)^2+y/36+.0144\,h b}}2 . \tag{5}
$$
为核对系数，$\partial_i b=\Pi[-(h_i+\tau+\psi^2/6)e_i+2a D\psi\cdot D e_i]$。平移对称消去交叉期望，立方群对称给 $E[D\psi(D\psi)^T]=g I_3/3$。去掉投影后的主动平方项因而为 $4a^2h_i g/27=.0144 h_i g$。这是本次相对早先粗界的各向同性改进。

仅对 $i\ne0$ 求和，写
$$
 U=\sum_{i\ne0}e_i f_i/I_i,\quad W=\eta-U,\quad
 J=\sum_{i\ne0}1/I_i,\quad g_*=\sum_{i\ne0} h_i/(9I_i),\quad d_*=X-J .
$$
用 $\langle\cdot\rangle=E\int\cdot$。分部积分给
$$
 \langle U^2\rangle=J,\quad\langle UW\rangle=0,\quad\langle W^2\rangle=d_*,
 \qquad \langle |DW|^2\rangle=g-g_*.
$$
特别地，$\langle (\psi^2-Z)U\rangle=2mJ$，$\langle u\eta U\rangle=0$。后者用 $\partial_i u=0$，保留零模得分会破坏这个简式。展开后
$$
 E C+3\operatorname{Cov}(q,A)+2m d_*
  =\langle(\psi^2-Z)W\rangle+\langle u\eta W\rangle . \tag{6}
$$
左边的 $2m d_*$ 在下文分别按两种符号支付。

第一项在与 $W$ 配对前可减去 $2mU$，费用至多 $\sqrt{d_*(Y-v^2-4m^2J)}$。第二项费用至多 $\sqrt{d_* E(u^2 A)}$。用 $A=Z-q^2$，$E(u^2q^2)\ge S^2$ 及 (2)，
$$
 E(u^2 A)\le S(Z_+-S)+2v\sqrt{S(H-S)}.
$$
给定 $p>0$，应用 $(\sqrt a+\sqrt b)^2\le(1+p)(a+b/p)$。先对 $v$ 配方，再对 $S$ 配方，
$$
 \begin{aligned}
 -v^2+2v\sqrt{S(H-S)}/p &\le S(H-S)/p^2,\\
 (1+p)[S(Z_+-S)/p+S(H-S)/p^2]&\le (Z_++H/p)^2/4 .
 \end{aligned}
$$
合并 (4)、(6) 得到关键的有符号约束
$$
 18a g\le 2(H/3)^{3/2}+(18\ell-2d_*)m+
 \sqrt{d_*\left[(1+p)(Y-4m^2J)+(Z_++H/p)^2/4\right]}. \tag{7}
$$
以上保留了非零模的真实得分与零模的联合律。没有假设它们服从乘积测度。

## 5　由零模以外的得分控制径向方程

写 $n=\#B_R/V$。径向稳态方程给
$$
 Y=18n-18\tau z-z^2-162g+9a\langle(\psi^2-z)(-D^2\psi)\rangle .
$$
$U$ 在最后一项内贡献 $2m g_*$，余下 $W$ 的二阶空间导数二范平方至多 $g-g_*$。用 $-162b+9a\sqrt{Y b}\le a^2Y/8$ 得
$$
 \epsilon Y\le18n-18\tau z-z^2-(162-18a m)g_*,\qquad
 \epsilon=1-a^2/8=.98785 . \tag{8}
$$
另由径向方程 $\tau z+(1/18-a^2/16)z^2+8g\le n$，故
$$
 g\le g_+=\left[ n_++t^2/(4(1/18-a^2/16))\right]/8 ,
$$
其中 $n_+\ge n$。上一不等式用 $a|\int\psi|D\psi|^2|\le G+a^2\int\psi^4/16$。

置 $A_+=5.613>18a>5.6118=A_-$，$y_*=\min(9t,Z_+)$，$P_0=18n_++18t y_*-y_*^2$。设已得 $J\ge j,\ g_*\ge b$，初始可取 $j=b=0$。若 $j>x_+$ 则矛盾。否则 $m^2\le Z_+-j$，$162>A_+\sqrt{Z_+}$。式 (8) 给
$$
 Y\le Y_+=\frac{P_0-(162-A_+\sqrt{Z_+-j})b}{\epsilon}.
$$
在 (5) 置 $l,Y_+,g_+$，逐模取倒数求和得到下一对 $j,b$。脚本做六次，均为单向严格包围，未要求收敛。

## 6　有理数闭合

最后一对 $j,b$ 给 $d=x_+-j\ge d_*$。取 $p=.38$，设
$$
 c=A_+b/\epsilon,\quad K_-=(1+p)(P_0-162b)/\epsilon+(Z_++H/p)^2/4,\quad
 K_+=K_-+(1+p)c^2/(16j).
$$
若 $m\ge0$，(8) 使 (7) 根号内的方括号至多
$K_+-4(1+p)j(m-c/(8j))^2$。若 $m<0$，可直接丢掉 (8) 右端的负项 $18a m g_*$，方括号至多 $K_--4(1+p)j m^2$。令 $N=[2d-18\ell]_+$。于是 (7) 右端除 $2(H/3)^{3/2}$ 外的部分至多
$$
 \max\{\min(B_1,B_2),\min(B_3,B_4)\},
$$
$$
 \begin{aligned}
 B_1&=18\ell\sqrt{4H/3}+\sqrt{dK_+},\\
 B_2&=18\ell c/(8j)+\sqrt{[d+(18\ell)^2/(4(1+p)j)]K_+},\\
 B_3&=N\sqrt{4H/3}+\sqrt{dK_-},\\
 B_4&=\sqrt{[d+N^2/(4(1+p)j)]K_-}.
 \end{aligned}
$$
第一、三式直接用 $|m|\le\sqrt{4H/3}$。第二、四式以二分量 Cauchy 同时处理 $m$ 线性项和带负平方的根号。

**精确几何。** 小盒按每个 $|k|^2$ 的整数点数直接求和，$n_+=n$。对 $R\ge10^5$，置 $e=10^{-5}$，$\alpha=1-2e$。中心为 $k/R$ 的立方格胞内，半径误差至多 $\sqrt3/(2R)<e$，故可取 $n_+=4.189$。将 $r\in[0,1]$ 映至半径 $e+\alpha r$，所经格胞均有 $0<|k|/R\le1$。在 $r\in[r_-,r_+]$ 的球层上有 $\alpha r_-\le |k|/R\le r_++2e$，该层体积至少为 $4\pi\alpha^3(r_+^3-r_-^3)/3$。于是 $j$ 的每段下界是此体积除以 $c(9(r_++2e)^2;l,Y_+,g_+)$，对 $b$ 再乘 $\alpha^2 r_-^2$。相邻层虽可落入同一格胞，按交体积计数的总权重不超过该胞体积。共取 1024 个等半径段。

**复算。** 同目录执行 `python signed.py`。脚本以 $1/200$ 将 $X\in[0,6(\ell+t)]$ 分段，端点、平方根包围及各谱和均用整数或有理数。圆周率由 Machin 恒等式与交错级数包围。每一段满足 $j>x_+$ 或
$$
 A_- b-2(H/3)^{3/2}-\max\{\min(B_1,B_2),\min(B_3,B_4)\}>0,
$$
两者都与反设矛盾，定理得证。对 $R\ge10^5,t=.25,\ell=.011$ 的 314 段，有 114 段进入最后检验，最小余量向下取整到六位为 $.059854$。对 $R=3,t=.25,\ell=.010$ 该值为 $.080765$。所有行见 signed.log。数值余量只用于验算不等式，不是物理观测的置信区间。

本证书未生成轨迹，未取用确认集，未核定初态、时间步或电影似然误差。D-B06 的实际临界定标与 Gate D 仍未解决。
