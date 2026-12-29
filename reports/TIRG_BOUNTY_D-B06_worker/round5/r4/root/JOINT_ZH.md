# 有号恢复力的联合下界

在原零外场、固定驱动、三维连续 M1 真稳态下，将同轮有号定理的非零模投影和零模方差方程合用，可在更负的质量区排除纯零模抵消。大盒证明给出显式几何阈值。原开发盒及拟议尺度另按各自实际格点数给出证明，不需要它们的物理轨迹。

## 1　定理

记号依照 moments/SIGNED_ZH.md，$s=R^2t_{\rm eng}=9t_{\rm phys}$，$\tau=r_R/R^2=r_{\rm bare}/9$。以下 $L$ 表该文速率而非盒长。取 $a=.18\sqrt3$，反号臂用反场变换。写
$$
 W=q-m,\quad S=EW^2,\quad X=EA,\quad
 T=\frac{{\rm Cov}(q,q^3)}S,\qquad L=\tau+X/6+T/18.
$$
下表每行结论为 $L>D$，对 $-t\le\tau\le0$ 和给定尺寸全窗有效。$V=R^3$。前三行与零模分布的形状、方差大小无关。后四行可直接用于 $S\to0$ 的任何序列，不要求 $VS$ 有上界。

| $R$ | $t$ | $S$ 上限 | $D$ |
|---|---:|---:|---:|
| $3,4,6,12,24,48,96$ | .25 | 无 | .012 |
| $\ge10^5$ | .25 | 无 | .018 |
| $\ge10^5$ | .28 | 无 | .001 |
| $\ge10^5$ | .25 | .010 | .025 |
| $\ge10^5$ | .28 | .010 | .015 |
| $\ge10^5$ | .29 | .010 | .008 |
| $\ge10^5$ | .30 | .003 | .002 |

以 $H=aG-C/18$，$F=H-q(A-X)/6$，精确关系是
$$
 \chi^{-1}=\Lambda-\mathcal B_0=L-\mathcal D,\quad
 \chi=VS,\qquad \mathcal D=\frac{E[W F]}S .
$$
于是 $\mathcal B_0$ 要抵到 $\Lambda$，必须有 $\mathcal D\ge D-o(1)$。这个正下端并不意味着 $\chi^{-1}\ge D$。$F$ 和同目录 RETURN_ZH 相差确定常数，不影响中心量。

## 2　保留同一空间方向

令 $Z=\int\psi^2,\ z=EZ,\ Y=E\int(\psi^2-z)^2,\ p=Eq^2,\ g=EG$。以 $\langle\cdot\rangle=E\int\cdot$。沿用 SIGNED 第 4 节的**非零模**得分 $U$，
$$
 U=\sum_{i\ne0}e_i f_i/I_i,\qquad
 w=\eta-U,\quad J=\langle U^2\rangle,\quad b=\langle|DU|^2\rangle,\quad d=X-J.
$$
$w$ 是空间场，勿与零模 $W$ 混用。对每个非零模联合得分分部积分给
$$
 \langle\eta U\rangle=J,\quad \langle q\eta U\rangle=mJ,\quad
 \langle(\psi^2-Z)U\rangle=2mJ,\quad
 \langle q D\eta\cdot DU\rangle=m b,\quad
 \langle |Dw|^2\rangle=g-b.
$$
这些等式使用 $\partial_i q=0$，不要求 $q$ 和非零模独立。

关键是把两项合并以后才作 Cauchy。令
$$
 Y_1=\psi^2-Z+q\eta-3mU,\qquad B=\langle Y_1^2\rangle .
$$
由于 $\langle Y_1 U\rangle=0$，零模平均方程化成
$$
 18ag= E q^3+18\tau m+3mJ+\langle Y_1 w\rangle .
 \tag{1}
$$
将 $Y_1$ 完整平方并用零模稳态测试 $q^2/2$，
$$
 \begin{aligned}
 E[q\int\psi^3]&=18(aE[qG]-\tau p+1/V),\\
 B&=Y-{\rm Var}(Z)+36a E[qG]-36\tau p+36/V\\
 &\hspace{10mm}-2E q^4-E[q^2 A]-9m^2 J .
 \end{aligned}\tag{2}
$$
所以 $E[q^2 A]$ 的系数是负一。若把 $\psi^2-Z$ 与 $q\eta$ 各自取绝对值，这个符号就不能恢复。

## 3　同一个梯度剩余量支付两个交叉项

设 $n=\#B_R/V$，$Z_t(u)=18n+18tu-u^2$，$r=g-b\ge0$。由 SIGNED 第 5 节在 Young 之前的径向方程，及带限 $\|D^2w\|^2\le\|Dw\|^2$，
$$
 Y\le Z_t(z)-(162-18a m)b-162r+9a\sqrt{Yr}.
$$
另外 $E[qG]\le m b+\sqrt{E[q^2A]r}$，因为 $G\le A$。由
$$
 \frac{(9a)^2}{4\cdot162\cdot .016}+
 \frac{(36a)^2}{4\cdot162}<1
$$
知 $-162r+9a\sqrt{Yr}+36a\sqrt{E[q^2 A]r}\le .016Y+E[q^2 A]$。故
$$
 \boxed{\ B\le Z_t(z)-(162-54a m)b+.016Y
       +36t p-2p^2-9m^2J+36/V.\ }\tag{3}
$$
没有放弃 $36/V$ 的扩散修正。另有
$$
 (1-a^2/8)Y\le Z_t(z)-(162-18a m)b,\qquad Y\ge4m^2J.
 \tag{4}
$$
后一式由 $\psi^2-z$ 投影到 $U$ 得出。

## 4　任意方差的区间证明

反设 $L\le D$。将 $T=3m^2+3m EW^3/S+EW^4/S$ 与 $EW^4\ge S^2+(EW^3)^2/S$ 合并。置 $k=18(t+D)-3X$，则
$$
 S+3m^2/4\le T\le k,\quad
 |EW^3/S+3m/2|\le\sqrt{k-3m^2/4-S},\quad
 \Lambda\le D+m^2/8+S/9 .
$$
所以 $X\in[0,6(t+D)]$，$|m|\le\sqrt{24(t+D)}$，$S\le18(t+D)$。记 $u=|m|$。由 (1) 得
$$
 18ag\le S\sqrt{k-3m^2/4-S}+\sqrt{dB}
 +\begin{cases}
 u(18D+u^2/4+S/2)-3u d,&m\ge0,\\
 u(18t-u^2-3J-3S/2),&m<0 .
 \end{cases}\tag{5}
$$
第一行用 $\tau\le D-X/6-m^2/24-S/18$，第二行用 $\tau\ge-t$。在 $u=0$ 时两式相同。

同目录 join.py 将 $(X,u,S)$ 按长方体 $[x,y]\times[l,h]\times[v,w_+]$ 递归二分，逐项规则如下。

1. 以 $K=18(t+D)-3x$，去掉 $v+3l^2/4>K$ 的区域。用上述约束收紧 $h,w_+,y$。有 $p\le p_+=\min(h^2+w_+,K+h^2/4)$，$z\le\min(p_++y,18(t+D)-2x+h^2/4)$。评估 $Z_t$ 时再与 $9t$ 取小。$36tp-2p^2$ 也在 $9t$ 达最大值。
2. 用 (4) 及 SIGNED 式 (5) 的方向得分界得到 $J\ge j,\ b\ge b_-$。两者初始为零，递推六次，每次保留更大下端。为共享相同分母，将 $\Lambda$ 的上端向上取至 $1/500$ 的倍数，将 $Y$ 向上取至 $1/8$ 的倍数。均为有理数运算。若 $j>y$ 或 $Y$ 上端小于 $4l^2j$ 则排除。对 $18a m$ 的上端随符号取 $5.613h$ 或 $-5.6118l$。在整个窗 $162-54a m$ 严格正，因此 (3) 可代入 $b_-$。若 $B$ 的上端 $B_+$ 为负也排除。
3. 用区间上端代入 (5)。$S\sqrt{K-3l^2/4-S}$ 的最大值在顶点 $2(K-3l^2/4)/3$ 截到 $[v,w_+]$。对正号，令 $\alpha=3l$，对负号令 $\alpha=0$。$\sqrt{dB_+}-\alpha d$ 在 $d\in[0,y-j]$ 的最大值在 $B_+/(4\alpha^2)$ 截到该区间，$\alpha=0$ 取右端。负号的线性项用 $u(18t-l^2-3j-3v/2)$ 在 $u=l,h$ 的较大值。
4. 若 $5.6118 b_-$ 减去所得右侧严格为正即排除。否则按三边长度乘 $5,2,1$ 后最大者二分，任一未决枝到达深度上限即报错。所有输出均已覆盖整个连续参数域。输出末列为实际到达末端的差额最小值乘 $10^6$ 向下取整，逻辑空区间记为大常数。

大盒按 SIGNED 第 6 节的 1024 个球层，保留 $36/10^{15}$。有限盒精确计数每个 $|k|^2$ 的重数和 $n$，保留 $36/R^3$。对编号 $\lfloor1024|k|^2/R^2\rfloor$ 相同的点，将得分分母取组内最大，梯度权取最小，重数求和。如此只使下端更小。两个测试都不使用任何观测轨迹。

## 5　零模方差有独立上端时的另一种证明

设 $S\le s_+$。不用第 3 节的联合平方，直接将 $\psi-m$ 在 $U$ 上投影，令 $d'=z-J-m^2$。由 $E b_0=0$，
$$
 18ag\le m(z+2J+18\tau)+\sqrt{d'(Y-4m^2J)}. \tag{6}
$$
反设 $L\le D$，有
$$
 d'\le6(t+D)-m^2/4+2s_+/3-J,\quad
 z\le6(t+D)+3m^2/4+2s_+/3,\quad
 \Lambda\le D+m^2/8+s_+/9 .
$$
对 $m\ge0$，(6) 首项至多 $m(18D+m^2/4+2s_+-2d')$；对 $m<0$，至多 $u(18t-u^2-3J)-u d'$。脚本 window.py 只对 $u$ 逐次二分。得分与 (4) 迭代六次，以第 4 节同样的顶点规则精确上包根号与 $d'$ 的线性组合。对应四行均得严格正裕度。这里方差小是单独列出的条件，不能在两相共存的宏观宽分布上默认。

## 6　范围

本证明没有把几何阈值 $R\ge10^5$ 当成已有的物理盒，也没有把 $R$ 直接改称 $\xi$。小盒结论只用对应质量窗，不能将真实 $R=3$ 的正质量行当作负质量数据。证明给的是非零模反馈必须达到的阈值，尚未给出实际 $\mathcal D$ 的反向严格上界。$(\tau,S)$ 落在表外时，不由本篇作判断。
