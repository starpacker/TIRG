# 原漂移排除两项损失的抽象等号

采用 [两项损失定理](TWO_LOSSES_ZH.md) 的 $\delta,\mu_*,e,M,x,P,O$ 和原 M1。下文沿 $\chi\to\infty$ 的任意大盒子列。首先，整个质量窗内
$$
 \boxed{\quad \liminf\mu_*>.0269 .\quad}                         \tag{1}
$$
因此上篇 $\mu_*\to0$ 例子在原场的这类序列不可能出现。更重要的是，定义
$$
 p=\frac{R_F}{\sqrt{\chi T_q}}\in[-1,1] .
$$
若 $\delta+\mu_*$ 的上极限小于 1，则 $p$ 有严格正下界，且
$$
 \boxed{\quad
 \liminf\left(\delta+\mu_*-1+p-\frac{p\,\epsilon_0}{2(1+2p)}\right)\ge0
 \quad}                                                         \tag{2}
$$
其中全窗可取 $\epsilon_0=.0059$，$\beta\le .15625$ 时可取 $.0086$。于是若 $\limsup R_a/\chi\le0$，则**无须上述上极限前提**，
$$
 \liminf(\delta+\mu_*)>
 \begin{cases}
 .5104 & (\beta=.234),\\
 .6550 & (\beta=.15625).
 \end{cases}                                                    \tag{3}
$$
数值上对总损失的改进较小。更一般地，第 1 节给一条同态向量等式，可用任意稳态测试的一维投影取代这里的统一余量。

## 1. 反对称几何的精确余量

令 $\widehat M=M/\|M\|$，$w=x/\|x\|$，$r=(\widehat M,e)$，$\alpha=(\widehat M,w)$，$d=(O^*e-e)/2$。有 $r^2=1-\mu_*$，$\|d\|^2=-(e,d)=\delta$，$O\widehat M=2\alpha w-\widehat M$，故 $(d,\widehat M)=\alpha p-r$。平方展开得到
$$
 \boxed{\begin{aligned}
 (1+2p)(\delta+\mu_*-1+p)
 &=\|d+r\widehat M-p e\|^2\\
 &\quad+\frac p2\Big[\|e+w-(r+\alpha)\widehat M\|^2+(r-\alpha)^2\Big].
 \end{aligned}}                                                \tag{4}
$$
右侧第一项来自原电流的逆向 Poisson 解。对任何真实梯度向量 H，第二项方括号至少是
$$
 \frac{|(H,e)+(H,w)-(r+\alpha)(H,\widehat M)|^2}{\|H\|^2},
$$
只要 H 非零。这里 p 为正时才用该下界。

## 2. 真实漂移迫使后一个投影远离零

取 $H=\partial b_0=A+2aKX$，$A=\partial_0 b=\beta e-P_{\rm sp}X^2/6$，$K=-\Delta$，$P_{\rm sp}$ 是原保留球。记 $m=E\|X\|^2/6-\beta$。由稳态乘积公式和对称能量，
$$
 (e,H)=-m,\qquad (\widehat M,H)=r V E[f b_0]/\chi=-r/\chi .
$$
由 [真实无权矩窗](../fixed_bias/CLOCK_GAP_ZH.md) 式 (2)、[梯度上界](../joint_flow/DISK_ZH.md) 第 1 节，
$$
 6m>1.04,\qquad
 \|H\|\le\sqrt{m^2+(12.5+3.5(6m-1.04))/36}+2a\sqrt{.5}
      =:U(m).
$$
此处 $E\|KX\|^2\le G=E\|\nabla X\|^2<.5$。因此
$$
 m-r^2/\chi=|(e-r\widehat M,H)|\le \sqrt{\mu_*}\,U(m)
$$
在足够大盒成立。$U(m)/m$ 对 $m>0$ 递减，代入最小值 $m_0=1.04/6$ 得 (1)。

若 $\limsup(\delta+\mu_*)<1$，由上篇式 (2) 得 $\|u\|\ge R_F\ge c\chi$。常数平移 Ward 和 [混合梯度估计](../joint_flow/MIXED_ZH.md) 式 (2) 取该式的平移量为零，给
$$
 (w,A)=-1/\|u\|,\qquad
 5.43\,E\|\nabla w\|^2\le \beta+R_F/\|u\|^2 .
$$
后一系数用 $(3/4)[9-18a^2]>5.43$，同一推导对全窗成立。空间分部即有
$$
 (w,H)\le 2a\sqrt{.5\beta/5.43}+o(1)=:l_\beta+o(1).
$$
注意 $l_\beta<m_0$。从而
$$
 \liminf\|e+w-(r+\alpha)\widehat M\|^2
 \ \ge\ \left(\frac{m_0-l_\beta}{U(m_0)}\right)^2>\epsilon_0 .
$$
代入 (4) 即证 (2)。关键是 H 在 $\widehat M$ 方向的投影消失，而在 e、w 两方向投影之和不能消失。

最后仅需在 $\delta+\mu_*$ 趋向下极限且该极限小于 1 的子列上证明 (3)。这时 $R_F/\chi$ 有正下界，故若 $\limsup R_a/\chi\le0$，由 [全窗有号定理](../joint_flow/CENTERED_ZH.md) 得 $\limsup p\le1/\sqrt B$。在 $p>0$ 上 $1-p+\epsilon_0 p/[2(1+2p)]$ 递减，直接代入 $B=4.16,8.36$ 即证。

本结论把符号排除所需的两个实际上界略微放宽，尚未取得它们。没有新增物理积分或确认集访问。[check_strict_losses.py](check_strict_losses.py) 复核等式和数值常数。
