# 第一壳的有号反馈门槛，保留任意相位选择

原 M1、$0\le\beta\le.234$，沿用[割线定理](SECANT_ZH.md)的全部记号。取任意非零保留物理波数 $k$，$e_\theta=\sqrt2\cos(k\cdot y-\theta)$，$e=e_0$ 在本文表示该余弦方向。空间内积和积分按 Haar 平均。写
$$
 u=\langle X,e\rangle,\qquad Y=X-u e,\qquad
 B_e=-\int eY^3/18+a\int e|\nabla Y|^2 .
$$
$B_e$ 完全不含所测实坐标 $u$，保留其正交正弦方向。相位转动由原稳态空间平移不变性保证。$Eu=0$，记 $\sigma^2=Eu^2$。

## 1. 结论

设沿任一大盒序列，$0<|k|\to0$，$\sigma\to0,\ V\sigma^2\to\infty$，且在任一固定物理时长 $t$ 有 $E[u_0u_t]/\sigma^2\to1$。第一壳的常规连续临界慢化可由这组假设检验，假设本身没有预先被认定成立。对任意固定 $M>0$，取
$$
 h(u)=u\min\{1,M^2\sigma^2/u^2\},\qquad w(u)=u h(u)=\min\{u^2,M^2\sigma^2\},
$$
在零处按连续定义。则
$$
 \boxed{\quad
 \frac{E[h(u) B_e]}{\sigma^2}
 \ \ge\ (9|k|^2+1/80)\,\frac{E w(u)}{\sigma^2}-o(1).
 \quad}                                                               \tag{1}
$$
不要求归一化振幅具有一致四阶矩。只要 $u/\sigma$ 的弱极限非零，右边就有严格正的下极限。若 $(u/\sigma)^2$ 一致可积，可在 (1) 直接取 $h(u)=u,\ w(u)=u^2$。同一结论也适用于左边换为
$$
 \frac1{\sigma^2}E\left[h(u_0)\fint_0^{T_R}B_e(X_t)\,dt\right],\qquad
 T_R\to\infty,\qquad
 \fint_0^{T_R}(1-E[u_0u_t]/\sigma^2)\,dt\to0 .                         \tag{2}
$$
这里假设所有固定时长慢化时，至少能对角选出这样的窗口。因空间平移给出 $E h(u)=0$ 且 $E h(u)^2\le\sigma^2$，若 $E w(u)/\sigma^2$ 有正下界，(1)–(2) 迫使该正交力的等时和长窗方差均至少为 $c\sigma^2$。

## 2. 与随机相位有关的真实热下界

令 $J_\theta(X)=\int e_\theta^2 X^2$。对每个完整初态 $x$，任意相位 $\theta$，任意非零 $k$，充分长固定窗 $T$ 与充分大盒满足
$$
 E_x\fint_0^T\left(\frac{Z_t+J_\theta(X_t)}2\right)dt
             >6\beta+.08.                                           \tag{3}
$$
时间和盒长阈值对 $x,k,\theta,\beta$ 一致。证明用割线定理第 2 节的任意初态极限与相同热平移，在取极限前舍去首个单位时段。沿子列记 $z,r,d,g$ 同该节，$j$ 为 $J_\theta$ 长窗期望极限，允许各盒的 $k,\theta$ 改变。令 $A_{\rm th}$ 表示该文式 (6) 右端的确定数值。

事实上 $j\ge A_{\rm th}/2$。对每个有限末窗的非零模终端得分 $Z_i^{\rm sc}$，用同一壳权 $d_i$，置 $U=V^{-1}\sum_{i\ne0}d_i Z_i^{\rm sc}e_i$，这里 $e_i$ 为实 Fourier 基。则
$$
 E\int e_\theta^2 XU=V^{-1}\sum_{i\ne0}d_i,\qquad
 E\int e_\theta^2 U^2\le 2E\int U^2 .
$$
第一式由位移积分分部及同壳 $\sum e_i^2$ 为常量、$\int e_\theta^2=1$ 得到。用 $0\le E\int e_\theta^2(X-U/2)^2$，再按原文做时间极限和壳权优化，即得 $j\ge A_{\rm th}/2$。同一证书给 $z\ge6\beta+1.04,\ z+3A_{\rm th}\ge24\beta+.004$。后一式在 $r\le4.216$ 部分由[整数核验](check_secant.py)给出，在 $r\ge4.216$ 部分直接成立。因此
$$
 \tfrac12(z+j)-6\beta
 \ \ge\ \tfrac12\left(\tfrac56\cdot1.04+.004/6-3\beta\right)>.08.
$$
由严格余量反证得 (3)。没有对尖球作低波数平移近似，也未假定平方场在 $2k$ 处已经自平均。

## 3. 平移平均后冻结相位

写 $u_\theta=\langle X,e_\theta\rangle=\rho\cos(\theta-\alpha)$。对任何给定状态 $X_0$，$e_\theta^2$ 的按 $w(u_\theta(0))$ 加权相位平均具有形式
$$
 \fint_{\theta} w(u_\theta(0)) e_\theta^2
   = w_*\big[(1-\xi)+\xi e_\alpha^2\big],\qquad
 w_*=\fint_{\theta} w(u_\theta(0)),\quad 0\le \xi\le1/2 .
$$
若 $w_*=0$ 取 $\xi=0$。否则 $\xi$ 为加权的 $\cos(2(\theta-\alpha))$ 平均。令 $v=\cos^2(\theta-\alpha)$，权 $\min(\rho^2v,M^2\sigma^2)$ 随 $v$ 递增，而权与 $v$ 的比递减。故加权后 $v$ 的均值在无权均值 $1/2$ 与按 $v$ 加权的均值 $3/4$ 之间，给出所需界。$w=u^2$ 时取上端点。

取 (3) 的固定 $T$，用平稳性、空间平移及慢化，
$$
 E[w(u)J_0(X)]
 =E\fint_0^T\fint_\theta w(u_\theta(0))J_\theta(X_t)\,dt
       +o(\sigma^2).
$$
确实，$|w(u)-w(v)|\le|u^2-v^2|$，各固定时长的期望差为 $o(\sigma^2)$，且各相位相同。$J_\theta\le2Z$，取[尖球证明](WICK_SHELL_ZH.md)第 4 节的全局势能指数尾界，对高于充分大固定阈值的余项用 Cauchy，代价 $O(e^{-cV})=o(\sigma^2)$，再在固定时间区间用有界收敛。条件于 $X_0$ 后，按前式实际使用的是 $Z$ 与 $(Z+J_\alpha)/2$ 的凸组合。由 (3) 及割线定理所用 $Z$ 的长窗下界，得
$$
 E[w(u)J_0(X)]\ge (6\beta+.08)Ew(u)-o(\sigma^2).                    \tag{4}
$$
这里相位 $\alpha$ 是初始实正弦、余弦对自己选出的，不能提前指定为有利的角度。

## 4. 原方程的有号项

记 $b_e=\langle b(X),e\rangle$。原三次与主动项精确展开为
$$
 b_e=B_e-u\left(9|k|^2-\beta+\tfrac16 J_0(X)
         -\tfrac16 u\int e^3 X+\tfrac1{18}u^2\int e^4
         -2a\int e\nabla e\cdot\nabla X\right).
$$
使用了 $\int e|\nabla e|^2=0$。主动修正有
$\int e\nabla e\cdot\nabla X=2|k|^2\int\cos(2k\cdot y)X$。对 $|k|\to0$ 时此项用固定能量截断即为 $o(1)$。这里的趋零波数假设仅在此项使用。

对 $h$ 的原函数用真实稳态生成元，$E[h(u)b_e]=-D E h'(u)=o(\sigma^2)$，因为 $|h'|\le1$，折点可光滑逼近。固定 $M$ 时 $w\le M^2\sigma^2$，故带 $u\int e^3X$ 的修正绝对期望至多 $C M^2\sigma^3$，带 $u^2\int e^4$ 的项非负。主动修正也因 $|k|\to0$ 而为 $o(\sigma^2)$。若直接取 $w=u^2$，在固定势能阈值以下 $u\int e^3X$ 一致有界并依概率趋零，用所假定的一致可积性，阈值以上仍用指数尾界。代入 (4)，由 $.08/6>1/80$ 即证 (1)。

对 (2)，在原方程积分后与 $h(u_0)$ 配对，零均值热噪声消去，端点贡献绝对值至多 $2\sigma^2/T_R$。在大括号内各项前的权为 $h(u_0)u_t$。将其换为 $w(u_0)$，在固定势能阈值以下用 Cauchy 与 (2) 的慢窗条件给出 $o(\sigma^2)$ 的时间平均误差，阈值以上用同一指数尾界。固定 $M$ 时，$w(u_0)$ 乘 $u_t\int e^3X_t$ 的上界仍由 $E u_t^2=\sigma^2$ 得出。无截断且一致可积时，先截 $u_0^2/\sigma^2$，在固定能量范围上解除截断的误差一致趋零。最后按第 3 节对实际起点相位平均，直接在 $T_R$ 上用 (3)，得 (2)。

这说明即使零模本身不作为判定坐标，若真实第一壳产生通常的连续慢化，正交方向的非线性回传也必须达到严格正门槛。$B_e$ 可以含零模、其余第一壳和更高波数。此处未将这些分量彼此独立化，仍未判定原稳态下该门槛能否达到。

