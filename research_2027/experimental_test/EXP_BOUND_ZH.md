# 一般广义详细平衡的负谱上界，指数与前因子的量级均可达到

本推导不使用实验数据。设 $P_t$ 是实 Hilbert 空间上的强连续收缩半群，生成元为 $L$。在平稳 Markov 情形取 $L^2(\pi)$ 即可。$J=J^*=J^{-1}$，$\Pi_\pm=(I\pm J)/2$，并假设

$$
 P_t^*=JP_tJ,\qquad
 -\operatorname{Re}\langle f,Lf\rangle\ge\gamma\|\Pi_- f\|^2
 \quad(f\in D(L)),\qquad \gamma>0.
$$

复 Hilbert 空间取实部内积，下述论证不变。记 $\kappa(t)=\max(0,-\inf\operatorname{spec}(JP_t))$，$x=\gamma t/2$，$a=1+\sqrt2$。

## 结论

$$
 \boxed{\displaystyle
 \kappa(t)\le \min\left\{1,\left(3+\frac{a^3}{2}x\right)e^{-x}\right\}.}
$$

还可用第 3 节的稍强版本 $\min\{1,(1+1/(1+4a))(1+a^2x)e^{-x}\}$。在全体满足假设的模型上，长时最坏情形恰为 $\Theta(x e^{-x})$。所以对一般非线性被动模型，只要能核实全部奇方向的耗散不等式，就能直接限制块检验所需的负谱。这里**没有给 $\|\Pi_-P_{t/2}\|^2$ 指数界**。自由平移已经说明后者可慢得多。

## 1. 把耗散写成一个二次式的单调性

令 $\alpha=\gamma/2$，作无量纲平移

$$
 B=I+L/\alpha,\qquad Q_s=e^sP_{s/\alpha}.
$$

于是 $B$ 生成 $Q$，$B^*=JBJ$，且 $\langle v,Bv\rangle\le\langle v,Jv\rangle$。先取 $f\in D(B)$，置

$$
 z_0=(aI-B)^{-1}f,\quad z_s=Q_s z_0,\quad y_s=Bz_s.
$$

因为 $a>1$，预解式存在，$z_0\in D(B^2)$，可直接二次微分。定义

$$
 r(s)=\langle z_s,Jz_s\rangle,\qquad
 H(s)=\|y_s\|^2-\langle z_s,Jy_s\rangle.
$$

由 $J$ 自伴对称性，

$$
 r'=2\langle z_s,Jy_s\rangle,\qquad r''=4\langle y_s,Jy_s\rangle,
 \qquad
 H'=2\langle y_s,By_s\rangle-2\langle y_s,Jy_s\rangle\le0.
$$

因此无需任何势的正则性估计或算子范数积分交换，即有

$$
 -4H(0)-2r'(s)\le r''(s)\le4H(0)+2r'(s).
$$

上式来自 $|r''|\le4\|y_s\|^2=4H(s)+2r'$。上界积分一次得

$$
 r'(s)\le2r(s)+r'(0)-2r(0)+4sH(0).
$$

## 2. 恢复真实测试向量，消掉所有未控增长

记 $R_f(s)=\langle Q_s f,JQ_s f\rangle$。由 $Q_s f=az_s-y_s$，

$$
 R_f(s)=a^2r(s)-a r'(s)+r''(s)/4
 \ge a^2 r(s)-(a+1/2)r'(s)-H(0).
$$

代入上一节对 $r'$ 的上界。因为 $a^2=2a+1$，右侧的 $r(s)$ 完全消去，整理得

$$
 \boxed{\quad R_f(s)\ge
 \langle f,J f\rangle -2\|\Pi_+y_0\|^2-2a^2sH(0).\quad} \tag{1}
$$

估计起点，以下 $z=z_0,y=y_0$。耗散及 $a^2-2a=1$ 给

$$
 \|f\|^2=\|az-y\|^2
 \ge\|y\|^2+\|z\|^2+4a\|\Pi_-z\|^2. \tag{2}
$$

而 $H(0)\le\|y\|^2+\|y\|\|z\|\le(a/2)(\|y\|^2+\|z\|^2)$，最后一步是二阶对称矩阵的最大特征值。由 (1) 得 $R_f(s)\ge-(3+a^3s)\|f\|^2$。取 $s=x/2$ 时，

$$
 R_f(x/2)=e^x\langle P_{t/2} f,J P_{t/2} f\rangle
 =e^x\langle f,JP_t f\rangle.
$$

由生成元定义域稠密及固定时刻算子的连续性，结论推广到全部 $f$。最后使用 $\|JP_t\|\le1$ 即证简式。证明只用了预解式、二次型微分和半群性质，没有假设纯点谱或有限维。

## 3. 一个更紧的显式版本

令 $W=a^2 x$，$C_0=2\|y_+\|^2-\langle f,Jf\rangle$，$z_\pm=\Pi_\pm z$，$y_\pm=\Pi_\pm y$。将 $f=az-y$ 展开，代入 $\langle z,y\rangle\le\langle z,Jz\rangle$ 和 $a^2=2a+1$，分别得

$$
 C_0\le\|f\|^2-2\|z_+\|^2-4a\|z_-\|^2-4a\langle z_-,y_-\rangle,
$$

$$
 H(0)\le\|f\|^2-2\|z_+\|^2-4a\|z_-\|^2+2\langle z_-,y_-\rangle .
$$

由 (1)，$-R_f(x/2)\le C_0+W H(0)$。当 $W\ge2a$，右侧混合项系数 $2W-4a$ 位于 $[0,2(1+W)]$。记 $b=1+4a$，配方给

$$
 -4a\|z_-\|^2+2\|z_-\|\|y_-\|
 \le \frac{\|y_-\|^2+b\|z_-\|^2}{b}\le\frac{\|f\|^2}{b},
$$

最后一步来自 (2)。故 $-R_f(x/2)\le(1+W)(1+1/b)\|f\|^2$。若 $W<2a$，则 $0\le x<1$，$e^x\le1+(e-1)x\le1+a^2x$，平凡收缩已足够。这给出

$$
 \boxed{\displaystyle
 \kappa(t)\le \min\left\{1,\left(1+\frac1{1+4a}\right)
 (1+a^2x)e^{-x}\right\}.} \tag{3}
$$

## 4. 匹配下界直接由平衡 Markov 过程实现

圆周坐标 $\theta$ 以角速度 $\omega v$ 匀速运动，$v=\pm1$ 按速率 $\alpha$ 翻转。位置和速度均匀独立平稳，$J$ 只反演速度，生成元为

$$
 L=\omega v\partial_\theta+\alpha(J-I).
$$

输运项反自伴，速度反转时变号。因此 $L^*=JLJ$，且 $-\langle f,Lf\rangle=2\alpha\|\Pi_-f\|^2$，以 $\gamma=2\alpha$ 精确达到假设。取等范正交基 $\cos\theta,v\sin\theta$，在这个不变子空间有

$$
 L=-\alpha I+
 \begin{pmatrix}\alpha&\omega\\-\omega&-\alpha\end{pmatrix}.
$$

右侧无迹矩阵的平方为 $-(\omega^2-\alpha^2)I$。取 $\omega>\alpha$，记 $y=t\sqrt{\omega^2-\alpha^2}$。$JP_t$ 的两个特征值为

$$
 e^{-x}(d\pm\sqrt{1+d^2}),\qquad d=x\,\frac{\sin y}{y}.
$$

对每个给定 $t>0$ 选 $y=3\pi/2$，便有

$$
 \sup_{\text{允许模型}}\kappa(t)\ge
 e^{-x}\left[\sqrt{1+\left(\frac{2x}{3\pi}\right)^2}
               +\frac{2x}{3\pi}\right]
 \ge \frac4{3\pi}x e^{-x}.
$$

所以统一上界不能把指数从 $\gamma/2$ 提高，也不能在这个指数下删去线性前因子。若希望同一个模型覆盖所有长时，可把 $\omega$ 当作制备时抽取、随后固定的偶变量，分布在 $[\alpha,2\alpha]$ 上有满支撑。上述直积分模型仍满足全部假设，其负谱范数按频率取本质上确界。这里未假设遍历性。即便只取单频模型，各个频率分别满足相同的耗散条件，也已足够证统一最坏量级。

## 5. 在有限曝光检验中的解释

若一个被动候选在正确的反演下满足上述不等式，块反射检验使用的是 $JP_g$ 的负谱，$g$ 为两个完整曝光块之间的空隙。可将 (3) 中 $t$ 置为 $g$，与已校准的 $\kappa(g)$ 单轨下界直接比较。若只有 $g\ge g_0$ 和 $\gamma\ge\gamma_0$，右侧截为 1 后单调非增，保守地使用 $\gamma_0g_0/2$ 即可。上界没有使用数据自拟合。

普通动能二次型的热平衡 Langevin 在标准化坐标下具有哈密顿反自伴输运和速度 Ornstein–Uhlenbeck 摩擦。若速度平衡为标准高斯，摩擦矩阵一致下界为 $\gamma I$，全部奇变量就是这些速度，则由速度高斯 Poincaré 不等式，

$$
 -\langle f,Lf\rangle\ge\gamma\int |\nabla_v f|^2 d\pi
 \ge\gamma\int\operatorname{Var}_v(f\mid q)d\pi
 \ge\gamma\|\Pi_- f\|^2.
$$

只需标准生成元定义域、平衡测度与分部积分成立，势可以非线性，不必给出 Hessian 全局界。若还存在慢的奇自由度、不可控浴记忆、边界功或非平稳驱动，须重新核实耗散、反演、采样与曝光条件。下界排除的是给定耗散常数范围的平衡候选类，不能单独识别具有哪种实际驱动。

数值检查见 `abstract_check.py` 和 `abstract_check.txt`。它们仅用合成矩阵与解析圆周模型，不读实验记录。

## 6. 利用位移收缩补齐短时间

指数上界在小 $x$ 时截成 1，以下位移法在任何 $t>0$ 都严格小于 1。设 $h_s=P_s f$，$\|f\|=1$，$q_s=\|h_s\|^2$，$u_s=\Pi_-h_s$，$b_s=\|u_s\|^2$。记 $m=t/2$，$k=-\langle f,JP_t f\rangle>0$，故 $q_m\ge k$。取 $0\le d\le t/6$，定义 $p=m-3d,w=m-2d,r=m-d,s=m+d$。由于 $r+s=t$，有 $\langle h_r,Jh_s\rangle=-k$，因此 $q_s\ge k^2$。利用半群收缩，

$$
 \|h_r-h_s\|^2\le\|h_p-h_r\|^2.
$$

代入 $\langle h_p,J h_r\rangle=q_w-2b_w$，消去两侧共同的 $q_r$，得

$$
 k^2+4k-1\le q_s+2k+2q_w-q_p
 \le4b_w+4\sqrt{b_r}(\sqrt{b_s}+\sqrt{b_p}).
$$

在 $d$ 上取均匀平均。由耗散，$\int_0^m b_vdv\le(1-k)/(2\gamma)$，$\int_m^{m+t/6} b_vdv\le(1-k^2)/(2\gamma)$。换元及 Cauchy 给

$$
 k^2+4k-1\le(6+12\sqrt2+4\sqrt3)\frac{1-k}{\gamma t}
 \le30\frac{1-k}{\gamma t}.
$$

左侧至少为 $6k-2$，故

$$
 \boxed{\displaystyle
 \kappa(t)\le\min\left\{\frac{15+2x}{15+6x},
 \left(1+\frac1{1+4a}\right)(1+a^2x)e^{-x}\right\}.}
$$

该式在短时给出线性下降，长时仍有最坏情形最优的指数和一次前因子。直接解上一行的二次不等式还可略微加强。上述积分先对定义域中的 $f$ 作出，再由稠密性延拓。
