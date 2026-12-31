# 统一静态误差常数，固定盒 Poincaré 的显式势垒

[主线 R116](https://github.com/starpacker/TIRG/blob/200ac43962dae65b4bf9b95ed1f93533788ba455/final_20261231/ROUND_116_JOINT_SCHUR_MULTIPLE_WARDS/REPORT_ZH.md) 中的正交投影与实际 Poisson 解都需要误差控制。下面不用已知谱隙、数值轨迹或可逆性，给出固定盒可直接使用的上界。该界在深负点仍指数大。

沿用[反射比较](../fixed/REFLECTION_ZH.md)的原 M1、$\beta=-\tau\in[0,.234]$、$V=R^3$、$D=1/V$ 和径向函数
$$
 F(r)=\beta r-cr^3+(2sc r^2-\delta)_+r,\quad
 s=.066,\quad c=(1-9s^2/(1-3s))/72,\quad \delta=9-6a^2/s.
$$
这里 a 是原固定驱动。设
$$
 t_*=1+\int_0^{10}\frac{dr}{|F(r)|+1/V},\quad
 J_*=\frac{V\beta^2}{2c}+5,\quad
 d_*=2\Phi(-\sqrt{J_*}/2),\quad
 P_*=(1+2/d_*)\,\frac{2t_*e^{2\beta t_*}}{1-s}.
$$
$\Phi$ 为标准正态分布函数。任意光滑实标量 f 有
$$
 \boxed{\quad{\rm Var}_\mu(f)\le P_* D E_\mu\|\partial f\|^2,
 \qquad \log P_* \le V\beta^2/(16c)+O(\log(2+V)).\quad}        \tag{1}
$$
系数 $1/(16c)<4.732$。Poincaré 不等式控制对称形式，直接的非可逆混合界本身不能给出该结论。

## 1. 以有限能量让两个任意起点重合

前一文的距离 $r=\|X-Y\|_{(I-sK)^{-1}}$ 在同步驱动下满足 $\dot r\le F(r)$。$r\ge10$ 有 $F(r)\le-.005r^3$，故第一单位时间之后 $r\le10$。此后在 Y 的漂移中加入 $u(r)(X-Y)/r$，其中 $u(r)=2F(r)_++1/V$，相遇后撤掉。同步差在相遇前满足 $\dot r\le-|F(r)|-1/V$，因此到 $t_*$ 时必已相遇。控制仅用于比较，不更改任何要估计的稳态量。

为了恢复 Y 的原律，Brownian 漂移的路径平方积分至多
$$
 \begin{aligned}
 \int\|\vartheta\|^2dt&\le \frac V2\int_0^{10}
   \frac{(2F_++1/V)^2}{|F|+1/V}\,dr\\
 &\le\frac V2\int_0^{10}(4F_++1/V)\,dr=J_* .
 \end{aligned}
$$
用到了 $\|X-Y\|\le r$，以及 $F_+$ 只在 $0<r<\sqrt{\beta/c}$ 非零。离开对角线控制局部 Lipschitz，上界保证有限时间 Girsanov 合法，碰后用同一条 X 继续。

## 2. 终点交叠及方差

原路径律与恢复 Y 边缘的路径律有交叠至少 $d_*$。确实，密度比是连续指数鞅 $\exp(M-\langle M\rangle/2)$，二次变差至多 $J_*$。终止后用独立布朗运动补足至确定的二次变差 $J_*$。补足后的鞅末值 $M'$ 为 $N(0,J_*)$，由有界二次变差下的指数鞅恒等式可直接核对。对凹函数 $\min(1,x)$ 作条件 Jensen，原交叠不小于 $E\min(1,\exp(M'-J_*/2))=d_*$。将两种路径律都推到 Y 的末态，第一种等于从 x 出发的真实边缘，第二种等于从 y 出发的真实边缘，交叠不会减少。


令 $h(x)=P_{t_*} f(x)$、$v(x)=P_{t_*}f^2(x)-h(x)^2$。在两个边缘的共同部分上积分常数 $|h(x)-h(y)|^2$，中间插入末态 f，得
$$
 d_* |h(x)-h(y)|^2\le2(v(x)+v(y)).
$$
对 $x,y$ 取独立稳态，再用全方差公式，得到 $\operatorname{Var}_\mu f\le(1+2/d_*)E v$。由共同度量，任意真实切向流欧氏范数至多 $(1-s)^{-1/2}e^{\beta t}$。对点起始的 Brownian 噪声用高斯 Poincaré，得到 $v(x)\le 2D t_* e^{2\beta t_*}P_{t_*}\|\partial f\|^2(x)/(1-s)$。积分得 (1) 首式。

## 3. 显式控制预因子

$t_*\le1+10V$。$\beta>0$ 时写 $r_b=\sqrt{\beta/c}$。在 $[0,r_b/2]$、$[r_b/2,r_b]$ 分别有 $F\ge3\beta r/4$、$F\ge3\beta(r_b-r)/4$。在 $[r_b,10]$ 有 $-F\ge2\beta(r-r_b)$，前半段用 $c r(r+r_b)\ge2\beta$，过开关后由 $r^2>90$ 得 $c(1-2s)r^2+\delta-\beta\ge2\beta$。故
$$
 \beta t_*\le \beta+(8/3+1/2)\log(1+20\beta V).
$$
$\beta=0$ 时左端为零。标准正态尾从 $x\ge0$ 积到 $x+1/(1+x)$ 即有 $\Phi(-x)\ge e^{-3/2-x^2/2}/[\sqrt{2\pi}(1+x)]$。代入 $x=\sqrt{J_*}/2$ 即证指数上界。特别，若只要纯显式外包，可将 $t_*$ 和 $e^{2\beta t_*}$ 分别换成上面的两个界，无须计算一维积分。

