# 不观测被删块仍可恢复发散方向增量的主阶系数

沿用[固定读数定理](VISIBLE_ZH.md)，只观测剩余场 $Y$。
对原模型的两个深点，零模单独删除、整个七维块同时删除或者任意固定整数频标块，
以下估计均有效。构造使用已知原漂移与转移律，不读实际 $x$，不要求估计稳态得分。

**结果。** 用 [VISIBLE_ZH.md 第 3 节](VISIBLE_ZH.md) 的
$\widehat x=\widehat x(Y_0,g(Y_h))$，定义
$$
 \begin{split}
 A_*&=V E\|H b(Y_0+\widehat x)-E[H b(Y_0+\widehat x)\mid Y_0]\|^2,\\
 M_Y(s,t)&=E\langle Y_{-s}-E[Y_{-s}\mid Y_0],Y_t-E[Y_t\mid Y_0]\rangle,\\
 B_*&=-V\partial_s\partial_t M_Y(0+,0+),\qquad
 \widehat\Delta=\tfrac12(A_*+B_*).
 \end{split}
$$
这里 $H=P-L$ 是非零余块的原 Fourier 投影。
两次单侧导数在固定盒内先取。$B_*$ 对完整剩余场求内积，
不能只对有限读数求和。
则
$$
 \boxed{\qquad |\widehat\Delta-\Delta_B|\le C(1+\sqrt{\Delta_B}) .\qquad} \tag{1}
$$
所以在任何 $\Delta_B\to\infty$ 的序列上都能得到比值趋于 1，
不要求 $\Delta_B\gg\sqrt V$。即使两项都不发散，误差也有体积一致的绝对界。
$\widehat\Delta$ 在有界区域未宣称非负。

## 1. 真实条件 Fisher 项由两个不同读数分摊

记 $b_Y=Hb(X)$，$s_Y=H\partial\log\rho$，
$u^\circ=u-E[u\mid Y]$，$A=V E\|b_Y^\circ\|^2$。
将 [RETURN_ZH.md 第 2 节](RETURN_ZH.md) 的条件协方差公式
应用到完整线性读数 $Y$。固定盒实维数有限，二矩和得分二矩足够，
可直接对正反过程的坐标函数作条件 Itô 积分。于是
$$
 B_*=-V E\langle(-b_Y+2D s_Y)^\circ,b_Y^\circ\rangle
    =A-2E\langle s_Y^\circ,b_Y^\circ\rangle .
$$
按[原始条件 Fisher 式 (4)、(5)](../../collective_0101/analysis/RAW_ZH.md)，
写 $F_c=E\|s_Y^\circ\|^2,F_x=E\|L\partial\log\rho\|^2$，
$R_x=-E\operatorname{div}_x Lb$，有
$$
 B_*=A-2D F_c+2R_x-2D F_x,\qquad
 \Delta_B=A-D F_c+2R_x-2D F_x .
$$
由此得到精确恒等式
$$
               \Delta_B=\tfrac12(A+B_*)+R_x-D F_x .                 \tag{2}
$$
余项 $|R_x|+DF_x\le C$。这一步保留条件 Fisher 的全部可能增长，
不将其单独估成误差。

## 2. 固定读数的重建误差

同一 $Y_0$ 上，$\widehat x$ 始终属于固定球，且
$V E\|\widehat x-x\|^2\le C$。在真实 $Q(X)=\int X^4$ 的固定大球内，
$\|H b(Y_0+\widehat x)-H b(X)\|\le C\|\widehat x-x\|$，
用低块上确界与物理梯度有界和三次割线即可。
球外由势能指数尾和盒参数多项式界处理。因此
$$
 V E\|H b(Y_0+\widehat x)-H b(X)\|^2\le C.
$$
条件中心化是正交投影，故 $|\sqrt{A_*}-\sqrt A|\le C$。
由同帧割线和势能尾，$A\le C H_B+C$。
原始方向增量定理给 $H_B\le C(1+\Delta_B)$，代入 (2) 证得 (1)。

同理把 $\widehat x$ 分别取全中心化、条件中心化及条件均值后中心化，
得到仅用 $Y$ 的 $\widehat\chi,\widehat H,\widehat P$，
三者平方根与真 $\chi_B,H_B,P_B^{\rm snap}$ 平方根的误差均至多常数。
这些是总体律上的等式和估计，未声称有限样本有足够精度计算小时间差分，
也未从中推出任一量随体积的实际增长阶。
