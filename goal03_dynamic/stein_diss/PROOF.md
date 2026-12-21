# 比较扩散的解析同步耗散

## 1　完整高斯尾与同一耦合上的位移矩

固定原三维连续主动稳态 $\mu$、比较高斯 $\gamma=N(.824e_0,Q^{-1})$、$Q=K+2.974I$，$K_i=9|i|^2$。写 $X\sim\mu,Z\sim\gamma,W=X-Z,s=\|W\|,T=\langle W,KW\rangle$。沿用[共同耦合论证](../zero_static/PROOF.md)，比较扩散用[新协方差](../stein/form.py)的正平方根 $I+N$。本节需要存在同一耦合使所用各阶满足

$$
 0\le E\left\{s^{p-2}[W\cdot(B(X)-B(Z)+R)+\|N\|_{\rm HS}^2]
 +(p-2)s^{p-4}\|NW\|^2\right\}.
$$

这里 $p=2,4,\ldots,14$，二阶时省去末项。$R$ 为零模常向量，$\|R\|\le r=.00141911$。新协方差下的边缘保持及漂移差是本节的上游输入。若仅有各阶各自的最优耦合，则以下界各阶单独成立，不据此拼接跨阶混合矩。

先对任意 $H>0,\ 0<\beta<1$ 用[带限尾部配方](../t228/PROOF.md)。令 $z=\|\nabla_{\rm space} Z\|$，$L=\int W^4$。三次力的耗散至少为 $L/24$，自驱动力的代价至多 $.09\sqrt{TL}$。交叉驱动在 $z\wedge H$ 部分由[原带限卷积](../../goal03r13/THEORY.md)给出 $.02H(2|W_0|\sqrt{T}+1.529T)$，剩余至多 $.18(z-H)_+\sqrt L$，因为 $\|\nabla_{\rm space}\Pi W^2\|\le9\sqrt L$。分配 $\beta L/24$ 支付剩余、其余支付自驱动。得到

$$
 -W\cdot (B(X)-B(Z))\ge s^2+cT-2h|W_0|\sqrt T
 -\tfrac{.1944}{\beta}(z-H)_+^2 ,
\quad c=1-.03058H-\tfrac{.0486}{1-\beta},\quad h=.02H.
$$

令 $\nu=81/(81+2.974)$，$G=\sum_{i\ne0}q_i|Z_i|^2/2$ 服从形状 61、速率 1 的 Gamma 律。$z^2\le2\nu G$，$u=H^2/(2\nu)$，故 $(z-H)_+\le(\nu/H)(G-u)_+$。平移积分给出

$$
 D_p(H)=\frac{\nu^2}{H^2}
 \left[e^{-u}\sum_{j=0}^{60}\frac{(60-j+p)!}{j!(60-j)!}u^j\right]^{2/p}
 \ge\|(z-H)_+\|_{L^p(\gamma)}^2.
$$

它覆盖无限尾部，不依赖额外样本或经验分位数。写 $a_p,b_p$ 分别为 $\|\|N\|_{\rm HS}\|_{L^p(\gamma)}$ 和 $\|\|N\|_{\rm op}\|_{L^p(\gamma)}$ 的上端，$C=a_p^2+(p-2)b_p^2+.1944D_p(H)/\beta$。用 $s^2\ge |W_0|^2+T/81$，对每个 $\eta<1$ 完成平方，

$$
 s^2+cT-2h|W_0|\sqrt T\ge
 \eta s^2+\lambda T,\qquad
 \lambda=c+(1-\eta)/81-h^2/(1-\eta).
$$

因此令 $x=(E s^p)^{1/p}$，在同一耦合上直接 Hölder 得

$$
 \eta x^p+\lambda E s^{p-2}T\le C x^{p-2}+r x^{p-1}.
$$

未假定 $Z,W$ 独立。求纯场半径时取
$\eta=1+(81c-\sqrt{(81c)^2+324h^2})/2$，使 $\lambda=0$。根式向上舍入只会使 $\eta$ 降低并令 $\lambda\ge0$。对 $\eta>0$ 得
$x\le(r+\sqrt{r^2+4\eta C})/(2\eta)$。

求 $E s^{p-2}(T+\epsilon s^2)$ 时取 $\lambda>0,\ B=\eta-\epsilon\lambda>0$。对 $x\ge0$ 最大化 $x^{p-2}(C+rx-Bx^2)$ 得

$$
 y=\frac{(p-1)r+\sqrt{(p-1)^2r^2+4p(p-2)BC}}{2pB},\qquad
 E s^{p-2}(T+\epsilon s^2)\le\frac{y^{p-2}(2C+ry)}{p\lambda}.
$$

右端按精确驻点恒等式改写，所以用 y 的向上舍入是安全的。

[price.py](price.py) 的 one(p,HS,op) 接收以上两个范数的上端，省略 op 时沿用 HS。root 表示 x，0、1/10、1 三行分别为相应 $\epsilon$ 的混合矩。阈值、配比、$\eta$ 在有限格上任选。每个候选都独立有效，最终选定的混合矩参数用有理算术重算。指数倒数用 320 阶正项和作分母下界，根式用整数幂验证上侧。运行 python -B -X utf8 goal03_dynamic/stein_diss/price.py 对照 [price.json](price.json)，这一回执特意仅用[全矩阵 HS 上端](../stein/noise.json)，便于对照另行输入的算子范数。以上是稳态比较的不等式，未引入真实轨迹、初态替换或时间步近似。
