# 预测值分层的一阶矩最优常数

在[真实累计预测值分层](../joint/LEVELS_ZH.md)的记号下，只用 $EY_*=0,\ E Y_*^2\le1,\ h(t)=E[Y_*{\bf1}_{\phi_*>t}]\ge0$。令 $\pi$ 为 $\phi_*$ 的律，$\lambda(dt)=h(t)\,dt$，$\mathcal H=(\int\sqrt{d\pi\,d\lambda})^2$。则
$$
 \boxed{\qquad
 \mathcal H\ \le\ \sqrt2\ \inf_{b\in\mathbb R} E|\phi_*-b| .
 \qquad}                                                      \tag{1}
$$
常数在上面这组三条件下最优。固定盒的 $\mathcal H_R$ 同样成立。对任意实 b 且 $0<K=E|\phi_*-b|<\infty$，还有保留损失的式子。置
$$
 Z=(\phi_*-b)/K,\quad w=\sqrt{1/4+|Z|},\quad
 W=\operatorname{sgn}(Z)(2w-1),\quad m=Ew .
$$
则
$$
 \frac{\mathcal H}{\sqrt2 K}\le
 1-(m-1)^2-\frac m4 E(W-\sqrt2Y_*)^2-\frac m2(1-EY_*^2).
                                                               \tag{2}
$$
沿 $\chi\to\infty$ 且 $\liminf R_F/\chi\ge1$ 的序列，若 $R_a=o(\chi)$，则在 $\beta=.234,.15625$，
$$
 \liminf_R\inf_b E|\phi_R-b|>2.94,\quad >5.91
$$
分别成立。这里 $\phi_R=(-L)^{-1}Y/\chi$，中心常数 b 可逐盒自由选取。若该下极限有限，在逼近它的子列逐盒按中位数平移，第一绝对矩有界，所以[分层假设](../joint/LEVELS_ZH.md)自动满足。再取弱极限，第一矩下半连续。结合[全窗有号界](CENTERED_ZH.md)的 $c/\omega>4.16,\ 8.36$ 和 (1) 得到这两项。无需另加 $T_q/\chi$ 的一致上界。该结论给出相消所需预测值幅度，未排除真实过程达到该幅度。

## 证明

$K=0$ 时 $\pi$ 为原子，结论直接成立。一般按 $w(t)=\sqrt{1/4+|t-b|/K}$ 作带权 Cauchy，
$$
 \mathcal H\le m\int h(t)/w(t)\,dt=K m\,E[Y_* W] .
$$
最后一步用 $\int_b^{\phi_*} dt/w(t)=K W$ 和 $EY_*=0$，绝对可积由二阶 Cauchy 保证。因 $E w^2=5/4$，有 $E W^2=6-4m$。将
$$
 2\sqrt2 E[Y_* W]=E W^2+2E Y_*^2-E(W-\sqrt2Y_*)^2
$$
代入即为 (2)。中心最优值可取任一中位数。

为检验最优性，取独立等概率符号 $\epsilon$ 和均值 $1/2$ 的指数变量 U，令
$$
 \phi_*=\epsilon(U^2+U),\qquad Y_*=\sqrt2\,\epsilon U .
$$
则 $K=E|\phi_*|=1,\ E Y_*^2=1,\ w=U+1/2,\ m=1,\ W=\sqrt2Y_* $。对 $x>0$，写 $x=u^2+u$。密度 $\pi'(x)=e^{-2u}/(2u+1)$，而
$h(x)=\sqrt2 e^{-2u}(2u+1)/4=\sqrt2\, w(x)^2\pi'(x)$，两函数均偶。于是带权 Cauchy 也取等。这个例子只证明抽象的一阶矩常数不能再降，没有把它当作 M1 候选分布。
