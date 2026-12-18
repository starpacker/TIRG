# 固定零模距离的被动接受交叠

这里证明 [主式](PROOF.md) 的好集交叠。记 $a=a_{27}$，$x_1,x_2$ 相差常数 $2a$。两场均满足 $\|x\|_4\le y,\ \langle x,Qx\rangle\le\gamma$，$y=5.3,\gamma=260$，$Q=1-\Delta$。按 [原条件拒绝证明](../../weakdual/spectrum/CONDITIONED.md)，每个边缘的例外概率

$$
\epsilon\le e^{(n-\gamma)/2}(\gamma/n)^{n/2}
+e^{.3y^2-y^4/24}/.54,\qquad n=123 .
$$

沿用该文的空间归一化、实正交 Fourier 坐标及 $h=.001,\ s=\sqrt{2h}$。设 $C=45^{1/4},\ J=(\operatorname{tr} Q^{-2})^{1/4}$，有 $\|z\|_4\le\min(C\|z\|,J\|\sqrt Q z\|)$。记 $G=\nabla U,\ v_i=hG(x_i),\ u_i=x_i-v_i,\ m=(u_1+u_2)/2$。用原式的

$$
\nu=h(\sqrt{82\gamma}+Cy^3/6),\quad l=y+C\nu,\quad
A=82+C^2l^2/2,\quad d=(2-hA)/4-y C\nu J^2/12 .
$$

有 $\|v_i\|\le\nu$，$\|u_i\|_4,\|m\|_4\le l$，$\|u_i\|,\|m\|\le y$。各相关线段的 Hessian 在 $[I,AI]$，$hA<1$，故提议中心映射在这两个点间非扩张。

## 共同高斯

令 $\delta=(u_1-u_2)/(2s),\ r=a/s$。提议密度 $q_i$ 的调和平均是中点高斯密度乘
$e^{-\|\delta\|^2/2}/\cosh(\delta\cdot\zeta)$，其中 $Y=m+s\zeta$。用 $\cosh b\le e^{b^2/2}$ 和 $\|\delta\|\le r$，它支配 $e^{-r^2/2}/\sqrt{1+r^2}$ 倍的高斯概率律

$$
\zeta\sim N(0,(I+\delta\delta^t)^{-1}).
$$

给定 Y 的两个接受率为 $\exp[-(L_i)_+]$。单调性与齐次性给出整个转移的交叠下端

$$
\rho\ge e^{-r^2/2}(1+r^2)^{-1/2}\exp[-E\max(0,L_1,L_2)] .
$$

这里使用 Jensen，拒绝原子未给正贡献。以下期望均在此共同高斯上。

## 梯形项

写 $w_i=x_i-m$，$F=1+y^2/2$。因 $DG$ 作用到常数 1 的二范在 $x_1,x_2$ 间至多 F，

$$
\|w_i-v_i\|\le a,\quad \|w_i-v_i\|_4\le D_4=a(1+h C F),\quad
\|w_i\|_4\le W=C\nu+D_4,\quad
\|w_i\|_\infty\le W_\infty=\sqrt n\nu+a(1+h\sqrt n F).
$$

原门负对数比为
$$
L_i=\tfrac h4(\|G(Y)\|^2-\|G(x_i)\|^2)
-\tfrac1{12}\int x_i(s\zeta-w_i)^3-\tfrac1{24}\int(s\zeta-w_i)^4 .
$$

丢末项，取使 $-h\|G(x_i)\|^2/4+\int x_i w_i^3/12$ 最大的固定 $i$，只对其支付梯度项。将此常数里的 $w_i^3$ 改成 $v_i^3$ 付 $T_0=yD_4W^2/4$。其余三项各付两号正部最大值的期望。

* 三次项用第一项的正部及差的正部，得 $T_1=s^3\sqrt{15}\,n(y+2a)/24$。对任意固定 $f$，$E(\int f\zeta^3)^2\le15 n^2\|f\|^2$。Wick 的六个全交错项由协方差算范至多 1，三次张量的裸平方由原 Fourier 卷积给 $n^2\|f\|^2$。其余九项由点方差至多 n 和同一算范得到。
* 二次项的协方差为单位阵减一个秩一正收缩。故 $\int x_i w_i\zeta^2$ 的均值至多 $n[h(\gamma+y^4/6)+ya]+C^2 yW$，最后一项用单位向量的四范。中心二范至多 $\sqrt{2n}\,yW$，由两项 Wick 和上述算范得到。两中心正部各付半个二范，取 $T_2=s^2\{n[h(\gamma+y^4/6)+ya]+(C^2+\sqrt{2n})yW\}/4$。
* 线性项系数 $x_i w_i^2$ 二范至多 $yW_\infty W$，两者差至多 $D=2aW^2+4ayW$，因为 $w_1-w_2=x_1-x_2$。两个中心高斯量和零的最大期望等于两标准差与差的标准差之和除以 $2\sqrt{2\pi}$，由全反号后相加得出。取 $T_3=s(yW_\infty W+D/2)/(4\sqrt{2\pi})$。

## 梯度项

从此只取上述固定 i。令 $A_0$ 是 $x_i$ 到 $u_i$ 的平均 Hessian，$D_m=DG(m),\ b=G(m)$，$V=\langle v_i,A_0 v_i\rangle$。有

$$
\|G(m)-G(u_i)\|\le D_G=a(1+l^2/2+h A F),\qquad
D_m\preceq \lambda A_0,
$$
$$
z=J(C\nu/2+D_4)/\sqrt2,\qquad
\lambda=1+z^2/2+z\sqrt{1+z^2/4}.
$$

首式把 $m-u_i$ 分成常数位移和二范至多 $ha F$ 的剩余。次式用原条件门的二维剪切，$m$ 与 $x_i-v_i/2$ 的四范距离至多 $C\nu/2+D_4$。因 $G(u_i)=(I-hA_0)v_i/h$，得
$\|D_m G(u_i)\|^2\le A\lambda V/h^2$。还有
$\operatorname{tr}D_m^2\le T=\operatorname{tr}Q^2+y^2\operatorname{tr}Q+n l^4/4$。

展开 $G(Y)=b+sD_m\zeta+R$，其中 $R=\Pi(hm\zeta^2+s^3\zeta^3/6)$。常数梯度和上述 $\int x_i v_i^3/12$ 合计至多 $-dV+\nu D_G/2+hD_G^2/4$。一次项里含 $G(u_i)$ 的部分与 $-dV$ 配方，利用
$(\sqrt V t-dV)_+\le t_+^2/(4d)$，给 $h A\lambda/(16d)$。余下线性项取高斯正部，二次项用迹，右端再加 $hs A D_G/(2\sqrt{2\pi})+h^2T/2$。

最后记 $B=\nu/h+D_G,\ D_*= \gamma+82\nu^2+l^4/6$。由 $0\le\langle b,m\rangle\le D_*$，沿原门的 Wick 计算，均值用上述秩一修正，得到

$$
E\|R\|^2\le R_0^2=3h^2n^2 y^2+15s^6n^3/36,
$$
$$
E\langle b,R\rangle^2\le R_1^2=
h^2(nD_*+C^3 B l)^2+2nh^2(C B l)^2+15s^6 n^2 B^2/36 .
$$

其中 $\langle m,Qm\rangle\le\gamma+82\nu^2$ 由两端凸性及 $\langle Qx,G(x)\rangle\ge0$。含 R 的部分共付 $h[2R_1+2s\sqrt{T}R_0+R_0^2]/4$。以上非负项相加即 [harmonic.py](harmonic.py) 的 price，结果见 [回执](harmonic.txt)。所有例外仅按边缘计一次，并未假定相距 $2a$ 的两个场均为独立 Gibbs 样本。
