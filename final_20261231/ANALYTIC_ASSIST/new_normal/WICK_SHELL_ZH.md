# 第一壳与趋零波数的完整一至三次回传，含尖球错位

保持[零模定理](WICK_THREE_ZH.md)的 M1 设定。取 $0<|k|\le10^{-6}$，波数按物理单位。记 $W=R|k|\ge1$，用作格点壳宽，Brownian 运动另记为 $\mathcal W$。不以光滑截断替代尖球。

## 1. 结论

记 $\Pi$ 为同一参考 Wick 一至三次系数投影，$\partial_u\Phi_k=\Pi L\Phi_k,\ \Phi_k(0)=Y_k$。设
$$
 S_k=\{j:|j|\le1,\ |k-j|\le1\},\qquad
 E_k=\{j:|j|\le1,\ |k-j|>1\},\qquad
 m_E=\sum_{j\in E_k}E_\mu |X_j|^2 .
$$
原有限盒稳态 $\mu$ 唯一，依平移不变性非零模均值为零。令 $\gamma=.001$，则
$$
 \boxed{\quad E_\mu\|\partial_X\Phi_k(u)\|^2\le
 C e^{-2\gamma u}\mathcal E,\qquad
 \mathcal E=1+\sqrt R\, W m_E .\quad}                                \tag{1}
$$
常数对上述质量、盒长及波数一致。总能量矩有界，故 $m_E=O(1)$。第一壳 $W=1$ 的 (1) 无条件至多损失 $\sqrt R$。若 $m_E=O(R^{-1/2})$ 则无损失。例如第一壳对应错位区上的平均高模易感度 $O(R^{1/2})$ 就充分，因为 $|E_k|\le C R^2$。未假定此高模条件成立。

令 $C_{k,u}=[(L\Phi_k(u))_{4,5}]^c$。用零模定理的 Itô 公式和[等时恒等式](WICK_STATIC_ZH.md)，现在取复共轭及实部，得
$$
 \begin{aligned}
 X_k(t)&=B_k(t)+H_k(t),\\
 B_k(t)&=\sqrt{2D}\int_{-\infty}^t\partial_X\Phi_k(t-v,X_v-m)\cdot d\mathcal W_v,\\
 H_k(t)&=\int_0^\infty C_{k,u}(X_{t-u})du,\qquad
 V|E B_k(t)\overline{B_k(0)}|\le C'\mathcal E e^{-\gamma|t|},\\
 \chi_k=VE|X_k|^2&=2\int_0^\infty E_\mu\|\partial_X\Phi_k(u)\|^2du
     +2V\operatorname{Re}\int_0^\infty E_\mu[\overline{\Phi_k(u)}C_{k,u}]du .
 \end{aligned}                                                        \tag{2}
$$
所以 $\chi_k/\mathcal E\to\infty$ 时，所有时滞的归一化二点函数必须由四五次回传 $H_k$ 重现，且 (2) 末行第二项与 $\chi_k$ 渐近等价。特别地，第一壳若有 $\chi_k\asymp R^{2-\eta}$ 且 $\eta<3/2$，不需任何外壳假设即可得此结论。这里只证明临界所需的反馈来源，未对 $H_k$ 作体积一致上界。

## 2. 系数方程及逐频界

将零模定理的三项展开改为每项总动量 $k$。一次系数为 $f_1$，二次为 $f_2(j,k-j)$，三次为 $f_3(p,q,j)$。取
$$
 F(j)={\bf1}_{S_k}(j) f_2(j,k-j),\quad
 G(j)=D\sum_{p+q=k-j}C_p f_3(p,q,j),\quad
 H(j)=D\sum_{p+q=k-j}C_p b_{-p,k-j} f_3(p,q,j).
$$
$F$ 在 $S_k$ 外直接定义为零，$G,H$ 先只在保留球内定义。按零模定理式 (3) 同一 Wick 配对计数，$\partial_u f_n=-D_n f_n+U_n$，现在
$$
 \begin{aligned}
 U_1&=4D\sum_{p+q=k} b_{-p,k} C_p F(p)
    -D^2\sum_{p+q+j=k} C_p C_q f_3(p,q,j),\\
 U_2(j,k-j)&=b_{j,k-j}f_1-\tfrac D3\sum_p C_p F(p)
                +6[H(j)+H(k-j)],\\
 U_3(p,q,j)&=-f_1/18+\tfrac13\sum_{\rm cyc}[2 b_{pq} F(j)-G(j)] .
 \end{aligned}                                                        \tag{3}
$$
第三行的 $F$ 含错位指示函数，因为 $p+q=k-j$ 是二次测试被求导的根，须在球内。$G$ 无此指示函数，三次测试与三次力的一对收缩只要求相加后的力输出及其输入在球内，未要求剩下两根输入的和在球内。

逐频界仍为零模定理 (5)。以下核对其正矩阵 (4) 所需改动。令 $\delta=|k|\le10^{-6}$。

* 对 $F(p)$ 的二次传播分母有 $d_p+d_{k-p}\ge(2-3\delta/\sqrt r)d_p$，由 $18|p|\le 3d_p/\sqrt r$ 得出。第一行的 $|b_{-p,k}|\le m/6+a\delta$，第二行 $|b_{j,k-j}|\le B_0+a\delta^2/4$。$H$ 在第二行只用于 $j\in S_k$，故 $|b_{-p,k-j}|\le B$，因两输入及其和均保留。
* 第三行 $F(j)$ 非零处，
$$
 |b_{pq}| C_j
 \le a/36+\left((B_0+a(2\delta+\delta^2)/4)/r-a/36\right)r C_j .
$$
这里 $p+q=k-j$。三次传播的重排估计用格点平移量 $k-j$，不改变原上界。第一行的双和可照旧放宽第三根保留限制。

由于 $B_0,m/6\ge.1,\ r\in[.22,.45]$，新矩阵逐项不超过原上包矩阵的 $1.001$ 倍。原[有理核验](check_wick_three.py)已得谱半径小于 $.99$，故仍收敛。

## 3. 分离一个真正的尖球错位

本节证明在 $|j|\le1$ 有
$$
 F(j)=F^\circ(j)-{\bf1}_{E_k}(j)F^\circ(j),\qquad
 G(j)=G^\circ(j)+{\bf1}_{E_k}(j)(\widetilde G(j)-G^\circ(j)),             \tag{4}
$$
其中三个延拓符号的四范数乘子范数均至多 $C e^{-\gamma u}$。此处只要求输入频带落在 $\Omega=\{|j|\le1\}\cup\{|k-j|\le1\}$。特别 $j\mapsto k-j$ 保持 $\Omega$，反射后调制给出四范数等距。测试方向的二范数乘子可直接按逐频界控制。

在 $G,H$ 中代入 $f_3=\int_0^u e^{-vD_3}U_3(u-v)dv$。凡是 $U_3$ 中带 $F(p),F(q),G(p),G(q)$ 或 $f_1$ 的项，照零模定理第 3 节直接延拓到 $\Omega$，保留 $p,q$ 的原球限制。这些项已知，记为 $G_0,H_0$。它们的乘子界为 $C e^{-\gamma u}$。具体地，固定 $v$，用 $k-j=p+q$ 展开多项式系数，得到 $p,q$ 两数组的卷积在 $k-j$ 处取值，再乘外部热因子 $e^{-vd_j}$。反射调制与点积界只需输入数组的二范数，用刚证的逐频估计即可。注意此处用的是已知原解在 $p,q$ 上的值，不在内部卷积里改变原解。

其余项定义为线性时间积分算子 $\mathscr G(F,G),\mathscr H(F,G)$，即以
$$
 \tfrac13[2 b_{pq} F(u-v,j)-G(u-v,j)]
$$
代替 $U_3$ 得到的对应项。它们只使用同一外部参数 $j$ 的未知值。定义 $F^\circ,G^\circ,H^\circ$ 为在 $\Omega$ 上解以下延拓方程的符号。

* $G^\circ=G_0+\mathscr G(F^\circ,G^\circ)$，$H^\circ=H_0+\mathscr H(F^\circ,G^\circ)$。
* $F^\circ$ 用 (3) 第二行与 $e^{-v(d_j+d_{k-j})}$ 的卷积，$H$ 改用 $H^\circ$，标量和仍为已知原解的和。

$S_k$ 对 $j\mapsto k-j$ 封闭，所以在 $S_k$ 上由上述线性 Volterra 方程唯一性与原解相同。再取 $\widetilde G=G_0+\mathscr G(0,\widetilde G)$，在 $E_k$ 上必为原 $G$。得到 (4)。这几组方程在每个有限盒均由有限时间区间的连续有界核迭代唯一确定。

延拓的乘子估计恰用零模定理的二乘二矩阵。因为
$b_{-p,k-j}=-m/6+a|p|^2+a p\cdot q$，四种点积界 $V_0,V_1,V_x,V_2$ 不变。外部 $e^{-vd_{k-j}}$ 等距共轭于热乘子，$b_{j,k-j}$ 的多项式界可在 $|j|\le2$ 上用固定光滑外延。两项 $6[H^\circ(j)+H^\circ(k-j)]$ 的代价不超过原来的 $12$ 倍单项代价。因此 $F^\circ,G^\circ$ 的自耦合矩阵仍有谱半径小于 $.9$，$\widetilde G$ 只用其右下角。即得所需乘子界。没有把错位区指示函数当作一致有界的四范数乘子。

## 4. 对错位区的实际代价

写 $Z=P_{E_k} X$，允许其复值。对 $\Phi_k$ 的三次项按 (3) 作一次热卷积，再作方向导数。三根中最多一根带 $F$ 或 $G$ 乘子。若其落在测试方向上，用二范数逐频界，另两根用通常的四范数。若其落在场上，用 (4) 把该根分成对原 $Y$ 和对 $Z$ 的四范数有界乘子。总动量为 $k$ 时空间积分只多一个模长 1 的相位。Wick 减项用 $D\sum C_p=S$，故
$$
 \|\partial_X\Phi_k(u)\|\le C e^{-\gamma u}
       (1+\|X\|_4^2+\|X\|_4\|Z\|_4).
$$

整数格点上 $Z$ 限于 $R-W<|n|\le R$。有确定性薄壳界
$$
 \|Z\|_4^2\le C\sqrt R\,W\|Z\|_2^2 .
$$
证明时把壳分成固定有限个角直径小于 $\pi/3$ 的片。每片 $Z_i$ 的平方只在 $|l|\ge cR$ 输出。给定这样的 $l$，能同时满足 $n,l-n$ 在壳内的格点数不超过 $C R W^2$。用边长 1 立方体覆盖，两个壳各扩大常量宽度，取到 $0,l$ 的距离 $r_1,r_2$ 作坐标，角变量积分后体积元为 $2\pi r_1 r_2\,dr_1 dr_2/|l|$。$W\ge1$，即得计数。对 $Z_i^2$ 的每个卷积系数用 Cauchy，再作 Parseval 得 $\|Z_i\|_4^4\le C R W^2\|Z_i\|_2^4$。有限片相加即可。

最后说明可把 $E_\mu[\|X\|_4^2\|Z\|_2^2]$ 估成 $C m_E+C e^{-cV}$。用[等时说明](WICK_STATIC_ZH.md)第 2 节的 $U,H_X$ 与 $LU\le-c_0\|H_X\|^2+C$，取 $0<\theta<c_0/2$。则 $B=e^{\theta VU}$ 满足
$$
 LB\le\theta V B(-c_0\|H_X\|^2/2+C)
      \le\theta V(-B+C' e^{\theta V M})
$$
对固定大 $M$ 成立，因 $U$ 大时 $\|H_X\|$ 一致大。给 $B$ 作有界光滑递增凹截断，导数在 $[0,n]$ 上为 1、$[2n,\infty)$ 上为 0。稳态与链法给 $E_\mu[B{\bf1}_{B\le n}]\le C'e^{\theta V M}$。送 $n$ 到无穷，在 $U>2M+1$ 上 $E_\mu[U{\bf1}_{U>2M+1}]\le C e^{-cV}$。用 $\|Z\|_2\le\|X\|_2\le\|X\|_4$ 切两区即得。代入薄壳和梯度界证明 (1)。

这项控制只来自原尖球错位、实际高模强度与卷积几何。它没有证明原四五次回传不能抵消，亦未假设任意两条物理波数的涨落相互独立。
