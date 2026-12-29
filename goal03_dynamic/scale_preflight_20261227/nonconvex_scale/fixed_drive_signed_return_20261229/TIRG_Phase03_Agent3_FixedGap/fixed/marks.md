# 两台原相机的方向 KL 可直接比较

本节针对固定非零物理驱动的真实连续稳态和原五帧。只需两台相机各自的概率律，不需要同时采集或构造左右窗口的乘积律。上界适用于任意接近饱和的后验，不要求先证方向 KL 和后验二矩同幂。

## 1　B 的三个标记

驱动符号 $s$ 和播放方向 $\epsilon$ 独立均匀，令 $\tau=s\epsilon$。相机 A 看 $a,b,c$，B 看 $a,b,d$，对应 $a=(1,0,0), b=(1,1,0), c=(1,2,0), d=(2,1,0)$。$C$ 可以是共有的原始带噪 $ab$ 电影，也可以是 A 的 $bc$ 电影，后者通过交换空间轴等同于 B 的 $bd$ 电影。

反号再做第一轴半周期平移，保持 A 全部读数的分布，B 下只使 $d$ 变号，噪声同步变换。因此 $(Y_A,\epsilon)$ 与 $s$ 独立，特别对 $C$ 成立。固定已知 $s$ 时的 B 方向 KL 和二矩记为 $I_B,H_B$，两个符号下相同。对 $Y=Y_B$ 定义
$$
 u=E[s|Y],\quad v=E[\tau|Y],\quad w=E[\epsilon|Y],\quad c_0=w-uv,
 \quad p_B^2=E u^2 .
$$
以下期望在四臂等权混合下取。记 $\pi_\sigma=(1+\sigma u)/2$，$l_\sigma=E[\epsilon|Y,s=\sigma]$，
$$
 j(x)=2x\operatorname{atanh}x,\qquad
 q=\sum_{\sigma=\pm1}\pi_\sigma l_\sigma^2,\qquad
 L=\sum_{\sigma=\pm1}\pi_\sigma j(l_\sigma).
$$
反序交换正倒两臂，故 $E q=H_B$，$E L=I_B$。不揭示 $s$，改按 $\tau=\pm1$ 分两组，则 $H_\tau=E v^2$，$I_\tau=E j(v)$。这里的 KL 均为单向 KL，因反序对称等于反向。给定 $\tau=+$，即正驱动正片与负驱动倒片各半。

令 $A_C=E[u^2|C]$，$V_C=E[v^2|C]$，$K_C=E[j(v)|C]$，$e_C=E[w|C]$。有
$$
 \boxed{\begin{aligned}
 D_H&=H_B-H_\tau=E\frac{c_0^2}{1-u^2},\\
 D_I&=I_B-I_\tau=E[L-j(v)]\\
 &=E_{Y|\tau=+}D_{\rm KL}\big(P(s|Y,\tau=+)\Vert P(s|Y,\tau=-)\big).
 \end{aligned}}\tag{1}
$$
第一式用 $q=v^2+c_0^2/(1-u^2)$，因为给定 $Y$，二点随机量 $s l_s$ 与 $s$ 的协方差是 $c_0$，中心化后二者线性相关。第二式用 $\tau=\pm$ 的 $(s,Y)$ 联合律做 KL 链式法则。已知 $s$ 时负驱动臂将播放方向互换，KL 数值相同。按非负条件 KL 计算 $D_I$ 可免去两个宽区间相减。

## 2　共有边缘上界

对每个上述 $C$，
$$
 \boxed{H_C\le 2\{E[A_C V_C]+D_H\},\qquad
 I_C\le17\{E[A_C K_C]+D_I\}.}\tag{2}
$$
即使两种信号在 B 独有模的同一稀有读数上增强，乘积也只需使用给定共有读数后的两个均值。

首先 $e_C=E[uv|C]+E[c_0|C]$，所以
$$
 |e_C|\le \sqrt{A_C V_C}+\sqrt{(1-A_C) E[q-v^2|C]} .
 \tag{3}
$$
平方积分得二矩上界。若令 $M_C=E[uv|C]$，还得到
$$
 \big|\sqrt{H_C}-\|M_C\|_2\big|\le\sqrt{D_H}.\tag{4}
$$

用 $j(x)=2\sum_{k\ge1}x^{2k}/(2k-1)$，逐项 Jensen 得
$L-j(v)\ge 2(q-v^2)$，$L\ge j(w)$。固定 $C$，写 $D=E[L-j(v)|C]$。

- 若 $|e_C|\le15/16$，因 $j(x)\le4x^2$ 在此区间成立，用 (3)、$K_C\ge 2V_C$ 得 $j(e_C)\le4(A_C K_C+D)$。
- 若 $A_C\ge1/16$，直接用 $j(e_C)\le E[L|C]=K_C+D\le16A_C K_C+D$。
- 余下 $x=|e_C|>15/16,A_C<1/16$。令 $r=\operatorname{sgn}e_C$。条件于 $C$，事件 $|u|\le1/2$ 且 $1-rw\le 2(1-x)$ 概率至少 $1/4$，因为两条件失败概率分别至多 $1/4$ 和 $1/2$。在交集上 $rw\ge2x-1\ge7/8$，且 $|v-ru|=|E[s(\epsilon-r)|Y]|\le1-rw$，所以 $|v|\le5/8$。由 $j(t)/t^2$ 在正半轴递增，
$$
 L-j(v)\ge j(w)-j(v)\ge(24/49)j(2x-1)\ge(12/49)j(x).
$$
最后一步代入 $j(2x-1)=(2x-1)\log(x/(1-x))$，利用 $(2x-1)/x\ge14/15$，$\log(x/(1-x))\ge\log15$ 和 $\log((1+x)/x)\le\log(31/15)$。故 $D\ge(3/49)j(x)$，又 $49/3<17$。三种情况积分即得 (2)。

### 一个可择优使用的上端

若 B 全部读数上的共定位更易估计，可用
$$
 \sqrt{I_C}\le\sqrt{E[u^2 j(v)]}+\sqrt{D_I}.\tag{5}
$$
事实上 $j(w)\le (w^2/q)L$，$j(v)\le (v^2/q)L$，均由 $j(\sqrt x)$ 的凸性获得。$q=0$ 时各项置零。写 $z=v^2/q$，
$$
 \sqrt{j(w)}
 \le |u|\sqrt{zL}+\sqrt{1-u^2}\sqrt{(1-z)L}
 \le |u|\sqrt{j(v)}+\sqrt{L-j(v)} .
$$
第二步将 $\sqrt{zL}$ 上包为 $\sqrt{j(v)}+\sqrt{zL-j(v)}$，余下两项用 Cauchy。由 Jensen 与三角不等式得 (5)。

## 3　A 独有模的正增量

对 $C=ab$，剩余 A 模是 $c$。对 $C=bc$，剩余 A 模是 $a$。令 $X$ 为这个剩余模的十个白化无噪实分量，$Y_t=\sqrt t X+G$，$G$ 为独立标准高斯。这里 $t\in[0,1]$ 是**精度**。定义
$$
 \Delta(t)=E[X\mid C,Y_t,\epsilon=+]-E[X\mid C,Y_t,\epsilon=-],
 \quad w_t=E[\epsilon|C,Y_t].
$$
在四臂混合或固定正驱动下，
$$
 \boxed{\begin{aligned}
 I_A&=I_C+F_C,\qquad F_C=\tfrac12\int_0^1 E|\Delta(t)|^2dt,\\
 H_A&=H_C+G_C,\qquad G_C=\tfrac14\int_0^1 E[(1-w_t^2)^2|\Delta(t)|^2]dt .
 \end{aligned}}\tag{6}
$$
证明固定 $C$，将读出除以 $\sqrt t$，以噪声方差 $1/t$ 求导。两种条件高斯卷积分数之差是 $t\Delta$，由热方程相对熵耗散式，精度微分给 $\tfrac12 E_+[|\Delta|^2|C]$。固定 $C$ 时各臂条件输入均有有限二矩，独立耦合给条件 KL 在零精度的极限为零。后按正臂 $C$ 分布用非负积分交换。反序使两臂条件均值互换，平方不变，可用混合平均。正噪声下两臂的 $C$ 分布等价。最终积分有限由原未条件化的高斯卷积 KL 保证，无需跨臂条件二矩在 $C$ 上可积。第二式来自等价 Brownian 读出 $t X+B_t$ 下 $w_t$ 的创新系数 $\operatorname{Cov}(\epsilon,X|C,Y_t)=(1-w_t^2)\Delta(t)/2$ 与鞅等距。给定终点，桥不额外提供信息。

## 4　完整两机的直接判据

由 (2)、(6)，
$$
 \boxed{I_A\le \min_{C=ab,bc}\{17 E[A_C K_C]+F_C\}+17D_I .}\tag{7}
$$
同理 $H_A\le\min_C\{2 E[A_C V_C]+G_C\}+2D_H$。还有 $I_A\ge\max_C F_C$ 和 $I_A\ge2(\|M_C\|_2-\sqrt{D_H})_+^2$。若对一个 $C$ 及 $I_B>0$ 有
$$
 D_I/I_B,\quad E[A_C K_C]/I_B,\quad F_C/I_B\ \le p_B^2 R^{o(1)},
$$
则 $I_A/I_B\le p_B^2 R^{o(1)}$，即使 $I_B/H_B$ 暂无控制。若直接有 $F_C/I_B\ge p_B^2 R^{-o(1)}$，相应的下端也成立。这些量来自两台原相机各自的概率律，不需混合电影上的逆密度比或额外的 A 尾部假设。

$D_I$ 可以包含共有边缘自身的方向证据，不能假定其小。$E[A_C K_C]$ 保留了是否集中于同一稀有共有读数的代价，不能换成 $p_B^2 I_\tau$。$F_C$ 是 A 独有模的实际额外 KL。上述三个物理量的临界幂仍待证明。本节不把充分上界视为等价定理，不给出 $I_B$ 或 $p_B$ 的非零指数。
