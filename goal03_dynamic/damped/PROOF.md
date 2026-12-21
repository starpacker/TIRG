# 固定观测下的方向信息损失

在原三维盒连续稳态上，即使连续无噪声地观测原三个复模，A、B 分别至少丢失全场方向信息的 **2.17% 和 2.23%**。这部分损失来自投影，原离散取帧和独立读出噪声由数据处理继承此界。所有数字沿用[联合账本](../joint/REPORT.md)中有关稳态矩的条件。

记 $V=\mu\|v\|^2$ 为真实全场方向 KL 率，$I_O(T)$ 为连续可见路径与其倒序的 KL。表中前三列对每个 $T>0$ 都成立，故不要求信息率极限存在。最后一列针对原五帧，总时长 .016。

|相机|$V-I_O(T)/T$ 下端|损失比例下端|$I_O(T)/T$ 上端|五帧 KL 上端，nat|
|---|---:|---:|---:|---:|
|A|.02546578719846158|.02173904024014440|1.07910328401407504|.00592917568931615|
|B|.02612598687449608|.02230262412671325|1.07813915956674025|.00590163880051161|

两台相机的表列分别是单侧证书。表中数值的差异没有给出真实 KL 的排序，也没有验证临界指数。

## 1　以真实全场率为基准

按[全时长控制](../strong_control/PROOF.md)取倒序稳态过程 X，$O,H=I-O$ 为可见与隐藏投影，$U=U_f$ 为显式二次流，$E=v-U$ 为梯度。记

$$
 e^2=\mu\|E\|^2\le\tau^2,\qquad
 S=\mu\|U\|^2\le V_{\max},\qquad
 \mu(E\cdot U)=-e^2,\quad V=S-e^2.
$$

$\tau,V_{\max}$ 来自 [force_cv](../force_cv/checked.json) 的 norm_upper 和 [channel](../channel/rescale.json) 的 full.upper。下文内积为实空间内积在倒序过程和归一时间 $dt/T$ 上的平均。记 $\alpha=HU$，从 $d(0)=0$ 开始令

$$
 d'=H\Delta B/2+w,\quad \Delta B=B(X+2d)-B(X),\quad
 w=y\alpha-\lambda d.
$$

实际用于比价的路径为 $X+2d$，其可见投影与 X 完全相同。相对正向漂移的控制为 $-2(v+R)$，其中 $R=-w+Z_o,\ Z_o=O\Delta B/2$。用噪声 $\sqrt 2$、截停能量的 Girsanov 与熵下半连续，沿用[路径复核](../strong_control_review/REVIEW.md)，有

$$
 I_O(T)/T\le V+2\langle U,R\rangle+2\langle E,R\rangle+\|R\|^2 .
$$

取 $b\ge1/2,\ 0<y<b,\ c=b/y>1$。对 $R+(b-1)U/(c-1)$ 与 E 的交叉用 Young，并保留 $\langle E,U\rangle=-e^2$，得到

$$
 I_O(T)/T\le V+\frac{(2b-1)e^2+(b-1)^2 S}{c-1}
       +2b\langle U,R\rangle+c\|R\|^2.                          \tag{1}
$$

直接令 $b=1$ 也会得到正损失，A、B 分别至少 .024665、.025291。保留得分的有符号内积使两者各增加约 .0008。

## 2　按壳分配反馈的交叉项

令 $P=I+.66871K$。由[面对角耗散](../burn_stein/PROOF.md)沿线段积分，$d\cdot\Delta B/2\le-d\cdot Pd$。因此

$$
 \langle w,d\rangle-\langle d,Pd\rangle\ge E\|d(T)\|^2/(2T)\ge0 .
$$

令 $M=O\,DB(X)H,\ G=M^* OU,\ Z_o=Md+R_o$。在 (1) 末两项中取出 $2b\langle OU,R_o\rangle+c\|Z_o\|^2$，其余加上上式左端的 $2c\lambda$ 倍。对固定 d，有

$$
 \begin{aligned}
 c\|w\|^2-2b\langle\alpha,w\rangle+2c\lambda\langle w,d\rangle
 =c\|w-y\alpha+\lambda d\|^2-c\|y\alpha-\lambda d\|^2 .
 \end{aligned}
$$

这说明只保留该标量能量约束且固定乘子时，逐点极小值就在所选 w。单独允许各壳有不同强度不会降低这个配方的逐点极小值。此观察不排除使用更多动力学约束改善结果。

取 $\lambda=82$。代入后关于 d 的线性项是 $2b\langle\lambda\alpha+G,d\rangle$，二次项为 $-c\lambda\langle d,(2P+\lambda)d\rangle$。再对 d 取上确界，得到

$$
 by\big[-\|\alpha\|^2+\lambda^{-1}\langle\lambda\alpha+G,(2P+\lambda)^{-1}(\lambda\alpha+G)\rangle\big].
$$

记 $p_k=1+.66871 k$，$z=.122$。选择正数 $t_k=\lambda/[z(2p_k+\lambda)-1]$ 逐壳使用 $2\alpha_k\cdot G_k\le t_k\|\alpha_k\|^2+\|G_k\|^2/t_k$。此时方括号内 $\|G_k\|^2$ 的系数在每个壳上恰为 $(1/\lambda+1/t_k)/(2p_k+\lambda)=z/\lambda$。经过立方群平均，定义

$$
 F=\mu\sum_i(1-f_{K_i})\frac{t_{K_i}-2p_{K_i}}{2p_{K_i}+\lambda}|U_i|^2,\qquad
 f_9=1/3,\ f_{18}=1/6,\ f_{45}=1/12
$$

且其余 $f_k=0$。因此上确界至多为

$$
 by\left[F+\frac z\lambda M_4^2 U_{O,4}^2\right],\qquad
 M_4\ge\|\|M\|_{\rm op}\|_4,\quad U_{O,4}\ge\|\|OU\|\|_4.
$$

完整上端为

$$
 V+\frac{(2b-1)e^2+(b-1)^2 S}{c-1}
 +by\left[F+\frac z\lambda M_4^2 U_{O,4}^2\right]
 +2b\sqrt{o_2}\,r_*+c n_*^2,                                   \tag{2}
$$

其中 $o_2$ 为[可见二次流能量](../vis_flow/visible.json)上端，$r_*,n_*$ 分别上包 $\|R_o\|,\|Z_o\|$。用原[物理生成元二次测试](../vis_flow/PROOF.md)，[static.py](static.py) 对两个多项式联合定价，分别得到

$$
 F\le-.24471971881970490768,\qquad 2S+F\le2.06886690571131180258.
$$

损失下端取 $b=1.037$，A、B 分别 $y=.366,.370$，保留真实 V，只用 $S\le V_{\max}$ 和 $e\le\tau$。所得正下端除以 $V_{\max}$ 给比例下端。绝对上端另取 $b=1,y=.5$，此时 $V+e^2=S$，直接支付 $(2S+F)/2$。

## 3　时均高阶位移与可见反馈

对 $m=4,6$ 以 $\|d\|^{m-2}d$ 测试隐藏方程。设 $A=P+\lambda$，$D^2=(1+\lambda)A^{-1}H$，$E_T$ 表示路径和时间平均。舍去非负末态，并在 A 度量内用 Cauchy，

$$
 E_T[\|d\|^{m-2}d\cdot A d]\le
 y^2 E_T[\|d\|^{m-2}\alpha\cdot A^{-1}\alpha].
$$

故由 $A\ge(1+\lambda)I$ 和 Hölder，

$$
 (E_T\|d\|^m)^{1/m}\le g_*\|\|D U\|\|_m,\qquad g_*=\frac{y}{1+\lambda}.
$$

这个价格是时均量。用它和稳态 X 的相应概率范数在同一归一时间测度内做 Hölder，按[原漂移的可见三项](../feedback_cost_review/REVIEW.md)得到

$$
 r_*=(B_2+B_3g_*)g_*^2,\qquad n_*=A_1g_*+r_* .
$$

### 投影高斯项的严格扣除

对任意与共轭相容的 $0\le D\le I$ 实对角收缩，令 $Z=.824 e_0+G_0$ 为比较场，$G_0$ 为完整中心高斯场。$U(Z)$ 各实坐标是中心二次型。记

$$
 L=\|DU(Z)\|^2,\quad J=\|U(Z)\|^2-L,\qquad
 a=E(L+J),\quad d_0=E L .
$$

对标准高斯向量的任意两个实对称中心二次型 $X_B,X_C$，由 Wick 配对，

$$
 \mathrm{Cov}(X_B^2,X_C^2)
 =8(\mathrm{tr}\,BC)^2+32\,\mathrm{tr}(B^2 C^2)+16\,\mathrm{tr}(BCBC)\ge0.
$$

最后一步用 $|\mathrm{tr}(BCBC)|\le\|BC\|_{\rm HS}^2$。因此 $E(LJ)\ge EL\,EJ$。对三次幂使用 $E(L^2J)EJ\ge E(LJ)^2$ 及交换 L、J 的版本，零均值按连续情形处理。对 $m=4,6$ 均得到

$$
 E\|DU(Z)\|^m\le E\|U(Z)\|^m-a^{m/2}+d_0^{m/2}.
$$

$a,d_0$ 由每个输出 k 的 Wick 二次矩 $\sum_{i+j=k}2u(i,j)^2/(q_iq_j)$ 精确求和。原高斯上端沿用 [feedback_op](../feedback_op/PROOF.md)，线性和二次位移项仅使用 $\|D\|_{\rm op}\le1$。短时控制单取 $D=H$，其相应高斯均值约 .933625。阻尼时均使用上面的 D，相应均值约 .742125。

### 共同耦合

[prices.py](prices.py) 用 [burn_stein](../burn_stein/transfer.json) 对同一耦合更新径向、横模、梯度与各混合矩，14 阶以上保留上游同一耦合值。[可见矩阵](../sensor_row/PROOF.md)的角向代价用 [strong_angular](../strong_angular/PROOF.md) 对同次幂取小。全场 U 的线性项沿用原矩阵范，将位移因子更新，二次项沿用原非零模常数，零模交叉使用 $\||W_0|\|W_\perp\|\|_p$。可见流四范用[原球面公式](../strong_control/PROOF.md)和新位移重算。以上同一耦合的价格各自恢复为物理边缘范数后才组合。

|相机|$M_4$|$U_{O,4}$|阻尼 $\|\|DU\|\|_4$|阻尼 $\|\|DU\|\|_6$|
|---|---:|---:|---:|---:|
|A|6.679291|.830628|1.856451|3.144872|
|B|6.606906|.833154|1.856451|3.144872|

## 4　原短电影与复算

原五帧另取 $\lambda=0$，对 H 投影使用点态卷积上界 $\|d(t)\|_{L^p}\le g(t)\|\|HU\|\|_p$，$g'=y-g$。将 .016 分成 128 格，用 $x=(j+.5)/128$，$j=0,\ldots,127$，逐格选定

$$
 y_A=(766+84x+64x^2)/1000,\quad y_B=(768+83x+62x^2)/1000.
$$

按[可见有符号公式](../vis_flow/PROOF.md)用参数 .1465，由 $1/12,1/6$ 两端线性插值得到交叉上端。逐格验证入口上端 $u\le y$。在格内用 $g(s)\le u+s(y-u)$，以 $u+(y-u)(h-h^2/2+h^3/6)$ 作下格入口上端，$h=.016/128$。仿射多项式幂逐项精确积分。反馈分格没有离散化真实扩散。

从仓库根运行 `python -B -X utf8 goal03_dynamic/damped/verify.py --full`。脚本核对 [static](static.json)、[combined](combined.json)、[prices](prices.json)、[solved](solved.json)，并用[独立程序](../strong_control_review/verify.py)检查两套低阶消去和费用的上端。省略 --full 时复用两套静态多项式回执。上游抽样失准事件及数值假设照旧。这里没有新轨迹或确认集访问，初态和时间步仍需沿用各自证书。以上改进没有给出原 A/B 差异的双侧分辨率。
