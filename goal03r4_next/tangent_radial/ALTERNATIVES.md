# 两个不同速度的筛选

[正式径向矩](PROOF.md) 取固定对角继承。以下比较两种仍沿真实被动提议的速度表示。都不和主表拼接。

## 含四次 Hessian 的直接传播

[energy.py](energy.py) 在 $\int X^4\le2000$ 使用 $b'=H J b+\sigma U$ 的接受更新，在更大场的接受分支取 $b'=0$。拒绝总是保留 $b$。设 $V=\int X^4$。在好场，
$0\preceq C'(X)\preceq\frac12\sqrt{42.508\, V}\le146$，因为 $C'(X)[y,y]=\int X^2y^2/2$。[四次常数](../memory_rate/BOUNDS.md) 的同一 Fourier 支撑覆盖此处。故 $J$ 谱在 $(0,.999]$。取 $L$ 为非零隐藏子空间，记 $z=L C'(X)L b$，则 $\|z\|^2\le146\,z\cdot b$。

在 $L$ 上写 $d_q=1-hq$，试正权 $w_q$。若存在公共 $c>0$ 使 $y_q=c w_q<1/h$ 且

$$
 y_q^2-\left[(1-d_q^2)/h+146d_q\right]y_q+146^2/4\le0,
$$

则 $LJL$ 对该权收缩。确切地，从
$\|L b\|_w^2-\|dLb-hz\|_w^2$
减去 $(h/c)(146z\cdot b-\|z\|^2)$，所余逐坐标二次式的行列式非负即上述条件。[代码](energy.py) 用有理数取足以控制 $A_0(q)^2$ 的八个壳权，另用单位权。零到非零的泄漏至多 $h\sqrt V\|b\|/2$，带权另乘 $\sqrt{\max w}$。对 $p=2$，用
$E V\|b\|^2\le t E\|b\|^2+\|(V-t)_+\|_2\|\|b\|\|_4^2$。
若 $t\ge200$，由 $\Pr(V>t)\le\exp(.3\sqrt t-t/24)/.62632568=:p_t$ 及指数切线得
$\|(V-t)_+\|_2\le\sqrt{2p_t}/(1/24-.15/\sqrt t)$。
对 $p=4$，只用好场 $V\le2000$。各步分别作 Minkowski，源项用 [PROOF.md](PROOF.md) 第 3 节，采用 forcing 加原 [一步矩阵弦](../tangent_source/price.py) 的保守输入。

径向投影若直接用 $L_w=\sum_{q>1}A_0(q)^2|X_q|^2/w_q$，则
$E L_w\|b^\perp\|_w^2$ 可由上述同样切线界支付，改用 $p_t=2.74 E_G e^{s L_w-st}$，衰减率 $s$。零模项另按四范单付。[输出](energy.txt) 中第 15 步 $b$ 的 RMS 不超过 .022464，非零部分不超过 .010163，$A_0$ 加权不超过 .002974。单独径向 RMS 给 .004530 左右，单此一项的充分价格已不利。它没有利用 [有限移位](LAGS.md)。

大场 $B=0$ 的当步得分以 $L^1$ 付，不使用全局 $1/r$ 数值上限。由拒绝原子的定义，给定过去有
$E|Z_i|\le2 E_\xi\alpha |A_i|$。
每步均中心化，若在受限测试中略去全部坏场 $Z_i$，则乘测试振幅的 TV 费至多 $\sum E 1_{\rm bad}\alpha |A_i|$。这里 $A_i=\lambda_i+\xi\cdot Jb/\sigma-\chi D_x b$，当前裸得分二范小于 10 由 $E_i^2+O_i^2$ 的期望小于 2 和单步钟得。$V\in[k,2k]$ 时 $\|X\|\le(2k)^{1/4}$，$\|G(X)\|\le82\|X\|+42.508\|X\|^3/6$，$\|G'(X)\|\le82+3.26\sqrt{2k}$。由 $D_x=[G(z)-G(X)-\sigma G'(X)\xi]/2$ 及 $\|\|\xi\|\|_3<12$，代码按二倍分层乘 $\sqrt{p_k}$，再乘速度二范上包。末一层再加同额覆盖其后所有层，因为正多项式按 $k$ 倍增至多增长 $2^{9/4}$，$\sqrt{p_k}$ 的倍增比从 $k=2000$ 起已小于 $2^{-4}$。总额小于 $4\cdot10^{-12}$。正式对角法没有这项关停。

## 不改变高斯散度的速度旋转

在原 $W=HJ$ 上另外试 $B=W b+K\xi$。$K=\sigma(k u^\top-u k^\top)$ 是隐藏空间内可预测的反对称矩阵，$u$ 是隐藏单位向量，$k\perp u$ 对 $b$ 线性。$\xi^\top K\xi=\operatorname{tr}K=0$，故高斯传输项不变。接受门导数变化为
$\xi^\top(u k^\top-k u^\top)\nabla_\xi D$。在 $\xi$ 上作一次分部，因反对称场的散度为零，拒绝原子价格严格不变。接受项用 [velocity](../velocity/PROOF.md) 第 4 节的二阶相消，限制 $u,k$ 为隐藏方向。程序取 $u$ 沿 $H E\nabla_\xi D$，长度为零时任取。记该均值长度为 $a$，则 $k=(H-uu^\top)Y_W b\,a/\max(.04,a)^2$。

对 $A=A_0$，$\langle A z,W b+K\xi\rangle$ 的线性项为 $\sigma A W b-K A m$。中心二次项方差为
$\sigma^2\|AK-KA\|_F^2/2$，
这里 $m=X-hG(X)$。两项严格正交。在 [固定场](rotate.txt) typ 上，原相机 A 的该方差矩阵迹从 .01847 降到 .000961 左右，最大本征值仅从 .000470 降到 .000385。程序同时显示 [速度门](../velocity/PROOF.md) 的充分矩阵扣去 $30(A_0 X)^{\otimes2}$ 后的全方向上端，从 .03093 降到 .01505，typ2 仍约 .04836。这里采用原子 Young 价格 .45，接受部分取三种 .5、1、2 中按整矩阵较好的支撑。全程只在预先指定的场上作浮点筛选。旋转会增加传入后一步的随机速度，故没有把该诊断当作总体改进。

## 复算

    python -B -X utf8 goal03r4_next/tangent_radial/weights.py
    python -B -X utf8 goal03r4_next/tangent_radial/cubic.py
    python -B -X utf8 goal03r4_next/tangent_radial/energy.py
    python -B -X utf8 goal03r4_next/tangent_radial/rotate.py

这些试算均只作静态积分或矩传播。主表另有 [复算命令](LAGS.md)。
