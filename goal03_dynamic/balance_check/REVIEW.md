# 公共项与有符号一维核的独立复核

公共相关函数的导数确实可以转移到权上。审核 [move.py](../balance/move.py) 与 [prices.py](../balance/prices.py) 未发现影响上端的错误。六零模整组上端复现为 $0.00010091062766837686$。该上端没有给出相机方向。

## 符号与尺度

这里 $z$ 以帧计，$h=1/250$，$n_a=n_c=1,\ n_d=2$，$Q=\sum_i n_iq_i=101.896$。记 $F=X_aX_cX_d^2$，$M(z)=\mu[F P_{hz}Y^6]$。由于无共轭配对，$L^- F=-QF+\sum_{\text{槽 }i}D_i^- f_i$。因此由[早端分部](../early_ibp/PROOF.md)，
$$
 M'=h\big(-QM+\sum_i n_iG_i\big)=h\big(QM-\sum_i n_i R_i\big),\qquad G_i=2q_i M-R_i .
$$
$R_i$ 为[两项正向费用](../early_gauss/PROOF.md)所包的相关。记移动到晚端的八次权为 $b_i$，将早端改用分部式的二十次权为 $c_i$。取分段二十次连续 P，$P(4)=0$，加上 $\int_0^4(PM)'\,dz+P(0)M(0)=0$。各系数为
$$
 \begin{array}{c|c}
 M(0)& C+P(0)\\
 M(z)&P'(z)+hQP(z)+2\sum_i q_i c_i(z)\\
 G_i&g_i-b_i-c_i\\
 R_i&-c_i-hn_iP\\
 \text{晚端 }i&e^{h(Q-q_i)z} b_i
 \end{array}
$$
原 $g_d$ 已合并两个 d 槽，$c_d$ 与 $b_d$ 也已合并。在额外的 P 项中需要重数二。$P'$ 与 $2q_i c_i$ 前均不带 h。[参数](../balance/params.json)中 $b,c$ 的分母为 $10^{15}$，P 的分母为 $10^{17}$，相邻格共用一个 P 端点。$P(0)=-.00010847320232462$。静态系数 C 的区间为正，程序另核对用于定价的保守比值不小于 [原静态上端](../six_static2/checked.json)。

## 一维独立积分

[one.py](one.py) 只依赖标准库和输入 JSON。对[独立的 60 组切点](../six_review/cuts.json)逐项取 $x=j+u,z=p+\lambda,y=x-z$。在 $0<u<\lambda$ 和 $\lambda<u<1$ 分别固定 $\lfloor y\rfloor$。把切点指数的分子减去 $\sum_k 1000q_k|y-\min(x,\tau_k)|$，再对每个早于 y 的标记乘 h。所得指数分子为 $a+b u+c\lambda$。直接对 u 积分，非零斜率用两个端点的指数差乘 $250000/b$，零斜率乘长度。十二格有符号积分各自落入[前次原核区间](../collapse/kernels.json)。

重新按幂次展开，常量指数取 56 阶，格内取至总次数 20，按[原有截断与取整保护](../six/PROOF.md)计入余项。所有权都先由 Bernstein 形式转为常规幂，多项式逐项求导、相加后才转回二十次 Bernstein，未使用被审查的升阶和导数矩阵。各基的积分为 $1/21$，所以半径乘系数绝对值的均值，中心乘有符号均值。额外用 $M(z)=1+z+z^3,\ R_c=1,\ R_d=z$，解出 $R_a$，在四格上直接逐幂积分。扣除另作变换的 b 后，替换前后差精确等于零。

## 单位价格与合计

[audit.py](audit.py) 不导入 balance。直接由各上游回执重建 12 格早晚端及公共项，检查 [early_gauss](../early_gauss/checked.json) 的中心与半径。所有已选 Hölder 权均为 1。344 组中 95 组正向漂移单独计价，174 组合一条旁腿，75 组合两条。逐行核对每条腿恰好使用一次且合并腿同刻，检查 $\sum1/p=1,\ \sum j/p=3$。取各 p 的最小公倍数后用整数幂验证上端。梯度用六次幂直接验证，其中 12 来自两倍交叉梯度与六次幂的导数。相对时距 $r=x_{\rm cell}+1-t_{\rm cell}$ 仅在 t 的小数部分较大时减一。

二维部分复用[已审过的原始 Bernstein 数组](../collapse_review/TRANSFER.md)。对移动的 45 面以 $n_j-\mathbf1_{i=j}$ 为第二槽重数，独立核对变化量和两类费用。未移动的对照方案也须用这 45 面的未舍入数组，直接使用已展示的 23 位上端会改变末位。其他 299 面直接沿用原回执的格内绝对质量上端。三套参数的七项费用、中心、半径与最终扇区上端均和 [move.json](../balance/move.json) 相符。

在仓库根运行下式，比对 [checked.json](checked.json)。

~~~text
python -B -X utf8 goal03_dynamic/balance_check/audit.py
~~~

仅需一维复核时运行同目录 one.py。未重做上游物理矩证明、优化搜索或静态抽样。没有新增轨迹，也没有以稳态替换原离散启动律。
