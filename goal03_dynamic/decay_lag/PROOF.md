# 零模终端权的有限时距传播

在原三维连续生成元下，利用零模与其余模式的不同漂移，最远一格的八次零模终端权对三项反向矩的收费下降约 14%。这里降低的是上界，未得到有符号余项或 KL 指数。

## 1　允许隐藏场权随方向变化

记 $y=X_0-.824$，$z=y+.824$，$\phi=X-X_0e_0$，$v=\|\phi\|^2$，$\delta=.115$，$U=y^2+\delta v$，原实场生成元为 $\mathcal L$。对每个目标 $n\in\{1,2,3,4\}$，取

$$
 F_n(y,v)=\sum_{i=0}^n c_i y^{2(n-i)}(\delta v)^i,\qquad
 c_0=1,\quad c_i>0.
$$

本次优化允许系数偏离二项式。证书同时要求

$$
 y^{2n}\le F_n\le U^n,\qquad
 \mathcal L F_n\le n A_n U^{n-1}-n b_n F_n.                   \tag{1}
$$

例如 $n=4$ 可取 $A_4=51.8,b_4=3.5$，系数依次为 $1,3.617,7.7412,2.0164,1$。虽然 $c_2>6$，整个多项式仍不超过 $U^4$。所有系数与常数见 [price.py](price.py) 的 tests。不同证书独立成立。

沿用[两变量展开](../tail_cv/REVIEW.md)。对任意 $f$ 令

$$
 D_k f=f_{yy}+4v f_{vv}+244 f_v+
 (-z-z^3/6-zv/2+.02kv)f_y+2v(-1-k-z^2/2-v/6)f_v .
$$

取 $f=F_n$，则远离 $U=0$ 时 $f_v>0$。将含 $\phi^2-v$ 的两项

$$
 -\tfrac{f_v}3\|\phi^2-v\|^2-
 \tfrac16\langle\phi^2-v,(f_y+6zf_v-.12f_v K)\phi\rangle
$$

配方。非零模的 K 谱在 $[9,81]$，均值为 $\langle\phi,K\phi\rangle/v$。配方所得逐谱价格是 k 的凸二次函数，其余项仿射。故只须在 $k=9,81$ 两端验证

$$
 48 f_v\{n A_n U^{n-1}-n b_n f-D_k f\}
 -v[f_y+(6z-.12k)f_v]^2\ge0.
$$

当 $v=0$ 或 $U=0$ 用连续性恢复。$F_n-y^{2n}\ge0$ 由系数保证，$U^n-F_n$ 与上述两式用[有理锥检验](../tail_cv/verify.py)同时核验。取四张图 $(y,\delta v)=(\pm3r,9r^2 t),(\pm3rt,9r^2)$，$r\ge0,0\le t\le1$，逐项清分母，将 t 代成 $w/(1+w)$ 并在两个非负轴二分，直到每块全部系数非负。[证书记录](checked.json) 含各多项式块数与最大深度。浮点 [propose.py](propose.py) 仅产生候选，有限网格不计作证明。

## 2　对每个时距给出非负多项式

取 $F_i=U^i$ 对 $0\le i<n$。由 $|\nabla U|^2\le4U$ 和 $\mathcal L U\le32.49-2U$ 可取 $A_i=32.49+4(i-1), b_i=2$。也独立考虑所有阶均用 $U^i$ 的三组方案，$A_i=A+4(i-1), b_i=b$，其中

$$
 (A,b)\in\{(30.41,0),(30.74,1),(32.49,2)\}.
$$

记 $\lambda_i=i b_i,\ \lambda_0=0$。对 (1) 乘积分因子后用 Itô，得

$$
 P_tF_n\le e^{-\lambda_n t} F_n+n A_n
 \int_0^t e^{-\lambda_n(t-s)} P_s F_{n-1}\,ds .
$$

可先在出球时截停，正源项去掉未出球指示，非负左端用 Fatou。迭代后将第一项的 $F_n$ 放到 $U^n$。每个降至 i 阶的积分位于体积 $t^{n-i}/(n-i)!$ 的有序单纯形。归一化后的时间间距 $\omega_i,\ldots,\omega_n$ 和为 1，均值相同。对积分因子用凸性

$$
 e^{-t\sum_{r=i}^n\lambda_r\omega_r}
 \le\sum_{r=i}^n\omega_r e^{-t\lambda_r}.
$$

从而每个确定时距 $t=u/250$、$0\le u\le4$ 都有

$$
 P_t y^{2n}\le\sum_{i=0}^n \binom ni U^i t^{n-i}
 \left(\prod_{r=i+1}^n A_r\right)
 \frac{\sum_{r=i}^n T_8(\lambda_r t)}{n-i+1},
 \qquad T_8(x)=\sum_{l=0}^8\frac{(-x)^l}{l!}.                   \tag{2}
$$

Taylor 余项为非正，故 $T_8$ 上包指数且为正。整个估价保留了负漂移。第一组常数在 $b=0$ 时完全恢复 [collapse/estimate.py](../collapse/estimate.py) 的 Q。

## 3　时间区间与加权调用

给定同一非负权 H，设 $\mathrm{pay}_i\ge E[H U^i]$。先把 (2) 各项乘相应价格并相加，后取时距区间上界。将 $t$ 仿射映到区间 $[0,1]$，对 $d=n+8$ 次幂系数 $p_k$ 形成 Bernstein 控制值

$$
 B_j=\sum_{k=0}^j p_k\binom jk/\binom dk.
$$

因为 Bernstein 基非负且和为一，最大控制值上包整格多项式。每一列的控制值也经有理核验非负。每套证书分别求最大值后再取小，避免将不同时间点或不同证书的各次幂分别取小。该操作适用于确定时距或以确定性核遍历的时距。若时距本身依赖状态，需要另外证明。

调用 `Q(n,pay,lag,u_min=0)` 返回有理数，覆盖 $u_{\min}\le u\le\mathrm{lag}$。输入的 pay 按 U 升幂，从零次到 n 次。允许 $n=0$。公式仅为 $P_t y^{2n}$ 保证这个改进，不能直接把末端改为 $P_t U^n$。

按 [strong_score 反向表](../strong_score/units.json) 的 Dminus2，将区间取 $[3,4]$，与旧 Q 在第 4 格的上端比较如下。这里右列为上端之比，向上舍入。

|反向腿|$n=1$|$n=2$|$n=3$|$n=4$|
|---|---:|---:|---:|---:|
|a|.97479|.94718|.89657|.86057|
|d|.97514|.95036|.89713|.85572|
|c|.97612|.95199|.89864|.85546|

完整 48 格及 $[0,\mathrm{lag}]$ 的值见 [checked.json](checked.json)。仓库根运行 `python -B -X utf8 goal03_dynamic/decay_lag/verify.py`。半群比较本身对任意初态成立，表格沿用既有静态估计的假设和风险。没有新增观测、访问确认集或改变物理积分时间步。
