# 把均匀模单独保留的比较律二矩

**真实三维连续稳态的比较律 \(\nu_3\) 在高斯底律上的归一化密度二矩不超过 1.156699。** 将均匀模条件化后，其余 122 个实坐标的曲率可以同时控制二倍势。此处 \(w\) 是解析比较权。未求出 \(d\mu/d\nu_3\) 的二矩，真实 \(\mu\) 到 \(\nu_3\) 仍由[原条件熵](../density_stationary_lsi/PROOF.md)支出。

取该文第 6 节的全部约定，包括 \(\varphi=\varphi_{3.5}\)。设
\[
 H=\Psi+R_3-E_\gamma\Psi,\quad w=e^{H-\varphi},\quad
 \frac{d\nu_3}{d\gamma}=\frac{w}{E_\gamma w}.
\]
写 \(V=\sum_i1/q_i\)，\(q_i=K_i+m,\ m=2.974,\ b=.824,\ \alpha=\sum_i(.02K_i-J_i)/q_i\)。\(R_3\) 是 Wick 一至三阶，无常数。主动三次核在 \(\gamma\) 下的均值与中心平移的二次项抵消，故
\[
 C=E_\gamma\Psi=\frac{(m-1)V-b^2}{2}
  -\frac{b^4+6b^2 V+3V^2}{24}+\alpha b.
\]
[回执](checked.json) 给 \(C\in[2.782836379948092186776,2.782836379948092186777]\)，以及
\[
 .999999999999999975373\le E_\gamma w\le1.028258800444136230504,\qquad
 E_\gamma w^2\le1.156698114260690017029 .
\]
分母下端由 Jensen \(E_\gamma w\ge1-E_\gamma\varphi\)。对 \(s^2=X_0^2/40+\|X_\perp\|^2,\ R=3.5,\ L=10.25\)，有 \(\varphi(s)\le Ls^3 1_{s>R}/2\)。用 \(t=5.75\) 和原 \(M(t)=E_\gamma e^{ts^2}\) 得 \(E_\gamma\varphi\le LR^3 M(t)e^{-tR^2}/2\)。

## 1　比较律的条件曲率与适应漂移

令 \(X_0=x\)，非零模为 \(Z\)。计算 \(\beta=1,2\) 时的 \(E_\gamma w^\beta\)。非零模的底律可换成独立高斯精度 \(r_i=q_i+a\)，任何固定 \(a\in\{-1,0,1,2,4,8\}\) 均适用。对数行列式修正为 \(\Delta=\tfrac12\sum_{i\ne0}\log(q_i/r_i)\)，白化后 \(Z_i=\omega_i/\sqrt{r_i}\)，需要积分的标量为
\[
 F(\omega)=\beta [H(x,Z)-\varphi(s)]+a\|Z\|^2/2.
\]
由原曲率 \(L_i=.996+.610K_i\)，
\[
 F''\le I-\operatorname{diag}(\lambda_i),\qquad
 \lambda_i=\frac{\beta L_i-(\beta-1)q_i}{r_i}.
\]
核验所有 \(0<\lambda_i<1\)。二倍势在零模上没有这一性质，不能直接对全 123 维用同一个证明。

沿用[适应漂移](../density_stationary_weight/adapted.py)。下面给出所需变分上界的独立推导。标准布朗路径按终值密度 \(e^{F}/E e^F\) 倾斜。由以上严格正的曲率差和多项式增长，终值有高斯尾且熵有限。条件密度鞅是终值密度热流的时反代入，Girsanov 分解使得倾斜路径为 \(W+\int u\,dt\)，其中 W 在倾斜律下为布朗运动。对该密度鞅作 Itô 分部得相对熵 \(E\int|u|^2dt/2\)。可先停止在密度和能量有界处，条件熵受可积终端熵控制，取极限。以下只在这一倾斜概率空间上取期望。

令 \(A u=\int_0^1u_s ds,\ A^*h(t)=E[h\mid\mathcal F_t]\)，\(G_i=\partial_iF(W_1)\)，用曲率不等式沿 \(W_1\) 至 \(W_1+Au\) 的线段，再扣去熵。各坐标作平方配方得到
\[
 \log E_{\rm Gauss} e^F\le E_{\rm Gauss}F+
 \frac12\sum_i\langle G_i,B[I-(1-\lambda_i)B]^{-1}G_i\rangle ,
 \quad B=AA^* .
\]
这是因 \(I-(1-\lambda_i)A^* A\ge\lambda_i I\)。对适应 Itô 积分，B 将时刻 t 的增量乘 \(1-t\)，常数乘一。终值高斯第 j 阶 Hermite 投影的鞅条件期望在 t 的二矩为终值的 \(t^j\) 倍，由分离独立高斯增量的 Wick 生成函数即得。不同阶在每个 t 正交，故上式二次型对第 \(j>0\) 阶二矩的系数为
\[
 c_j(\lambda)= j\int_0^1\frac{(1-t)t^{j-1}}{\lambda+(1-\lambda)t}\,dt .
\]
常数阶系数为 \(1/\lambda\)。任何额外梯度项均可用全算子范 \(1/\lambda\)。这些条件高斯积分没有生成任何路径。

## 2　条件 Wick 计算

以下求和仅遍历非零腿，\(v=\sum 1/r_i,\ y=x-b\)，\(p(W)\) 是 [Hodge 低阶系数](../density_stationary_lsi/bins.json)。设
\[
 \begin{aligned}
 T_i(x)&=\tfrac12p(i,-i)+y\,p(0,i,-i),\\
 D(x)&=\tfrac12(my^2-x^2)-x^4/24+\alpha x-C+
 p(0)y+\tfrac12p(0,0)(y^2-1/m)+\tfrac13p(0,0,0)(y^3-3y/m).
 \end{aligned}
\]
则 \(H(x,0)=D(x)-\sum T_i(x)/q_i\)。未扣稳定项的条件均值为
\[
 d(x)=E_r[H(x,Z)+a\|Z\|^2/(2\beta)]
 =D(x)-vx^2/4-v^2/8+
 \sum_i\left[
 \frac{(m-1)/2+yJ_i+a/(2\beta)}{r_i}
 +T_i(x)(1/r_i-1/q_i)\right].
\]

对被求均值的多项式先按原物理坐标求导，i 坐标的一、二、三阶高斯能量分别为
\[
 \begin{aligned}
 d_{i,1}&=[m-1+2yJ_i+2T_i(x)-(x^2+v)/2+a/\beta]^2/r_i,\\
 d_{i,2}&=2\sum_{k+l=i}[g_{-i,k,l}+p(-i,k,l)-x/2]^2/(r_k r_l),\\
 d_{i,3}&=\tfrac16\sum_{k+l+n=i}(r_k r_l r_n)^{-1}.
 \end{aligned}
\]
无常数阶，因为输出动量非零。白化再乘 \(1/r_i\) 得相应平方贡献。复 Fourier 基与实正交坐标酉等价，正负两腿均计。置
\[
 E(x)=\sum_{i,j} c_j(\lambda_i)d_{i,j}(x)/r_i.
\]
稳定项只在梯度二次型中另付。对 \(|x|\le7\) 取 \(T=\min(5.75,(\min r_i-.5)/2)\)，由 \(s^4 e^{-Ts^2}\) 在尾区递减，其费用不超过
\[
 S_a=\frac{L^2R^4}{\min_i(r_i\lambda_i)}
 e^{-T(R^2-49/40)}\prod_i(1-2T/r_i)^{-1/2}.
\]
这里 \(L=10.25\)，\(R=3.5\)。在变分式中上界 \(E F\le\beta d(x)\)，二次型按 Young 分开，取 \(\epsilon=10^{-5}\)。包含零模高斯指数、尚缺 \(\sqrt{m/(2\pi)}\) 的对数积分上端是四次多项式
\[
 P_a(x)=\Delta+\beta d(x)-m y^2/2
   +\frac{\beta^2}2[(1+\epsilon)E(x)+(1+1/\epsilon)S_a] .
\]

## 3　外向积分与审查

在 \([-7,7]\) 上，四次多项式可以在 \(0,\pm1,\pm2\) 处由有理线性组合重建。另核验 \(\pm7,1/3\)。以 \(M_a=\sum_{j=2}^4 j(j-1)7^{j-2}|[x^j]P_a|\) 上包二阶导数绝对值。步宽 \(h=1/125\) 的单格上，\(P_a\) 不超过两端弦加 \(M_a h^2/8\)，再用指数的凸性。逐格可以在六个有效积分上端间取小。未换精度时的整段结果另列为 no_tilt。

两侧尾部用 \(a=0\)。由于 \(Z=0\) 时非零模梯度全零，由第 1 节曲率直接配方积分，上包对数为
\[
 \beta H(x,0)-my^2/2-\tfrac12\sum_i\log\lambda_i.
\]
写 \(x=\pm(7+u),u\ge0\)，两种符号分别核验一次至四次系数均负。仅保留常数和线性项积分即足够。二阶总尾不超过 \(5.25\times10^{-32}\)。

[audit.py](audit.py) 在 \(a=0\) 用独立的完整 123 维 Wick 平方公式检查零均值和九个非零模轨道上的条件能量和，含所有含零腿的收缩。全部 324 个时钟因子用正项级数重算，上界尾由首个余项除以 \(\lambda_i\)。[estimate.py](estimate.py) 用 Python 分数与 mpmath 区间，默认只读回放。没有新增随机事件。原曲率、比较中心和低阶系数的前提同[上游](../density_stationary_lsi/PROOF.md)。

    python -B -X utf8 goal03_dynamic/density_steady_chi/estimate.py
    python -B -X utf8 goal03_dynamic/density_steady_chi/audit.py
