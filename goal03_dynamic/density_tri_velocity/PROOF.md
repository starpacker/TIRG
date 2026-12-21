# B 相机在相邻真实帧距的条件奇速度

在原物理盒的三维连续主动稳态和原相机噪声下，以实正交坐标计，
\[
 C_h=\left\|E\!\left[\frac{Y_{+h}-Y_{-h}}{2h}\ \middle|\ Y_0\right]\right\|_2^2
 \ \ge\ 0.003205614351991908357421,\qquad h=.004 .
\]
无测量噪声时对应下端为 .003267982874303207090837。这里是固定三帧的条件均方速度，单位和五帧路径 KL 不同。下文的测试多项式用于 Cauchy 不等式，不替换原 B 相机的 KL 读出。

## 1　测试场的归一和噪声

取 \(k_i\) 依次为 \((1,0,0),(1,1,0),(-2,-1,0)\)，保留每个共轭模。设 \(f_i=X_{k_i}\)、\(g_i=X_{k_j}X_{k_l}\)，其中 j,l 为余下两腿，\(\widehat f,\widehat g\) 用同帧实测复模构造。取[完全可见的二次电流 J](../density_tri_visible/DIRECT.md)，其第 \(-k_i\) 行为 \(t_i\widehat g_i\)，其余三行为共轭。其中
\[
 t_i=\frac{\sum_m(q_m-q_i)q_m}{25\sum_m q_m},\quad
 t=(63861/67435,\ 197922/337175,\ -166227/337175),\quad q_i=K_i+2.974 .
\]
它们为上游 marked.json 中各因子的二分之一。实内积对每对共轭模有因子 2。

写 \(P_s\) 为真实主动半群，\(\mu\) 为稳态，
\(W_i(s)=\Re\mu(g_iP_s f_i-f_iP_s g_i)\)。
独立圆复噪声在三条互异腿的乘积中零均值。对过去端使用平移不变性，有
\[
 b_h=E\left[J(Y_0)\cdot\frac{Y_{+h}-Y_{-h}}{2h}\right]
     =\sum_i\frac{t_i}{h}W_i(h),\qquad
 C_h\ge b_h^2/E|J(Y_0)|^2 . \tag{1}
\]
该组合保留三个方向的符号。原[三腿 KL 试探](../density_tri_lag/REPORT.md)中的 \(w_i/I_i(h)\) 不用于式 (1)。

[paired.py](paired.py) 取[静态二矩校正](../density_tri_visible/checked.json)中的 \(\mu|J(OX)|^2\) 上端并加噪声项。若复方差上端为 \(s_i\)，则
\[
 E|J(Y_0)|^2\le\mu|J(OX)|^2+
 2\sum_i t_i^2\{s_j\mu|X_{k_l}|^2+s_l\mu|X_{k_j}|^2+s_js_l\}.
\]
方差沿用[原校准](../density_tri_variance/sensor.py)，一次模幂的正系数组合按[径向稳态校正](../density_tri_variance/PROOF.md)第四节联合给上包。清洁场至多 .004939816662763453492834，独立噪声至多 .000096109210876800248919，合计 .005035925873640253741753。
同一分母和 [\(\mu J\cdot Ov\) 下端](../density_tri_visible/direct.json) 给瞬时物理速度的可见平方 \(\|E[Ov\mid Y_0]\|_2^2\ge .004505693477667973069418\)，此处 v 是真实稳态流速。瞬时式与有限 h 的分子分开定价。

## 2　有符号有限时传播

记 \(\alpha_i=q_i,\ \beta_i=q_j+q_l,\ \lambda=\sum_iq_i=80.922\)，
\[
 K_i(s)=\frac{\exp(-\alpha_i s)-\exp(-\beta_i s)}{\beta_i-\alpha_i},\quad
 F_i=(L+\alpha_i)f_i,\quad G_i=(L+\beta_i)g_i .
\]
此处标时间的 \(K_i(s)\) 表示卷积。省略腿标号时设 \(R_s\) 为比较 OU 半群，\(F^-=(L^*_\mu+\alpha)f,\ G^-=(L^*_\mu+\beta)g\)，
\[
 \widehat A=\frac{10^6}{2K(h)}\int_0^hK(h-s)R_s A\,ds,\qquad
 S=\Re[(2\beta g-G)\widehat F+(F-2\alpha f)\widehat G+
          2\nabla f\cdot\nabla\widehat G-2\nabla g\cdot\nabla\widehat F].
\]
这里帽号在 S 内专指 OU 积分。由[正反端点分解](../density_phase_lag/REPORT.md)和[原三腿推导](../density_tri_lag/REPORT.md)，
\[
 \frac{W_i(h)}{K_i(h)}
 =W_i'(0)+2\,10^{-6}\mu S_i + \frac{B_i}{K_i(h)},\qquad
 W_i'(0)=2\Re\mu\left[g_iF_i-\frac{q_i}{\lambda}\sum_n g_nF_n\right],
\]
\[
 B_i=\int_{u,w\ge0,\ u+w\le h} K_i(h-u-w)
       \Re\mu[G_i^- P_u D\cdot\nabla R_w F_i-F_i^- P_u D\cdot\nabla R_w G_i]\,du\,dw .
\]
D 为相对 OU 漂移，\(P_u\) 作用于后面的整个导数多项式。真实中间传播保持完整。
[audit.py](audit.py) 用 43、44 阶交错界独立夹住 \(K_i(h)\)，验证三个权重格。因 \(\sum_i t_i q_i=0\)，初始导数的未衰减组合 \(\sum_i t_i W_i'(0)\) 必等于 \(\mu J\cdot Ov\)。程序从带微分标记的三角逐槽展开，核对该等式的全部 1520 个轨道系数。

## 3　计算与保护

[finite.py](finite.py) 用有限时试探 \(x\) 对式 (1) 的同刻源作真实稳态校正。为使试探系数落在原整数验证器的绝对限内，内部将整个目标除以 2，即同刻权重是
\(d_i=t_i K_i(h)/(2h)\)，最后乘回 2。计算的微单位对象为
\[
 \sum_i d_i\left(10^6 W_i'(0)+2\mu S_i\right).
\]
因上游取权时有前置负号，传入的是 \(-d_i\) 的上下界。逐项按 \(10^{-15}\) 固定有符号权重，值为
\((403619201328887,249896659934597,-209697675935390)\times10^{-15}\)。
未改变上游函数文件。所有 \(|d_i|<1\)，原有逐项误差、绝对权质量、接触和有理指数卷积上包有效。

[固定试探](trial.npz)保留生成时未除以 2 的 11592 个五阶以内二进制系数，实际验证在除以 2 后补零至 177558 项。代码先验证试探仅有一至五阶，且最大模小于 30000。再沿用[低阶整数球](../density_phase_lowround/PROOF.md)与[六七阶的全轨道回乘](../density_tri_lag/price.py)，所有残差均保留。六、七阶的负一范分别小于 7.113995、5.380344。七阶同刻有 965106 个键，与五升七项在同一 2361188 轨道表内先取有符号和。源项与权重误差分别不超过 .02787245、.00005648 微单位，使用[原三腿接触及卷积误差](../density_tri_force/PROOF.md)。[原量纲回执](price.json)中先沿用旧能量上端。

[tight.py](tight.py) 用[新的梯度能量上端](ENERGY.md) \(28.216558312796938\) 乘各阶负一范平方和再开方，只更新该项，得半尺度微单位价格至多 47.379586。源误差与权重误差一同乘 \(2\,10^{-6}\) 回到实际量纲。最后按 \(\sum_i |t_i|\,|B_i|/h\) 计[真实双积分](../density_tri_reverse/checked.json)，直接使用每腿未加权 integral 的上端，不沿用其他读出权下的 micro 项。

|物理量|数值|
|---|---:|
|同刻合并中心，约|.004120616293067048|
|三腿真实双积分总费上端|.000007936624545008744646|
|全部费用合计上端|.000102751654218622462876|
|\(b_h\) 下端|.004017864638848425287659|
|\(b_h\) 上端|.004223367947285670967029|
|含噪 \(C_h\) 下端|.003205614351991908357421|

[旧能量下的对照](checked.json)为 .003125897827947089690556。[新合账](tight.json)保留完整精度。

## 4　复算与局限

在根目录单线程执行，保留 Python 断言，原生依赖同原 B 三腿定价。

~~~powershell
$env:OPENBLAS_NUM_THREADS='1'
$env:OMP_NUM_THREADS='1'
python -B -X utf8 goal03_dynamic/density_tri_velocity/energy.py
python -B -X utf8 goal03_dynamic/density_tri_velocity/finite.py
python -B -X utf8 goal03_dynamic/density_tri_velocity/audit.py
python -B -X utf8 goal03_dynamic/density_tri_velocity/paired.py
python -B -X utf8 goal03_dynamic/density_tri_velocity/tight.py
~~~

试探仅选取 J 方向，不主张其最优。有限 h 是观察时间间隔，连续真实传播的误差已由双积分上包。这里没有增加物理样本或轨迹，也没有读取确认集。启动及数值时间步误差需另查。本结果只涉及原单盒连续稳态，不能由此判断临界指数、五帧 KL 的相对大小或重开条件。
