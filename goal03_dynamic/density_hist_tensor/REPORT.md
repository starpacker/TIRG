# 给定整段历史的二阶分数试探

原 A 三个有向波矢的 x 坐标全奇。所以对任意可见 k，二次力中 \(i+j=k\) 的两个隐藏腿恰有一条 x 奇。沿隐藏奇坐标平移、系数只取隐藏偶坐标，路径分数的方向导数不再需要权重的导数。这给出一个适用于原过程及正向截帽的扣减恒等式。目前量级筛查未改善已采用的[条件协方差扣减](../density_hist_static/PROOF.md)。本目录数值均为浮点诊断。

## 分部

用实六维表示。对正反任一多项式输入 A，令 \(x=|A|^2\)，\(A_k\) 为半径 \(k\ge8\) 的球投影，反向亦可用原始未裁剪的 A。记 H 为含该时刻的完整可见历史。在[路径分部](../density_hist_static/PROOF.md)的实向量平移中，按每个输出 i 选方向 \(h_i\)，只移动 x 奇的隐藏坐标。对沿平移的导数记 \(\mathcal D_i\)，其分数为 \(Z_i\)，即
\(E \mathcal D_i F=E[F Z_i]\)。具体权重对输出 p、隐藏奇方向 l，用二次无序系数 \(a_{pl}\) 乘 \(y_{p-l}/q_l\)，要求 \(p-l\) 为非零隐藏模。复符号与原分部相同。权重只依赖 x 偶模，所以所有 \(\mathcal D_i h_j=0\)，二次分部时 \(\mathcal D_i,\mathcal D_j\) 可交换。令 \(G_{ai}=\mathcal D_i A_a\)。

取 \(B=A\theta(x)\)，其中 \(r\theta(r^2)=\min(r,(8-r)_+)\)。径向映射一范 Lipschitz，且 \(0\le x(1-\theta)\le32x^2/(27\cdot64)\)。令
\[
 N_{ai}=B_a Z_i-\mathcal D_i B_a,\qquad
 P=\tfrac12(N+N^\top)-\tfrac12\operatorname{tr}(N) I_6 .
\]
分部作用于 B 与任意有界可见路径函数的乘积，即得 \(E[N\mid H]=E[P\mid H]=0\)。阈值处可取 Lipschitz 平滑逼近，椭圆稳态在非恒定多项式水平面上无质量。因 B 在 \(|A|\ge8\) 消失，测试 \(A_k A_k^\top\) 时分部后的导数只需在投影等于 A 处计算。对称部分贡献 \(E[\theta(x)(x\operatorname{tr}G+A^\top G A)]\)，迹部分恰抵消后项。因此
\[
 E[A_k A_k^\top:P]=\mu[x\theta(x)\operatorname{tr}G].
\]
由条件正交，该量的平方除以 \(E\|P\|^2\) 可以从 \(E|A_k|^4\) 中扣除以估计 \(E\|E[A_k A_k^\top\mid H]\|^2\)。把条件二矩换成条件协方差还可扣 \( (E|E[A_k\mid H]|^2)^2\)。这个合计不能与原含正交补的扣减重复叠加。

令 \(J_{ij}=\mathcal D_i Z_j,\ C_{ai}=\mathcal D_i B_a\)。先对 N 的第一因子分部，再对出现的另一分数分部，混合二阶导数对消，得到
\[
 E[N_{ai}N_{bj}]=E[C_{aj} C_{bi}+ B_aB_b J_{ij}].
\]
又 \(E\|P\|^2=\tfrac12 E(\|N\|^2+\operatorname{tr}(N^2)+(\operatorname{tr}N)^2)\)，故分母为
\[
 \tfrac12 E[\|C\|^2+(\operatorname{tr} C)^2+\operatorname{tr}(C^2)
                +|B|^2\operatorname{tr}J+2 B^\top J B].
\]
这里仍需控制随机 Hessian 和非线性路径漂移项。

## 成本筛查

[pilot.py](pilot.py) 的奇向分数给 A 正反 \(\gamma\operatorname{tr}G\) 约 .064635、.221687。反向一阶均匀模项为 \(.1480331 Y_0\)，仅这一项的高斯标准差约 .08584。[probe.py](probe.py) 分母用 \(4\mu\|G\|^2\) 和正路径项及 Hessian 随机项分别付，粗估 .436、2.295。分子暂时用 \(\mu x=\gamma x\)，且免去截帽与剩余协方差时甚至只有 .02730、.14013 的主项。

[mix.py](mix.py) 令 \(R=\operatorname{tr}G-\gamma\operatorname{tr}G\)。用已有 Gram 约束估计 \(\gamma[(x-\gamma x)^2 R^2]\)，再按 \(\sigma\) 收取中心协方差修正。双侧 x 顶点沿用整数二、三、长边表，R 顶点用 Schmidt 动量块的迹。R 最高三次，与 x 连三边时 R 只支持总动量零，x 的三槽自积可取全偶块作上包。忽略 \(\mu x-\gamma x\) 项和截帽、忽略低阶整数的微小半径时，正反分子试算降至 .006254、.070535，扣量约 .000090、.00217。目标至少约 .00077、.00741 才能超过已付的正交补。该比较只对本次粗估有意义，不能排除更好的测试或定价。没有将其用于主账本。

~~~powershell
$env:OPENBLAS_NUM_THREADS='1'
python -B -X utf8 goal03_dynamic/density_hist_tensor/pilot.py
python -B -X utf8 goal03_dynamic/density_hist_tensor/probe.py
python -B -X utf8 goal03_dynamic/density_hist_tensor/mix.py
~~~
