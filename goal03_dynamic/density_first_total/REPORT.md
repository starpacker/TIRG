# 原三维连续稳态 A 的首次全支路合账

原相机有向四点读数在三维有限盒的首次全支路浮点筛查中朝正方向偏离零，留给未认证数值误差的空间约 **2.375 微单位**。正负号仍未证明。状态为 **INCONCLUSIVE**。

## 物理量和共同约束

取 [原 60 词和曝光权](../../goal03_sigma/PROPAGATION.md)，动量 \(a=(1,0,0), c=(1,2,0), d=(-1,-1,0)\)，末两腿都为 d，原帧距 \(h=.004\)。该读数用同一组非共轭模在不同读数顺序间的差，时间反演后变号。它允许在真实平稳律下非零。零滞后曲率中的[三模平均](../density_triad/REPORT.md)为 \(-.72\,\mu\Re(X_cX_dX_{a+d})\)。有限时差必须再加上静态修正和真实历史。

沿用[同刻全阶分解](../density_exact_end/REPORT.md)、[首反向标记](../density_insert/REPORT.md)及[有符号投影](../density_mark_project/REPORT.md)。一至四阶 OU 投影和第五阶无接触主部进同刻源，余下的 OU 投影留在相机标记。第四次作用 \(D\) 以前，读数槽集合 A 含被标记槽，末读数尚未到，故只可能有一、二、三条早槽。m 是在该作用**之前**已经乘入其后至第三次漂移之间读数的 Wick 阶。初始四腿，已经过三次净升阶至多二的作用，故 \(1\le m\le10-|A|\)，零阶求导为零。真实半群从该处完整保留。下表列出参与 [budget.py](budget.py) 的互不重叠输入。

|源|处理范围|原三壳范单独诊断|
|---|---|---:|
|[同刻与 OU](../density_mark_project/cost.json)|OU 剩余部分及同刻负范六至十阶|整项参与|
|[单早槽](../density_lag_onepair/METHOD.md)|m=1–6 含所有内积，m=7–9 含全部升降支|10.051884|
|[双早槽](../density_lag_two_end/REPORT.md)|m=1–8，33 个形状|7.698490|
|[三早槽](../density_move_p/PROOF.md)|m=1–7，[显式回流](../density_lag_three_high/response.json)与[高支占数](../density_lag_three_end/REPORT.md)均含|10.975772|

同刻与低阶标记已合并，不能再把 [31.359575,46.137738] 加进来。三列单项诊断也不能另外加回。令 \(\Phi_i\) 是标记 i 的**全部剩余**条件未来。分项的 \((A_i,T_i,G_i)\) 分别控制 \(\|\Phi_i\|_2,\|\Phi_i\|_4,\|g_i\Phi_i\|_2\)，均相对比较高斯 \(\gamma\)，故逐方向分别用三角。显式余速中心 g 的范 \(g_{2i}\) 只取一次。实方向重数 \(n_i=(6,24,12)\) 按 a,c,d 顺序，\(\xi_i=4K_i/(K_i+2.974)^2\)。由同一标记方向的线性性和立方对称，主项不超过
\[
 \sqrt{q N_{\rm cam}},\qquad q=\sum_i A_i^2/(n_i\xi_i).
\]
这是先合并同一方向的测试再用 Cauchy。没有假设不同分支独立。两项[余速](../density_current_delta/PROOF.md)分别为
\[
 \frac{\tau}2 \sqrt{\sum_i(A_i^2+\sigma T_i^2)/n_i},
 \qquad\frac12\sum_i(g_{2i}A_i+\sigma G_i).
\]
\(\sigma\le .425191723,\ \tau\le .078722548\)。[高频平稳方程](../density_joint_current/PROOF.md)将 \(N_{\rm cam}\) 单独上端从 1.683806 降到 1.457537。主项和六至十阶同刻负范按新中心**联合**取价。

## 数值与证据边界

[合账](pilot.json) 给出 \(q=300.2669900\)。常数 \(38.7486567361-.0072971727=38.7413595634\)，合并主项 24.4554698084，余速 8.9916943087、2.9184716625，低阶 .0006902007。由此得到
\[
  10^6 E_\mu O_\Sigma/h^2\quad\text{诊断端点}\quad
  [2.37503358,\ 75.10768555] .
\]
读数本身的诊断下端约 \(3.80\,10^{-11}\)。这不是置信区间或数学外包。高精度小账只避免额外的合账损失，上游多项式仍有浮点和时间积分误差。未使用[单标记另一条频率估价](../density_mark_outer/REPORT.md)，也未把[三早槽方法的下限](../density_lag_three_pair/REPORT.md)当作物理约束。

- 抽样上没有新增观测或风险事件。计算针对原有限维生成元，不能替代冻结开发数据的各项误差。
- 截断上没有丢弃第四次力后的真实动力学。OU 时间核插值、谱插值、奇异值压缩、格内积分和浮点舍入需要联合外包。尤其正范的十点 Gauss 加权和不保证是其积分上端。
- 初态仅为真实连续稳态，未控制实际准备的偏差。
- 时间步使用连续生成元及有限帧距。未更新冻结离散微步误差。

这份诊断没有收紧任何已验收的 A/B 路径 KL 区间。即便日后证明符号，仍需转换为有效信息下界、匹配上界及跨尺度联合不确定度。近四维的一圈差异 \(2\theta_B-\theta_A=\epsilon/6+O(\epsilon^2)\) 仍是预测。未解封确认集，未重开，Gate D 未通过。

## 复算

在仓库根运行。各支路完整重算方法见所链接报告。校验表链接到上一批上游表。

~~~powershell
python -B -X utf8 goal03_dynamic/density_joint_current/joint_price.py
python -B -X utf8 goal03_dynamic/density_lag_onepair/verify.py --algebra
python -B -X utf8 goal03_dynamic/density_lag_two_end/verify.py --algebra
python -B -X utf8 goal03_dynamic/density_lag_three_end/verify.py --algebra
python -B -X utf8 goal03_dynamic/density_move_p/verify.py
python -B -X utf8 goal03_dynamic/density_first_total/budget.py --check
~~~
