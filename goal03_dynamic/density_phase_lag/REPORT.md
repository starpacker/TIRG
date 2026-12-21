# 单腿电流在真实相机帧距内保住正号

**在三维单盒连续主动稳态，A 相机相邻两帧反序差的均值介于 \(9.11706795\,10^{-9}\) 和 \(8.68661264\,10^{-8}\)。** 这是固定驱动 .02、原噪声和实际帧距 h=.004 下的条件区间。关键是将正反传播在同一生成元轨道上合并，避免把各自的大幅度当作方向差的误差。原冻结设计不变。本页不单独推断方向 KL 或临界标度。

## 1　导数和整个曝光一起定价

沿用 [c 模相位源](../density_phase_current/REPORT.md) 的记号。\(f=X_c,g=X_a X_d^2,\alpha=q_c,\beta=q_a+2q_d\)，三个波矢依次为 \(c=(1,2,0),a=(1,0,0),d=(-1,-1,0)\)。写
\[
 H(t)=\Re\mu(gP_t f-fP_tg),\quad
 F=(L+\alpha)f,\ G=(L+\beta)g,\quad
 K(t)=(e^{-\alpha t}-e^{-\beta t})/(\beta-\alpha).
\]
\(P_t\) 为真实主动半群，\(R_t\) 为比较 OU。用[正反端点分解](../density_phase_time/PROOF.md)并对 \(P_s\) 作一次 Duhamel。取
\(\widehat A=\frac{10^6}{2K(h)}\int_0^hK(h-s)R_s A\,ds\)，
\(A_w=D\cdot\nabla R_w F,\ B_w=D\cdot\nabla R_w G\)。则
\[
 \frac{10^6H(h)}{2K(h)}
 =\mu(P+S)+\frac{10^6}{2K(h)}
 \int_{u,w\ge0,\ u+w\le h} K(h-u-w)
 \Re\mu(G^-P_u A_w-F^-P_u B_w)\,du\,dw .
\]
P 是已扣稳态零项的 c 电流微单位源。逆端点带减号上标。对同刻 OU 项，真实稳态给 \(\mu[gLZ]=-\mu[ZLg+2\nabla g\cdot\nabla Z]\)。因此
\[
 S=\Re\left[(2\beta g-G)\widehat F+(F-2\alpha f)\widehat G+
 2\nabla f\cdot\nabla\widehat G-2\nabla g\cdot\nabla\widehat F\right].
\]
没有把逆半群换成 OU。上式将显式的两段高阶历史合并到最多八阶的同刻源，未展开的双积分内完整保留 \(P_u\)。

## 2　合并系数和全阶证书

F、G 分别有 884 和 2238 个 Wick 词。按频率 \(\lambda\)，记加帽算子的本征值为 \(\rho_\lambda\)。当一条 F 词与一条 G 词相遇，先取 \(\rho_{\lambda_G}-\rho_{\lambda_F}\)，再乘两项系数并作全部跨词收缩。端点 g 和一条 F 词相遇时，每种配对的因子是 \(2\rho_{\lambda_F}\) 乘 g 未配对腿的频率和。导数项恰好去掉每条已配腿的频率。端点 f 对 G 的符号相反。配对 \((i,-i)\) 给 \(1/q_i\)。这两处抵消均在取模前进行。

[程序](static_lag.py)用有理时间卷积和 [128 位整数](shift.c)生成 2337446 个贡献，合并到 936078 个非零轨道。其中 61688 个在六阶以内，七阶 61228 个，八阶 813162 个。[独立核验](../density_phase_lag_audit/PROOF.md)从原始顶点、指数差商和另一种配对顺序逐项复现全部有符号系数。按该处误差证明，每个输出项保留 \(5\,10^{-12}\) 的系数绝对误差，截为零的项也已检查。轨道二范小于 3，密度二范小于 2，故源的真实均值误差至多 .00007012338。时间积分用有界 Taylor 余项，未用无误差保护的采样点近似。

对 **P+S 整体**重求[六阶试探](trial.npz)并验证 \(\mu Lx=0\) 的应用。[低阶](low.py)采用相同的整数球，七、八阶在[原射入流](../density_phase_current/trace.c)写出前由 [add_source](transfer7.c) 加入本次 S 的轨道系数除以轨道大小，且逐项核对键的顺序和最终余数。[两份](rank7.json)[诊断](rank8.json)的 norm 在写出前计数，仅包含 \(Lx\) 的升阶部分。实际定价使用写出后重新汇总的 \(\|H_{\rm OU}^{-1/2}\Pi_{7:8}(S+Lx)\|_\gamma\)，不把诊断数直接相加。

沿用[误差证明](../density_phase_current/ROUNDING.md)。本次 \(\max |x|<19000\)，额外 S 的原始轨道系数小于 3200，每行至多一次 128 位整数转浮点、除二次幂、除轨道数和相加。取原负范舍入上端的两倍，因 \(56\cdot4\cdot6\cdot19000+3200<2\cdot56\cdot4\cdot6\cdot16000\)，已有 \(512u\) 相对绝对树预算仍足够。规范化格点负范 2.800939 以内，小于 3，故原 \(2/G_{\rm grid}\) 矩阵行误差仍适用。低频负项和联合逆均沿用原方向，未将 P 的旧区间加在一次新修正上。

|项，单位 \(10^6/(2K(h))\)|下侧|上侧|
|---|---:|---:|
|六阶常数|7.464457842036|7.464457842038|
|7959 约束及余项|−4.543332|+4.324011|
|源和算术合计|−.030690|+.030690|
|联合同刻量|2.890436|11.819159|
|真实分时余项|−1.493230|+1.493230|
|合计|1.397206|13.312388|

## 3　传播余项

[前向计算](../density_phase_force/PROOF.md)在 w 的八个闭区间内对真实漂移作用后的全部 Wick 核作带号收缩，取得 \(A_w,B_w\) 在真实稳态的二范、\(A_w\) 的四范。初版二次力分母换算的偏差经独立检查发现，已修复并重建，使用的正式表首格上端为 3.119522、2.599084、19.731923。按平稳 Markov 收缩对 \(P_u\) 有同一上端。[逆端点](../density_phase_reverse/PROOF.md)用已知显式中心和余速的联合平方球，避免要求未控制的速度高矩。跨时混合矩先截在初始时刻可见的权函数，再以高斯径向尾和真实密度界付超额部分。原始双积分绝对上端 \(9.743635840720\,10^{-9}\)。对 K 的上下界和舍入后的余项上端取保守方向，见[合账](checked.json)。H 的正下端只对该静态加双积分的总和成立。

## 4　复算

~~~powershell
python -B -X utf8 goal03_dynamic/density_phase_lag/verify.py
$w = Join-Path $env:TEMP ("tirg-lag-" + [guid]::NewGuid())
python -B -X utf8 goal03_dynamic/density_phase_lag/verify.py --full $w
python -B -X utf8 goal03_dynamic/density_phase_lag_audit/check.py $w
~~~

完整模式可加 --band 指向已有 144 带。依赖及浮点环境见[上游](../density_phase_current/REPORT.md)。完整模式重建原始高阶流，另由独立实现重查所有频率格、投影列和精确矩阵积。前向与逆向矩的详细复算命令见两节链接。没有新增物理样本、初态或时间步收敛证据。
