# 两边真实 R3 证明再次合账：73.81% 全域、D5 主导、D3 projected 正下端提升
2026-12-28 12:50 UTC。独立合作方报告 TIRG_Phase03_mixing 于12:18 UTC交付，原零场连续稳态 r=u=1,H=0,g=.02、123模、原 h=.004/5 frames/噪声。与本分支的同一物理模型。不得混入独立校准盒或 MH 启动。
- 协作 ZIP SHA256 8c95ac97815e76db9f2c3d3e12f0aa8bbe50deb32797a0804c8f831931604bab，报告 SHA6b31ca6729f8ca5a2e24349589677fe2377b24958fb17966622f3e0a6218e0c1，直接用户授权文件。根代理核对全清单；在新目录实际运行 verify.py 的十项快检及 --wick（11597列、2,527,154高阶计算表/2,538,747 orbit masses），均成功。协作中的本分支 50e13b2 的 grid/form 源本分支已两套精确核验。上游双方共享的旧概率/数值事件仍继承，未作为独立重复统计。另一个历史 ref 94ecc4c3... 在当前 GitHub 读取仍返回422，不能声称从此端独立确认该远程 ref；旧保留工件和原 ca938c0 证书仍分开记载。
## 原真实有限时距更紧的同一 Hodge decomposition
|量|本分支独立已证|本轮联合（协作快检+Wick复算）|
|---|---|---|
|full C_h/T_h|>54%|≥.738112115958|
|C_h (μ units)|>8.16554|[11.16126785755,18.48743541218]|
|(T_h−C_h)/C_h|绝对值<1|[−.503841494,.354807730]|
|全域静态×动态断开三点乘积 D_h/T_h|未单独付价|≥.881618590498|
|中帧 D5|已有正 T_D5，未证投影主导|C_D5/T_D5≥.5065881373，T_D5>0|
|中帧 D3|C_D>2.6505769491e−7|更紧下端见下一节，仍不能确认 T_D/S_D|
完整五帧 I_A/I_B 的条件区间不变；这些有号配对不是 KL 的份额。88.16% 的三点乘积与 73.81% 的 Q 投影是嵌套物理分解，不能相加。D5 不是五帧同时限幅 C5。

协作方独立用两种原实测定价的三角方向均值消元，得到 actual −ell_h∈[.001555514793814301,.001734116607662904]；精确五阶 steady Poisson 给 G∈[.00397718421659478550,.00400236749488523570]。再和本分支的 joint signed inverse 共同付价 M∈[−.00002120040140372330,−.00001435907130308229]。原同模型同 detector、h、Q、W 逐项比对无变化。
因此真实全域 frozen β=ell_h/G 的绝对值区间
    |β|∈[.3886486675204482,.4360161645083749],
比本分支独立 [>.25,<.6] 更紧。在原 D3 gate M_D∈[−3.4819302365002495e−5,−5.301153898228615e−7]（本分支 hard D3 独立保守高阶+annulus证书）仍用同一个 frozen β，不 refit。得
    C_D3>4.1205727977e−7, C_D3<3.0363557337e−5.
无新增轨迹或新统计独立性假设。T_D3、S_D3=2C_D3−T_D3 尚未证，不能将 D5 主导搬进 D3。

## 对真正跨尺度指数的下一道要求
协作方独立 p² 后验范围[8.6962963e−5,.012138029]、K_*²/(1+B_*)∈[.0018330819,8778.040158]，较原单盒 [0.000467557,261218] 大幅收紧；但仍不可由单盒区间推出 ξ^{o(1)}。它由独立 physical normalization、最强方向的实际完整电影后验与 residual/tail 决定。
本分支 complementary actual ordinary response SPD（R3）及 physical field/mass compensated Schur 证明不从信息比例倒推 p；R4/R5 旧静态数据真实响应 diagnostic 仍需 stationary/cross-field fee。协作方分箱 theorem 与本分支 actual angular translation quotient + harmonic tail（独立 Gaussian detector 下 typical core 内超 log ξ angular winding 尾可忽略）共同界定剩余方向。A m=0 中性时间相位/功率及较高 winding仍须证明实际低/高谱耦合有界或次幂，不能凭选择规则排除。
本分支下一步针对 D3 total signed tail、真实 h 传播，另线 physical ξ matching/critical scalar mixing/nonzero RG amplitude。严格 Gate D NOT PASS，至少五个 ξ、独立 z/θ、UV 排除、检测代价与耗散奇异项均未满足。用户授权的独立校准 pilot 全512已完成，不能与原 zero-field 合并，也不自动追加。
