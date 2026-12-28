# 原冻结三倍中帧典型区域内，真实隐藏通道的正贡献
**条件证书：原 H=0、r=u=1,g=.02、123模连续主动稳态、真实原帧距 h=.004、原观测噪声和原 D3 中帧硬门。D3 概率≥.9940793232。在 D3 内，保持全域冻结 Q 投影系数 β=ell_h/G，不在门内重新拟合，真实 latent 隐藏通道对 A c 模有号配对的局域贡献严格正。独立保守复核 C_D>2.6505769491e−7。** 这不是完整 D3 总配对 T_D 的正性、D3 内主导性、完整五帧区域 C3 KL 下界或 Gate D。

## 1. 冻结 β 的真实有限 h 区间
沿用 54% 全域主导证书：ell_h=Re E[barQ m_h,c]，G=E|Q|²，β=ell_h/G。本次在原 9×9 exact source-aware forms 中，分别给 a ell+b S0+d+γG 定上界（真实 ell_h≤该前三项），和 −a_U ell−bS0+d−γG 定上界（真实 ell_h≥对应有号 lower）。下侧使用 ell<0 的 K_U、early switch S(s)≥S0−C_der s、tail ≥−cap，旧 |S0_L|<S0_U 支持同常数 d。两个 source-aware margin 分别 γ=.25 时 −4.79115908435e−5、γ=.6 时 −1.60865396498e−4，全部有理存档，无优化器独立回放 PASS。因此
    −.6 < β < −.25.
这是真实全域有限帧距物理投影系数，不是从门内数据拟合，也不是从 A/B KL 比值定义的 scaling p。

## 2. 原 D3 混合矩严格负
D3 为中帧三个复读数各 ≤3×参考 RMS，上游实际外概率≤.0059206768。定义 W_D*=E[1_{D3} W*_obs |X_0]、M_D=Re E[W_D* Q]。原 M 不截幅源和 hard-gate tail 共同定价，而非重复支付两个相同误差球。Detector 条件 Laguerre 的精确角向相位、orbit factor、乘 b 的三项递推与 hidden e 保留；K12 低频联合 M−tail 的 source-aware 证书（原 7959 矩阵逐位相同）上端 −3.8334488414052325e−6。所有 7 列 inverse Gram、grid width 和 directed supports 已独立复算。
高阶实际 Fourier ν 分母定价使用原 E_rank≥9≤9.59347145845，finite N160 全格向上整数和、outside box 保守上包，得 K12 tail 半径 3.2255770045996473e−6；第二套不同 grid 与块频率下端的保守复核 3.2256826718505518e−6。exact noise gate 与原 rounded-up V D3 annulus 支出≤7.765077973181938e−8，原真实 density L² 及联合 Gaussian QW² 的精确界，非重拟合。
计入所有系数取整和使用第二套更宽半径：
    M_D ∈ [−3.4819302365002495e−5, −5.301153898228615e−7].
第一套半径更紧的上端 −5.302210570737663e−7。两套均排零。无新模拟物理数据。

## 3. 从静态混合矩到真实局域有号贡献
使用同一个已经冻结的实际有限 h β<−.25，
    C_D=2 β M_D > 2.6505769491143076e−7.
这是 actual projected current 的局域贡献，不是静态近似实际传播。全域 C> .54 T_U 已证明。这里仍有区别：门内 T_D=2Re E[W_D* m_h,c] 和 S_D=2C_D−T_D, 若 T_D>0 和 S_D>0 则且仅则 C_D>|T_D−C_D|。目前只证 C_D>0，T_D 和 S_D 仍未定号，不得把全域主导直接搬进 D3。接下来对真实 detector 门的 signed static/curvature 源及固定帧距传播余项联合定价。Gate D 保持未过，跨临界尺度依然需要独立 physical p_R/J_R matching、完整 movie 后验残差和真正 UV 费用。
