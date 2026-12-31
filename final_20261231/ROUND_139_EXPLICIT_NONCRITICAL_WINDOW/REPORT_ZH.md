# R139 — 独立复核协作新增显式固定非临界窗，给最终裁决精确数值边界

18:54 检查独立协作分支最新 [7e25e493287d20f15c5227a8a7d91768010af3e1](https://github.com/starpacker/TIRG/commit/7e25e493287d20f15c5227a8a7d91768010af3e1)。新结果把 R131–138 未显式指定宽度的小负质量窗定位为一个严格可保证的非零区间：
    0≤β=−τ≤1/1800, R≥10⁶ ⇒ C_LS(R,β)<1800.
此处 R 为原物理尖球盒参数，并非工程轨迹计数或实际模拟到 R=10⁶；是统一解析界的充分盒长。没有将独立协作分支合并，而是独立读取证明、复核关键代数并重放全部 5 个关键算术核验。无新增物理积分与确认集。

## 1. 证明链的新定量部分

来源：
- [EXPLICIT_ZH.md](https://github.com/starpacker/TIRG/blob/7e25e493287d20f15c5227a8a7d91768010af3e1/final_20261231/ANALYTIC_ASSIST/moving_static/EXPLICIT_ZH.md) 先给 β≤1/6000。
- [FEEDBACK_ZH.md](https://github.com/starpacker/TIRG/blob/7e25e493287d20f15c5227a8a7d91768010af3e1/final_20261231/ANALYTIC_ASSIST/moving/FEEDBACK_ZH.md) 用真实参考路径按距离反馈改进至 β≤1/1800，保留原模型、真 entropy-tilted 路径、热噪声选择。
- [VOLUME_ZH.md](https://github.com/starpacker/TIRG/blob/7e25e493287d20f15c5227a8a7d91768010af3e1/final_20261231/ANALYTIC_ASSIST/moving_static/VOLUME_ZH.md) 给有限真实格点的统一充分条件 R≥10⁶，不再依赖未量化 Riemann 极限。

独立审查参考路径成本：原 Y drift b+2v，参考 Z drift b+4p Mδ。令 W=Mδ、R_s=V E||δ||_M²、p=1/(C r(t/C))、t=T−s。Itô 代价加 (pR_s)' 后，反馈给出的平方成本 +4p²EW² 与距离损失 −8p²EW² 确为净 −4p²EW²；剩余 (2βp−p')R_s 在 βC≤1 时 ≤(r'+2r)p²EW²。四次耗散项 −2κ_w p EW⁴ 归一化为 −d² z⁴ y，d²=2κ_w C² r³/l，z=pW/v,y=lCv²。对 y≥0 精确求 sup[-d²z⁴y−1/(1+y)]=−1+(1−d z²)_+²；不是把小幅速度截断当等式。弦段上包后配方得到 B(a0,d) 的明确公式，非增阶梯与累计 J_t/H 上包方向一致。终点 pR_s→0、两条路径强制重合给反馈成本。其余选点及有号热噪声窗口沿用显式证明；不存在将选择标记条件下的新 Brownian 错用作原未倾斜噪声的操作。

## 2. 独立复算

在干净目录从最新协作 commit 精确读取下列五个脚本，分别运行（无模拟/新数据）。结果均 PASS：
1. moving/check_uniform.py：渐近熵标记尺度；
2. moving_static/check_ir.py：Hessian 四迹代数及尖球交换符号；
3. moving_static/check_explicit.py：保留预算 >.479329，热重叠上界 <.818867 与下界 .836 矛盾，β≤1/6000；
4. moving/check_feedback.py：保留预算 >.7742684，热重叠上界 <.818634 与 .836 矛盾，β≤1/1800；
5. moving_static/check_volume.py：所有格点误差含极低 k 差商均通过，R≥10⁶。
replay.txt 留存独立执行 stdout 与精确文件 SHA-256。数值脚本是证明常数检查，不替代逐引理数学审查；上述关键反馈代数另行核查。

## 3. 对科学主张的影响

由 LS，真原模型 V Var(X_i)<3600、centered L² norm 物理衰减率至少 1/3600；R136–138 的真红外平坦、相互作用 Gaussianization 和实际 noisy movie KL→0 的结果现在有显式足够范围 0≤β≤.000555555…，R≥10⁶。R138 正幂上界 I_C≤C(m/V)^η（η>0 仍未定量）不依赖临界时钟拉伸。与此同时，R132 实际 total EPR >2.4×10⁻⁹ V。由 R133 的真 entropy contraction，固定 engineering h=.004 时 ε=e^(−Δ/C_LS)≤ exp[−.004(R/3)²/1800]，明确为非临界取样效应，不是预注册临界 θ。

与原深候选的差距必须诚实：.15625 与 .234 分别为此保守严格窗的 281.25 和 421.2 倍。不能把 β* 的保证值误解成临界点或称覆盖整个 scan；真实深负质量、独立补偿场真临界族仍未闭合。因此不改 18:45 Gate D INCONCLUSIVE 冻结裁决。本轮提供真正显式非临界数学区间，作为论文备选命题和最终证据保全，不再堆同类有限盒局部诊断。