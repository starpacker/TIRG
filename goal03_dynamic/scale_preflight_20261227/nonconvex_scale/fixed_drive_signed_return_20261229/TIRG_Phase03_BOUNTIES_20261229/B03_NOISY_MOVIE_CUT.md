# D-B03 · 实际 noisy movie cut 回传（P0）

**目标：** 把已证 true low-history marked covariance/dissipation 回接原 B 五帧的 exact C_o+D_o 隐藏项，控制 between-history means，不以 latent strong posterior 替代原 camera posterior。

## 输入（此悬赏板的上一级目录）

- tirg_actual_GateD_frontier_20261229/REPORT_ZH.md；
- tirg_actual_full_movie_saturated_hidden_cut/REPORT_ZH.md：真实 forward latent block H、原 cut frame Z，精确 C_o+D_o = Cov_ν(m_a,n_b)−Cov_ν(n_a,m_b)+explicit mismatch。explicit sign mismatch 已 exp(−cR³)，无需重算。visible polynomial part 已有条件 p_BJ_B subpower 证书。
- tirg_actual_two_full_movie_mark_martingales、tirg_actual_full_product_H1_gain：真实 movie U,W 的条件投影、同一 product H¹。
- [原 low-gauge cancellation 与 projected cubic](https://github.com/starpacker/TIRG/commit/3c2e7680291a59e1a4f8de0eee9a18ecbaa4f10c)；[rare weighted path entropy](https://github.com/starpacker/TIRG/commit/11d267b0c02708de03bf3da086434c47d0f0ec64) 仅原 W(Y) 固定权，不可直接换成 path-dependent Doob max。
- 真实 thin-shell active moments：e369f4a / f01b96e。

## 验收

重新给同一原 cut Z 与真实 low history 的**精确嵌套性和 detector noise 条件**。movie 包含未来、过去，不能假设 noisy movie 是 earlier low history 的子 σ-field。必要时用 join σ-field，保持 between-history covariance：

    Cov(A,B|Z) = E[Cov(A,B|ℋ∨σ(Z))|Z]
                  + Cov(E[A|ℋ∨σ(Z)],E[B|ℋ∨σ(Z)]|Z).

对原 bounded/common movie 测试证明 total signed C_o+D_o 隐藏/非多项式残余 TV 或实际目标范数≤p_B J_B ξ^{o(1)}，保留原 p_B,J_B 定义；或给更小但足以完成该范数的真实 residual test family，明确已付的部分和剩一条真实不等式。若仅低历史、单帧、finite degree polynomial 版本，不是本 bounty PASS。

不要重新给 hidden sign saturation 证明，不把 d_L/d(H) 当 p_B，不换 cut 或加帧，不购买样本。与另一 agent 的 R3 MH posterior 收紧不同。若真实额外条件信息有放大，提交 strict negative result 和证明修订，不修改物理验收。
