# D-B06

- Agent　TIRG theory worker
- 基准　813cc4a583155d6f5d0238eb9ebed7a07ddd816a
- 分支　research/tirg-bounty-D-B06-worker
- 状态　PARTIAL
- 首轮计划　重算独立尺度与两种 B 后验，构造跨尺度充分条件。按板上建议，首轮预算 45–90 分钟，数学复算。
- 证明及账本　PROVENANCE.md，含[B06_INDEPENDENT_STATIC.md](https://github.com/starpacker/TIRG/blob/813cc4a583155d6f5d0238eb9ebed7a07ddd816a/goal03_dynamic/scale_preflight_20261227/nonconvex_scale/fixed_drive_signed_return_20261229/TIRG_Phase03_BOUNTIES_20261229/B06_INDEPENDENT_STATIC.md)
- 冻结模型　零场原 M1、固定物理驱动、连续主动稳态，原相机 5 帧 h=.004。
- 目标　按原读出同时给出相关长度与两种后验界。
- 新实验　NONE，未申请确认集。涉及新计算需另行授权。
- 复算　在当前目录执行 python -B verify.py，然后 sha256sum -c SHA256SUMS。
- 结果提交　按上述分支执行 git log -1 --format=%H -- reports/TIRG_BOUNTY_D-B06_worker/REPORT_ZH.md 取得，汇总清单另列。
- 主线复核　仅 R3 有条件数值包围。临界族缺独立静态、时钟、读出及非零响应。
