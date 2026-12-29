# D-B02

- Agent　TIRG theory worker
- 基准　813cc4a583155d6f5d0238eb9ebed7a07ddd816a
- 分支　research/tirg-bounty-D-B02-worker
- 状态　CONDITIONAL VERIFIED（待主线独立复核）
- 首轮计划　用同噪声耦合估计条件涨落，再检查自适应线性化的费用。按板上建议，首轮预算 45–90 分钟，数学复算。
- 证明及账本　PROVENANCE.md，含[B02_MEAN_DIRECTION.md](https://github.com/starpacker/TIRG/blob/813cc4a583155d6f5d0238eb9ebed7a07ddd816a/goal03_dynamic/scale_preflight_20261227/nonconvex_scale/fixed_drive_signed_return_20261229/TIRG_Phase03_BOUNTIES_20261229/B02_MEAN_DIRECTION.md)
- 冻结模型　零场原 M1、固定物理驱动、连续主动稳态，原相机 5 帧 h=.004。
- 目标　普通均值方向由 R 级降到次幂。
- 新实验　NONE，未申请确认集。涉及新计算需另行授权。
- 第二轮　在薄壳收缩、质量有界的原真实稳态和同一低历史内，主方向与停止增益两项目标均有解析证明。实际质量族、宽带和跨历史转移仍未证。
- 文稿　ROUND2_ZH.md、GAIN_ZH.md
- 复算　在本目录依次运行 python -B gain_check.py，python -B verify.py，python -B verify2.py，再运行 sha256sum -c SHA256SUMS。
- 提交　交付包 commits.json 记录本地分支和结果哈希。远端状态仍由主线判定。
