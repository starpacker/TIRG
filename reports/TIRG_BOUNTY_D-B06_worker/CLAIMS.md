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
- 第二轮　给出零外场的必要条件、R3 符号上界和三种真实标记的条件双侧公式。真实多尺度标度未定。
- 文稿　SCALE_ZH.md、PROJECTION_ZH.md、EXCLUSIVE_ZH.md
- 复算　在本目录依次运行 python -B exclusive.py，python -B projection.py，python -B scale.py，python -B verify.py，再运行 sha256sum -c SHA256SUMS。
- 提交　交付包 commits.json 记录本地分支和结果哈希。远端状态仍由主线判定。
