# Phase 03 跨尺度精度预检（开发）

原固定盒排序已通过，本目录只新增两侧条件残差的数学推导、Gaussian 和非乘积六态 Markov 有理校准，不是原三维临界测量，不重新打开确认集。执行 `python -B finite_parity.py` 和 `python -B stein_ou.py`、`python -B sign_stein_ou.py` 复核；`preflight.py` 依赖上一提交的实际同协议端点与原 /tmp/tirg-active 和 /tmp/tirg-direct-rank-20261227 重放布局。详见 [方法](SIGNED_RESIDUAL_PROOF.md)。
