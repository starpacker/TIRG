# 固定三维主动稳态五帧 KL 排序 · 2026-12-27

**结果：原连续主动稳态协议下 I_A < I_B 的条件认证通过。** A ≤ 0.000050166841455940633973 nat，B ≥ 0.000050730700341198786 nat，间隔约 0.564 微纳特。原离散 MH 启动未混用。不是临界标度或 Gate D 通过；确认集始终封存。

- [完整终验报告](tirg-direct-rank-20261227/TERMINAL_REPORT_ZH.md)
- [新独立尾部终价](tirg-direct-rank-20261227/joint_terminal_third_tail_price.json)
- [原尾价未通过的结果](tirg-direct-rank-20261227/FINAL_JOINT_PRICE.json)
- [固定计划](tirg-direct-rank-20261227/PLAN.json)、[方法](tirg-direct-rank-20261227/METHOD.md)、[算术审计](tirg-direct-rank-20261227/audit/ARITHMETIC_AUDIT.md)
- [第三 Hodge 余量](tirg-certificate-20261226/FORMAL_SCORE_BALL_CERTIFICATE.md)、[联合相机矩](tirg-certificate-20261226/THIRD_JOINT_CAMERA_MOMENT.md)、[后验尾项](tirg-certificate-20261226/THIRD_POSTERIOR_TAIL_PRICE.md)
- [所有冻结工件散列](ARTIFACTS.sha256)
- [下一步提案](NEXT_STEP_ZH.md)：讨论稿，不修改冻结路线或 Gate D 条件。

本目录原样归档三个研究目录（去除仅平台运行时的编译共享库和 Python cache），含 1536 块新参考锚点计数、384 旧主/复制块、早期诊断和负结果、源及独立审计。父版本 ca938c0baba9064417839cfa5b2343be4fcce053。新增 C/Python 源位于原 goal03_dynamic 各子目录。归档中的 pilot / screen / candidate 不是认证通过的证据。

## 快速复核（不产生任何新随机数据）

仓库根目录：

```bash
python3 goal03_dynamic/steady_order_20261227/verify_archive.py
```

检查全部归档 SHA、1536 新块、384 原块的逐项大小与散列、两套统计归约输出、最终有理区间算术和原 B 下端。它不替代完整数学证明或此前数值审计。

## 完整原脚本复算

建议在干净 Linux 容器/VM、Python 3.12、NumPy、SciPy、mpmath、GCC 下执行，以保留历史脚本的绝对路径及已冻结字节（不改源码、不覆盖原证据）。将此 checkout 可访问于 `/tmp/tirg-active`；将本目录内三个同名研究目录复制到 `/tmp/`，仅在路径不存在时操作。以下只重放已有计数，不运行 run.py，不追加样本：

```bash
cd /tmp/tirg-direct-rank-20261227
sha256sum -c FREEZE.sha256
# 原脚本用独占新文件输出，先在工作副本保留原收据、挪开同名输出。
mkdir -p original_terminal
mv FINAL.json FINAL_JOINT_PRICE.json audit/INDEPENDENT_FINAL.json original_terminal/
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
python -B reduce.py
python -B audit/independent_rank_reduction.py
python -B audit/final_joint_price_audit.py
cd /tmp/tirg-certificate-20261226
mv joint_terminal_third_tail_price.json joint_terminal_third_tail_price.saved.json
python -B audit_third_tail_joint_movie.py terminal
```

预期旧尾费用不通过；新尾费用通过。初始数据、置信事件、原协议、固定样本数和阈值保持不变。涉及新锚点的置信事件并概率另加 6 exp(-9)，旧风险和原数学条件未消失。完整有理 Hodge、四矩、SOS、尾部证书审计脚本与回执均保留。详细数学依赖请阅读上面的报告。
