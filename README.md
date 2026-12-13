# TIRG · 热力学信息重整

固定观测预算下，临界点附近的记忆弛豫和时间方向辨识是否按不同标度变慢，三维结果仍未定。**Phase 03 · Gate D 未通过，确认集封存，Phase 04 未启动。**

## 本地接续

1. 阅读 [冻结路线图 v1.0](TIRG_ROADMAP.md)、[项目约束](AGENTS.md)、[定案末节](pages/06.md) 与 [停止依据](out/SPLIT_CLOSEOUT.md)。
2. [016 复算说明](out/README.md) 记录了五帧短窗的低移动率控制。有限表示的总体积分仍未完成。详见 [证明](out/proof.md) 和 [相机积分](out/camera.md)。
3. 在 Linux 或 WSL 下使用 Python 3.12、Bash、unzip 和 GNU coreutils。下列命令在副本中重跑 016，避免覆盖原日志。

```bash
sha256sum --quiet -c SHA256SUMS
(cd out && sha256sum --quiet -c CHECKSUMS)
python3 -m venv .venv
source .venv/bin/activate
python -m pip install numpy scipy mpmath
mkdir -p runs
work=$(mktemp -d runs/replay.XXXXXX)
cp -R out "$work/"
(cd "$work/out" && bash run.sh)
```

## 归档范围 · 2026-12-13

- [项目页面索引](pages/README.md) 收录 13 页，列出 8 个仅保留来源引用的早期附件。
- [原件](archive/) 包含两份哈希相同的路线图、Phase 03 审计与定案、03R、001–016、稳态积分器及工作快照。各 ZIP 独立解压。同编号的 work、正式包和其他推导可能属于不同研究分支，请按包内说明区分。out 是正式 016 的原样展开。
- [探索草稿](drafts/) 保存工作区中额外的推导、脚本和日志，包括 nu/odd17 与 w014/iter016。快照可能未完成，历史脚本可能依赖原目录结构。仅将正式包用作复算入口。
- SHA256SUMS 覆盖本次提交的资料、代码和说明。文件校验不代表科学验收。
