# Recent deterministic proof replay — 22:24 Shanghai, 31 December 2026

The previous verify_release.py remains the immutable original clean replay for 119 source hashes, 20 upstream receipts, 80 certificate entries and exact key historical/main arithmetic outputs. This supplement covers new R161, R162, R164 and R165. It neither duplicates that count nor calls any arithmetic check a new physical trajectory.

From a Git clone fetch the main research branch, checkout any commit containing this script, then run from repository root:

    node final_20261231/G_CLEAN_REPLAY/verify_recent_release.js

The script uses only Node built-ins, reads pinned source `8ab39932c52a8ee34b26fae8b675c9c9ac3dbd2d` with git show, independently computes each Git blob SHA-1 and rejects mismatches, and runs each known pure arithmetic script in a separate VM. No simulator, network data request, or confirmation access. On this run I fetched the four sources by the immutable connector ref, computed their actual Git blob hashes independently using a separate SHA-1 implementation (self-checked against the standard ASCII abc vector), and re-executed all exact code in a fresh hosted JS isolate. **4/4 hashes matched**. R161 10 rational strict floor checks; R162 8 exact rational checks; R164 12 conditional covariance algebra checks; R165 42 discrete numerical mixture-KL/TV checks. Complete outputs in RECENT_REPLAY_RECEIPT.json. These are deterministic checks of specific calculations, not independent human proof validation, not physical blind trials, and not Gate D PASS.
