# Common-prefix cancellation: exact excess information of the two cameras
This complements CAMERA_CLOSURE_KL_CHAIN_RULE.md; no new physical acquisition or change to the original observation protocol.

The first two complex modes k1=(1,0,0), k2=(-1,-1,0) and their detector laws are identical in A/B. Their translation matrix is unimodular. Hence the shared two-mode movie law (forward or reversed) is invariant under arbitrary independent common rotations of the two mode histories; its absolute phase conditional law is Haar, not an assumption of statistical independence. Its full KL equals D(P_{Z12}||Q_{Z12}), where Z12 contains the two shared per-mode quotients (entire amplitudes and temporal relative phases).

For each camera c, write Z=(Z12,Z3c), closure angle χc. The exact KL chain rule twice gives:
 I_c = I_shared + J_c + K_c,
 I_shared = D(P_{Z12}||Q_{Z12}),
 J_c = E_{Z12~P} D(P_{Z3c|Z12}||Q_{Z3c|Z12}),
 K_c = E_{Z~P} D(P_{χc|Z}||Q_{χc|Z}).
All three are nonnegative, and I_shared is literally the same number in A and B at a fixed scale and physical protocol. Hence
 I_B-I_A=(J_B+K_B)-(J_A+K_A).
This exact cancellation of the common arrow survives arbitrarily nonlinear interactions and finite drive. A/B neutral terms need NOT be equal: joint amplitude/relative-phase distributions of the third mode with the shared modes can differ. Do not use an A neutral upper as a B neutral upper.

Along the signed calibrated path, quotient laws are even in g. For the shared pair, the phase symmetry also makes its whole movie law even. Under sufficient smoothness and a regular reversible baseline, I_shared and J_A,J_B are allowed to start at order g^4, K_A at g^4, K_B at g^2. Nonzero coefficients remain to be shown. Thus B's leading permitted lower-order physical discrimination comes from conditional closure rather than a changed single-mode clock. This also explains why neutral-only matching must be audited and not simply assumed.

For future multi-scale numerical work, use the very same underlying physical field movie and identical sensor innovations for the two shared modes in A/B (high-mode detector laws unchanged). This does not alter either marginal camera law, but enables coupled conditional-score/entropy estimates of J_B+K_B versus J_A+K_A, with cross-covariance priced. It avoids paying two independent noisy estimates of the common prefix. Direct comparison of increment lower/upper bounds can prove I_A<I_B; it cannot cancel the common term inside log I_A−2log I_B, so the actual full I bounds are still required for the final scale slope.
A phase-only witness, conditional neutral upper, or lower bound on common prefix may be used to tighten increment intervals if obtained under the same physical protocol. None is provided numerically here, and no new Gate D criterion or PASS is claimed.
