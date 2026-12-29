# Actual R3 weighted Hodge residual tightened by exact stationary Gibbs polynomial controls

Same actual original passive Gibbs R3 r=u=1 and fixed analytic Gaussian comparator m=5/2 as fn_history_R3_hodge_score_residual. No physical data or parameter change. Base weighted 2form bound sqrt(725.25845)=26.930623 on actual score gradient residual. Improve using true correlated quartic constraints without assuming joint Gaussian or independent powers.

For each real/cubic-invariant coefficient t_k (t_-k=t_k), actual coordinate Gibbs integration by parts gives exact zero expectation
    Eμ I_t=0,
    I_t=Σ_{retained k} t_k[(K_k+1)S_k−1+(1/6) X_-k(φ³)_k].
Indeed E X_-k ∂_{X_-?}U=1 in unitary complex convention, with ∂U covector paired conjugate; coefficient expression is real after summing ±k. Zero mode same real identity. Use ten cubic orbit weights, including distinct shell9 inequivalents. Subtract I_t from **the combined Hodge error polynomial** before applying any static interval. This changes no physical source or true expectation.

For each unordered total-charge-zero quartet multiset roots R, quartic coefficient of I_t on single multiset is
    (Σ_{k∈R} t_k)/(∏ multiplicity factorial),
because 1/6 times six permutations per distinguished root. Multiply by exact cubic orbit size in orbit-grouped polynomial. Quadratic entry i gets −(orbit size)(K_i+1)t_i; constant gets +Σ orbit size t_i. All signs combined exactly with previous Wγ² + true Hess2 −2〈dV,M〉 polynomial; include previously zero coefficients since control may introduce them. Use same actual refined P intervals, general fourth-IBP closure bounds and true weighted Fisher power bounds, no independent intervals on repeated occurrence of same root.

Proposal: minimize upper endpoint of resulting interval as piecewise-linear function of ten weights, using LP helper (optional --propose). For each term with actual interval [L,U] and coefficient c−v·t, upper is mid(c−v·t)+rad|c−v·t|. Numerical LP only proposed real weights; round each to exact rational denominator≤10^6, freeze. Standard verify.py replay uses these fixed rational weights and computes all combined terms exactly, no dependency on optimization result. The exact zero identity permits any weights, so proof not relying on numerical LP optimum or tuning physical outcomes.

Result:
    previous squared residual upper 725.2584480988323,
    controlled true upper 557.0780568737009,
    exact guard **||∇(sμ−sγ)||₂ <23.603**, display 23.60250108.
23.19% improvement in squared upper, overall ~7× improvement vs old global Hodge164.753 gradient cap. Controlled interval lower loose negative (−1435.986...), ignored because actual norm square nonnegative. No claim interval optimal or sufficient for actual weak finite h direction; power moment uncertainty and signed dynamic source still dominate. Mathematically exact additional control, not selecting sign of new physical experiment. Code and frozen coefficients in LEDGER.json. No new data, Gate D unchanged.
