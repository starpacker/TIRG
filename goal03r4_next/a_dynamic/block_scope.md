# Four-proposal score test, fixed before looking at its new statistics

Use accepted blocks 16 to 23 inclusive from the old 512 Gibbs integration blocks in gate_moment. Only static single-field functions are replayed. No gate, trajectory, camera, confirmation, or measurement draw.

Keep the same 115-dimensional hidden space and the uniform-in-count bound on A_hidden used in scope.md, with an additional 10⁻⁹ subtracted for numerical protection. Let n0²=.0001 and c=2A_hidden_lower/n0². Record two tests, a lower mean bound on log(max(1,min(64,c))) and an upper bound on the probability of c≤1. Use Hoeffding with a 40-unit natural-log failure charge for the former and binomial Chernoff with 40 for the latter. Total additional failure probability at most 2 exp(−40). This is a conditional projection diagnostic only. Its risk is separate from the final KL price.

The first two fields in each block are independently re-evaluated by a complete 13³ Fourier convolution. For each row, log is rounded down with 10⁻⁹ protection on a 10⁻¹⁰ grid, keeping zero at zero. The same static source and floating-point assumptions as gate_moment apply.
