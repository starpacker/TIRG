# Continuous original-camera detection with two directional boundary norms

D-B07 analytic sufficient detection-cost criterion, not an independent-restart assumption. Uses the same real original five frames in each block; blocks are concatenated along one stationary physical trajectory, without reset. No physical simulations, no changed instrument or frame spacing. Full necessary detection cost and critical calibration remain open.

## Setup and exact observable

Let P be the stationary original forward full-state sampled Markov transition over T=5h (.020 engineering time; last observation of each block at 4h, next starts at 5h). P* is its stationary time reversal, on the same probability mu. The original five-frame observation law is p in forward and q in reversal, with q=p composed with reversal. Nonoverlapping blocks use distinct original detector noise draws; no new sensor channels. For the exact one-block observed direction witness

w=(p-q)/(p+q),  H=E_p w²=E_q w²,

we have E_p w=H, E_q w=-H: reverse the block and use w(Ry)=-w(y). Define the original conditional boundary source functions under the forward physical stationary trajectory:

a(x)=E_p[w(Y_block)|X_0=x]-H,
b(x)=E_p[w(Y_block)|X_T=x]-H.

They are centered and ||a||²,||b||²<=H-H². Their squared L² bounds alone do not control the continuous detection cost. Define S=(P+P*)/2, K=I-S (bounded nonnegative self-adjoint), and for n>=1

B_n(a)²=<a,(K+n^-1 I)^-1 a>_mu, and similarly B_n(b).

These are direction-sensitive and use the actual hidden boundary dynamics, not the full spectral gap.

A small technical alignment: the terminal source b above (at T=5h) is convenient for covariance formula but not exactly the source of a reversed five-frame block from a boundary at T, because the original last exposure is at 4h. For exact reversed-block source use b4(x)=E_p[w(Y_block)|X_{4h}=x]-H and use forward start a0=a. Under a stationary reverse process with exposures at 0,h,...,4h, the starting source equals -b4. Its block transition still P* over 5h. All bounds below use b4, not b, unless blocks are defined symmetrically with a half-gap at each end (then exposure endpoints are .5h,...,4.5h, and b with terminal T is exactly the reversed starting source; stationarity leaves each block marginal and continuous observation schedule unchanged). This half-gap alignment makes a,b genuine symmetric boundary sources without duplicating any detector observations. We use the symmetric convention for the theorem, and note the start-at-exposure variant as stated.

## Discrete forward-backward resolvent estimate (no reversibility required)

For a stationary Markov chain X_i with transition P and a real centered function f in L²(mu), put u=(K+n^-1)^-1 f. Denote E=<u,Ku>. The exact forward/backward martingale increments are

M_i=u(X_{i+1})-Pu(X_i),
M_i^*=u(X_i)-P*u(X_{i+1}).

Each sum (in its own filtration, backward increments ordered in reverse) has variance at most 2n E, because ||u||²-||Pu||²<=2<u,(I-P)u>=2E, and likewise for P*. Their pointwise sum equals

(I-P)u(X_i)+(I-P*)u(X_{i+1}).

Summing gives

2 Σ_{i=0}^{n-1} Ku(X_i)
 = Σ M_i+Σ M_i^* - [(I-P*)u(X_n)-(I-P*)u(X_0)].

The boundary difference L² norm is at most 2||(I-P*)u||<=2 sqrt(2E) by contraction of P*. Consequently

||Σ Ku(X_i)||_2 <= sqrt(2E)(sqrt(n)+1).

Adding n^-1 Σ u(X_i) contributes at most ||u||. Since n<f,u>=n E+||u||², Cauchy in two terms gives the explicit bound

||Σ f(X_i)||_2 <= sqrt( [2(1+n^-1/2)^2+1] n <f,(K+n^-1)^-1 f> ).

In particular the constant is at most 3 for n>=1, and tends to sqrt(3). No independence or spectral-gap assumption; P may be nonnormal. Every resolvent is bounded because regularized.

## Actual movie witness

Write f_i=w(Y_i)-H in forward law, with block initial boundary X_i. Then f_i-a(X_i) has conditional mean zero given full history to that boundary. Independent detector noise conditional on the physical path and the actual Markov property ensure these are martingale differences in the block filtration, including the genuine state at the next boundary. Their sum has L² norm <=sqrt(n H). No independence of reward and endpoint assumed. Thus under forward and reverse, respectively,

Var_p(Σ w_i)^(1/2) <= sqrt(nH)+3 sqrt(n) B_n(a),
Var_q(Σ w_i)^(1/2) <= sqrt(nH)+3 sqrt(n) B_n(b).

For the start-at-exposure convention use b4 instead of b. The test sign(Σ w_i) distinguishes the two physical laws with each error at most

(H^1/2+3 B_n(a or b))²/(n H²).

For fixed target error eta, if both B_n² <= H xi^{o(1)} at n=H^-1 xi^{o(1)} (with the subpower envelope explicit enough to select n), the actual continuous-record detection requires at most H^-1 xi^{o(1)} original blocks. For example, a uniform all-n bound B_n²<=H C_xi with C_xi=xi^{o(1)} gives n>=eta^-1 H^-1 (1+3 sqrt(C_xi))². Exact physical duration is 5h engineering units times n, or 0.020 n (R/3)^2 in the previously frozen physical time conversion. This is the same observation budget per block, no resets. It proves no lower bound on required continuous record length; that still needs a history-affinity or conditional KL bound.

## How to certify the two norms, and what remains

For any trial v in L², the variational identity

B_n(f)²=sup_v [2<f,v>-<v,Kv>-n^-1||v||²]

means a sufficient proof is an actual directional defect inequality |<f,v>|<=A sqrt(<v,Kv>+n^-1||v||²) for all v, implying B_n²<=A². This is a dual Dirichlet form for the true block transition, with <v,Kv>=.5 E[(v(X_T)-v(X_0))²]. In particular an actual divergence representation f=(I-P)u alone is insufficient unless the correct energy is bounded; do not replace this discrete form by the full generator form without an inequality bridging them. No passive Gibbs or unrelated Gaussian chain can certify B_n here.

The exact cross-covariance for adjacent nonoverlapping symmetric blocks i and i+k (k>=1) is <b,P^{k-1}a>. This follows from conditional independence of the past and future given the full state at the common boundary and the Markov transition over intervening blocks. It provides a second signed method; actual a,b may cancel in this sum. The above norm route deliberately does not rely on cancellation, so it is sufficient rather than necessary. A larger B_n or an unhelpful gap bound does not disprove the desired detection cost.

Important: these are the actual posterior witness w based on true original p,q and actual a,b. Substituting an estimated witness requires separate calibration of its mean and variance under both physical laws. Also fixed physical time versus critical relaxation time still needs independent xi,z; multiplying by (R/3)^2 does not identify xi. A proof of these two directional forms and a necessary history-level information bound are still needed to pass D-B07. Gate D remains OPEN.
