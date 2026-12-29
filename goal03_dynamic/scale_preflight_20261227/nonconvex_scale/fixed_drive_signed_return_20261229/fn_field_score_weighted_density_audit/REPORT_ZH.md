# Independent audit and sharper true R3 shifted second-density remainder

Original actual passive R3 r=u=D=1, density upper comparator dμ/dγ≤9.665, original shifted physical score trial exactly frozen in tirg_actual_score_weighted_residual. No acquisition, no change to score trial, no Git write. This is a true weak-response proof component only.

## 1. Audit of original bound

Rerunning tirg_actual_score_weighted_second_density/check.py reproduces R'_L4=20.04587986966654, e_L4=28.3497236209, best second-density residual L2=372.626041109049. The rank-2/4 scalar Gaussian normalized fourth moments are exactly 15 and 639; the vector norm bound follows via triangle inequality on component squares. Transfer from density upper (not density L2) is 9.665^(1/4) in L4, correct. For e=s−s_T odd, centered and actual A e=±δ R', test T_N(e)^3 and use conditional weighted Cauchy in {|e|<N}. Even Poincare gap2 on T_N(e)^2 gives
```
E T_N(e)^4 ≤ b^4+2 E [T_N(e)^2 1_{|e|<N}|R'|²],
```
with ||e||2≤b=2.256, already sealed independently in earlier charge-weighted score residual. This establishes original L4 by uniform truncation; no use of an assumed finite fourth moment. The odd-charge source e V_k has charge k; scalar eigenvalue lower ≥9||k||1+1 by true Witten recursion (tirg_actual_passive_charge_parity_gap), including k=0 odd gap1. Adding diagonal bare Hess K_k+1 gives denominator K_k+2+9||k||1. This is correct actual Witten/Bessel estimate; no independent Fourier Gaussians substitute for true μ. Interpolation uses exactly exponent 2/m on e_L4, weighted V moments by actual density cap. The known trial part ν_T must remain in the Peano algebra. No circularity found in the new bound conditional on previously certified source files.

## 2. Sharpen by exact Gaussian sixth moments and bootstrapping the same truncation

For homogeneous scalar Wick rank n and integer m≥2, the normalized 2m moment is bounded by the rank-one Hermite ratio. Expand the Wick product into pairings between the 2m groups (no internal pairs). Each diagram is full contraction of 2m copies of the symmetric coefficient tensor. Each summation variable belongs to exactly two tensor factors. Iteratively sum one edge variable at a time and apply Cauchy separately to those two factors; after replacing them by their Euclidean partial norms the procedure continues, resulting in product of all 2m Euclidean norms. Thus every diagram is at most the rank-one contraction (and rank-one attains), including repeated edges. This extends the fourth-rank contraction proof without assumptions about mode independence under the target measure. Applying Minkowski to squared vector components gives the same rank factor for vector L^(2m).

Exact rank-2/4 normalized sixth moment ratios are 755 and 4464675, computed independently by integrating H2=x²−1 and H4=x⁴−6x²+3 against scalar standard Gaussian even moments. Using the archived exact rational rank energies and constant yields
```
||R'||_6 ≤ 9.665^(1/6) [|const|+755^(1/6)√r2+4464675^(1/6)√r4]
         <37.113738.
```
Hölder in the truncation inequality instead gives (U_N=||T_N(e)||4)
```
U_N^4 ≤ b^4 + 2 b^(2/3) U_N^(4/3) ||R'||_6².
```
The positive crossing is unique above b; polynomial guard for candidate U is
```
(U^4−b^4)^3 > 8 b² U^4 R6^6, U>b.
```
Exact outward integer roots and rational guard with U=23.900 prove **||e||4<23.900**. Recompute same physical V weighted moments and same pre-existing Witten denominator, no changed score trial. Best m=6 remains and
```
||ν−ν_T||2 ≤ 7040219801937777/20000000000000 <352.011.
```
This reduces unknown second-density residual from 372.627 by 5.53%; all explicit trial source and true time-lag residuals remain unpaid.

## 3. Trial source structure (not yet a numerical Poisson certificate)

With δ=d* convention, physical trial two-form M_T=−M_J for total shifted β chart, residual R_T=V−∇s_T−δμ M_T is the same signed polynomial Hodge trial residual priced above (possibly opposite sign). Since δ²=0 and δ(s_T M_T)=s_T δ M_T−i_{∇s_T}M_T, exact centered trial second density is
```
ν_T = (s_T²−E s_T²)/2 + A^-1 δ( i_{∇s_T} M_T + s_T R_T ).
```
This removes the explicit gradient-square part before any Poisson approximation, and rewrites the divergence of the solenoidal current times s_T as a degree≤3 vector source (linear M_T times quadratic ∇s_T). The remaining s_T R_T source reaches degree7 and cannot be thrown away; a true Poisson or signed estimate must price it. This identity applies to ν_T as defined in the root report; if the full arrow has already canceled a pure gradient contribution, the corresponding explicit square must only be accounted once in the complete Peano formula. No cheap certified polynomial inverse found from existing sparse files alone; the new numerical gain is strictly only on the unknown remainder ν−ν_T. No full .004 or Gate D conclusion.
