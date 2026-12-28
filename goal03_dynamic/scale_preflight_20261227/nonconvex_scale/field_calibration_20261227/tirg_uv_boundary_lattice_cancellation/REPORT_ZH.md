# 原 sharp UV 的三维 lattice-line boundary cancellation：fixed external charge 的真实 algebraic gu 高圈余项

接 agent independent actual weak-gu static score derivative at u=0：高内部 pair p,k=p+a 的 exact weighted current factor after symmetric pairing 
 q_p^{-1}c_k(p,a)+q_k^{-1}c_p(−k,a)
 =−(q_a/2)(1/K_p+1/K_k)+O_a(R^-4) 
 for both p,k≈R, K=9|p|², fixed m,q_a etc. Summing half-pair over symmetric mask gives F_mask(a)=−(q_a/2) Σ_mask 1/K_p +O_a(R^-1). Bare both-high mask can have charge-dependent sharp surface error O(1). Here prove exact **three-dimensional** cancellation for at-least-one high mask with original retained cutoff, leaving O(R^-1) charge residual. This is an algebraic perturbative static coefficient, not full actual quartic u=1 or movie.

## 1. Discrete exact line counting, no sphere equidistribution assumption

Fix a≠0 in Z³. Write a=l a0 with primitive integer a0, l positive integer. Consider coset lattice lines parallel a0. Orthogonal projection of Z³ to a0-perpendicular plane is a rank2 lattice Γ of covolume1/|a0|: choose integer unimodular basis (a0,v1,v2), determinant ±1; projected parallelogram area =1/|a0|. Each projected point labels one line, and points along it have spacing |a0| with integer steps. Count projected disk radius r via elementary cell covering:
 N_lines(r)=π r² |a0|+O_a(r+1)
 (boundary cells contained in annulus fixed width, no need sharp lattice point problem).

On a line intersecting ball B_r, lattice points of that line inside are consecutive integer interval. Shift by +a moves index by +l, so exactly min(l,length) original points leave ball, at outgoing end. Except lines grazing boundary within O_a(1/r) in projection (and O_a(r+1) such lines suffice by cell covering), interval length≥l. Each outgoing lattice point lies within O_a(1) of radius r because shift length fixed. Therefore weighted count:
 **Σ_{p∈B_r,p+a∉B_r} 1/K_p = (1/(9 r²)) l N_lines(r)+O_a(1/r)
 = π |a|/9+O_a(1/r).**
No p≈0 in lost set at large r. Analog outgoing-to-high starting inside ball, same set. Incoming from outside into ball has identical weighted leading by replacing p→−p or shift map, weight evaluated just outside r differs O(r^-3). This is specific weight 1/K∼r^-2 in d=3; projected disk count r² cancels radius. Uniform for r∈[αR,R] fixed α>0.

## 2. Annulus masks and sharp boundary

Original retained full B_R. High annulus H=B_R\B_{r0} with r0=αR (α fixed safe). For both-high symmetric domain D_both={p:p∈H,p+a∈H}.
Loss from H has:
 - outer exit B_R (p near R): π|a|/9+O(R^-1);
 - inner entry into B_{r0} (p near r0): π|a|/9+O(R^-1).
These sets disjoint and full retained outside condition automatic because annulus broad. Thus 
 Σ_{D_both}1/K = Σ_H1/K −2π|a|/9+O_a(R^-1).
The O(1) boundary coefficient genuinely nonanalytic in external integer charge |a|. It is not legitimate to ignore it after removing leading local R gradient.

For original **at-least-one high** symmetric mask 
 D_union={p∈B_R,p+a∈B_R, (p∈H or p+a∈H)}.
Compared to H, only outer exit loss remains (inner-entry partner allowed). Additionally p∈B_{r0}, p+a∈H (inner outgoing to high) contributes π|a|/9+O_a(R^-1). Since outer radius and inner radius weighted line flux have same leading, **exact cancellation**:
 **Σ_{D_union}1/K_p = Σ_H1/K_p + O_a(R^-1).**
This is a rigorous direct lattice argument for the earlier inclusion–exclusion boundary claim; the high partner k stays within original cutoff, no ghost modes introduced. Fixed α and a; also mesoscopic annulus width≫|a| with radii ≳R, same line proof constants if needed. In d≠3 leading weight/radius powers need not cancel. For charge a=0 loss/addition both0, direct identity.

## 3. Consequence for exact perturbative high score coefficient

All p,k in D_union lie ≳αR−O(|a|), hence previous symmetric pair asymptotic and error O(R^-4) per term apply uniformly. Total O(R^-1) interior. Thus
 **F_union(a)=−(q_a/2) Σ_H 1/K_p + O_a(R^-1)**,
where exact coefficient convention matches agent static weak-gu proof. For fixed neutral external triad a+b+c=0, sym score source + (q_a+q_b+q_c) S_H/6+ O(R^-1), and L0 inverse division produces leading local cubic score −S_H/6 ∫X_low³ plus external-charge-dependent residual O(R^-1), not O(1). Normal-order mass tadpole distinct. Local scalar potential along physical shift can be independently compensated via existing field/mass redundancy (actual calibration not assumed). Thus **for the actual perturbative u-derivative static score at0 and this high-pair mask**, after local gradient identification the irreducible sharp-boundary charge error is positive power suppressed. It does not prove all weak g²u finite-time terms or actual nonzero u critical p_R; other high loops/multi-shell closures and actual current source retained. No acquisitions, Gate D not passed.
