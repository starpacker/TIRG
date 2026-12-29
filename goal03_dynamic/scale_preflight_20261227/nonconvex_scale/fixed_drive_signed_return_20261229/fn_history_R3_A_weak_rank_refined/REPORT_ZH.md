# True R3 partial A skew temporal rank after improved actual Hodge residual7.355

Original actual passive R3 r=u=1,H=0, hidden q=2b, F=X_aX_c,G=X_b², physical J. Root exact direct Wick actual full Hodge residual<7.355 (tirg_actual_score_weighted_residual, independent raw verification) replaces23.603. No sampling or altered original detector/gap.

Use same actual group averaged sparse weighted dual operator residual. New static bounds from exact dual_arms.py:
 T_F∈[−.057234480350,−.050490723587]; T_G∈[−.096364676995,−.081869623197].
For exact static temporal curl derivative K1_F=−2[(K_q−K_a)P_c+(K_q−K_c)P_a]∈[−7.316316785,−7.263005321], K1_G=−4(K_q−K_b)P_b∈[−10.493419943,−10.441628024], ratio r*=K1_G/K1_F∈[1.427170027,1.444776574]. True joint dual with ratio1.445 gives T_G−1.445T_F∈[−.020005093324,−.002566287178], ratio1.427 gives [−.020942189788,−.003568244385], both strict. Because T_F<0 and r*<1.445, T_G−r*T_F<−.002566287178. Hence
 det((T_F,T_G),(K1_F,K1_G))=K1_F(r*T_F−T_G)<−.01863.
Thus actual partial skew temporal rank genuinely holds near zero: I_E(t)=tT_E−t²K1_E/2+O(t³) for true passive, det at (h,2h)=−h³ det(T,K1)+O(h⁴)>0 for all sufficiently small h. Combine earlier true static D_J,Dλ source matrix rank (det <−.0004104107) to obtain partial propagated two-column source rank for sufficiently small lag. Not full A second-order movie rank.

New exact frozen h=.004 weighted row Hodge finite current proof gives **I_F(h)<−.000128051971686 and I_G(h)<−.000226042320512**, fully actual interpreted as hidden single-current arms. More than previous weak margins. For partial temporal determinant frozen h,2h exact split I_E(2h)=(e^−λq h+e^−λE h)I_E(h)+Xi_E, Xi as previous packet. Repriced directed upper |Xi_F|≤.000062147712, |Xi_G|≤.000080346703. Base determinant term≥1.7066459e−9; independent residual fee≤4.6586484e−8, factor27.3 vs former805.6. Equal Xi upper2.5291333e−6 would suffice using current main lower and upper, but not achieved. This does not infer actual .004 rank, A full response sign, or fixed-g/critical dominance. No simulation or confirmation.

Repro: dual_time.py 1.427/1.445; dual_arms.py F/G; lag_split.py (uses finite_new.py recomputed with7.355). Exact rational outputs archived.
