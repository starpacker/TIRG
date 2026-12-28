from chi2_bounds import *
# ∫R ||∇Q|| dt ≤ sqrt((∫R⁴)(∫R^-2||∇Q||²))
# ∫R⁴≤R0²/a; ∫R^-2||∇Q||²≤2 b4 R0² via energy integration by parts.
b4=I(u*N/24);first=2*B*iv.sqrt(2*b4/a)
# Second Dχ3 term β^T HessQ J: ∫J HessQ J≤||v||²/2,
# HessQ≤uN R²/2 and ∫β²≤22 g² Kmax/u Q2.
intbeta=I(F(22)*g*g*max(Ks)/u)*I(F(max(Ks),2))
second=iv.sqrt(I(u*N/2)*intbeta/2)
C1new=first+second
A2new=C1new*(C1new+B)/a
S=iv.sqrt(240*A2new/I(u))
# f2≥−β²/4 exact; χ2 lower coefficient relative Q2.
negative_factor=I(F(11)*g*g*max(Ks)/(2*u))
out=dict(scope='improved energy-based homogeneous χ3 gradient and χ2 one-sided/value bounds, still too gross for numeric entropy closure',chi3_grad_first_upper=U(first),chi3_grad_second_upper=U(second),chi3_grad_C_upper=U(C1new),chi2_value_C_upper=U(A2new),chi2_lower_relative_Q2_factor_upper=U(negative_factor),splice_radius_for_chi2_le_0p1_Q=U(S))
(P/'CHI2_SHARPER.json').write_text(json.dumps(out,indent=2)+'\n');print(out)
