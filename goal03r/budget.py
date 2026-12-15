"""Stress test only. No assignment of an acceptance threshold."""
from math import log,exp,sqrt,expm1
from filter import noise,calc
for h,y in [(.004,4.72323733e-9),(.008,1.20055937e-8)]:
 m=1.670105867352688
 r=calc(9,1+m,h)[1];v=noise(h,r,m)
 L=2*y*y/v
 print('h stationary-closure proxy, trial slope, witness mean needed for useful trial',h,L,y/v,y/2)
 for slope in [1/6,1/12]:
  w=slope*log(10)/3
  gap=L*expm1(w)
  d=gap-1.333e-14
  print('hypothetical slope, w, gap, central RMS, tail prob, tail excess',slope,w,gap,sqrt(d/3.24),d/.81,d/172)
  # Abstract conditional-mean-zero counterexample
  # Conditional centering and integrability cannot price a rare latent spike.
  t=1.;mass=1e-12
  print('centered spike cost',mass*(.81+172*(t-.5)))
