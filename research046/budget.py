from pathlib import Path
from fractions import Fraction as F
from math import factorial
import numpy as np
root=Path(__file__).resolve().parents[1]
p=np.loadtxt(root/'research043/cost.csv',delimiter=',')
# scalar diagnostic, not an expectation bound
for j in range(8):
 x=p[p[:,0]==j]
 print(j,(x[:,4]+2*x[:,5]+x[:,6]).sum()/2)
src=(root/'research030/risk.py').read_text()
exec(src.split('m=F(')[0])
# epsilon <= 2*probability of a bad path, use AM-GM parameter .1
# sqrt(2D eps) <= .1 D+5 eps
for t,n in [(F('.0125'),28),(F('.01'),34),(F('.008'),42),(F('.006'),58),(F('.005'),70),(F('.004'),88),(F('.0035'),100)]:
 exec('d=expup(t)'+src.split('d=expup(t)')[1].split('for n in [212')[0])
 # require 1-rho < t-t^2/2
 limit=(t-t*t/2)/F('1.1')-F('.001843')-F('.04435')**2/8
 print(float(t),n,float(risk(n)),float(limit),float(limit/64))
 assert risk(n)>F('.2')
