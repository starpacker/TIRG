from math import log,cosh
# Symmetric iid exponential family with three outputs, score 0 and +/-1.
import mpmath as mp
mp.mp.dps=50
p=mp.mpf('.6')
c4=16*(p-3*p*p)/24
for g in map(mp.mpf,['.2','.1','.05','.025']):
 P=lambda z:mp.log((1-p+p*mp.cosh((1-2*z)*g*g))/(1-p+p*mp.cosh(g*g)))
 k=-mp.diff(P,0)
 print(float(g),float(16*(P(mp.mpf('.5'))+k/4)/g**8),float(c4))
