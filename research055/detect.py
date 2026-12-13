from pathlib import Path
from fractions import Fraction as F
import math
root=Path(__file__).resolve().parents[1]
src=(root/'research030/risk.py').read_text()
exec(src.split('m=F(')[0])
lam=F('.358')
assert sum(F(4,3)**i/math.factorial(i) for i in range(16))>1+1/lam
loss=(1+lam)*(F('.001843')+F('.04435')**2/8+64*F('.000061049'))
print('loss',float(loss))
t=F('.00818')
assert (1-loss)*(1+t+t*t/2)>1
exec('d=expup(t)'+src.split('d=expup(t)')[1].split('for n in [212')[0])
for n in [42,44]:
 print(n,float(risk(n)))
 if n==42:assert risk(n)>F('.2')
