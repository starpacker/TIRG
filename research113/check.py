from mpmath import iv
from pathlib import Path
import numpy as np
iv.dps=40
R=iv.mpf
d=R('.0147');z=R('2.2')
v=np.load(Path(__file__).resolve().parents[1]/'out/steady/anchor.npz')['var'][0]
assert v<.00075
a=iv.exp(z)
h=d*(1-2*iv.sqrt(a)/(1+a))
kl=d*z*(a-1)/(a+1)
err=5*iv.exp(-R('.2')**2/R('.00075'))
p=d*a/(1+a)-err
q=d/(1+a)+err
lo=(p-q)*iv.log(p/q)
print('h kl decode error lower',h,kl,err,lo)
assert h<R('.005960') and kl<R('.027560') and lo>R('.02588')
for n in [8,96,192]:
 print(n,(1-d)**n,(1-d)**n-R('.04'))
