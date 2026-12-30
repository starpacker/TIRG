"""Exact rational certificate from upstream original actual finite-R conditional bounds."""
from fractions import Fraction as F
import json
L=F('.000011508098131048195')
M=F('.000005221195113619266')
Mi=F('.000005896986652412391')
U=F('.000050166841455940633973')
N=tuple(map(F,('.000000274204671912634','.000000004574258800880','.000000000022736571934')))
C=U/(4-U)
def dump(x):return {'exact':str(x),'display':float(x)}
rows=[]
for tt,vv in [('1','.0098'),('1.05','.0074'),('1.10','.0050'),('1.15','.0026'),('1.20','.00028')]:
 t,v=F(tt),F(vv)
 Mt=M+sum((t**(i+1)-1)*n for i,n in enumerate(N))
 Mit=Mi+sum((t**(i+1)-1)*n for i,n in enumerate(N))
 den=Mt+v*(Mit-Mt)
 Lsq=(1-v)*L**2
 k=2*Lsq/den
 c=Lsq/(2*den)
 critk=(2*L**2-U*Mt)/(2*L**2+U*(Mi-M))
 critc=(L**2-2*C*Mt)/(L**2+2*C*(Mi-M))
 assert v<critk and v<critc and k>U and c>C
 rows.append({'t':str(t),'v':str(v),'KL_gap':dump(k-U),'Chernoff_gap':dump(c-C),
 'KL_lower_B':dump(k),'Chernoff_lower_B':dump(c),'v_threshold_KL':dump(critk),'v_threshold_Chernoff':dump(critc)})
print(json.dumps({'scope':'original actual stationary R3 fixed h,g same-box conditional certificates; theoretical data processing with Gaussian noise added and common per-mode wrapped Gaussian phase jitter; no change to original detector or new data','rows':rows,'A_KL_upper':dump(U),'A_Chernoff_upper':dump(C)},indent=2))
