from pathlib import Path
from mpmath import iv
root=Path(__file__).resolve().parents[1]
exec((root/'research116/clock.py').read_text())
iv.dps=50
Q=iv.mpf
def conv(v):return Q(v.numerator)/v.denominator
X,Y,B,C=map(conv,[X,Y,B,C])
z=iv.sqrt(Y/X)
m=(iv.exp(2*z)-1)/(iv.exp(2*z)+1)/z
H=X/2-X*X/Y*iv.log((iv.exp(z)+iv.exp(-z))/2)
J=H+X*(1-m)**2*Q('1.02')/8+B+iv.sqrt(X)*C+51*C*C/8
loss=Q('1.036')*(J+64*Q('.000061077'))
print('joint',J,'loss',loss)
s=(root/'research114/risk.py').read_text().split('loss=')[0]
exec(s)
risk(loss,[60,62,64])
