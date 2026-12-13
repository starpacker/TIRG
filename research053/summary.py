import numpy as np
from pathlib import Path
from decimal import Decimal as D,getcontext
getcontext().prec=50
here=Path(__file__).resolve().parent
scores=[]
for j in range(96):
 d=np.load(here/('block%03d.npz'%j))
 scores.extend(d['score'])
a=D('.9')
L=sum((1-a*D(float(z))).ln() for z in scores)
U=(1-((L-D(100).ln())/393216).exp())/a
F=U*8/3
loss=D('1.5')*(D('.001843')+D('.04435')**2/8+64*F)
print('selected',len(scores),'max',max(scores),'mean',sum(scores)/393216)
print('log',L,'U',U,'F',F,'loss',loss,'t',-(1-loss).ln())
from fractions import Fraction
src=(here.parent/'research030/risk.py').read_text()
exec(src.split('m=F(')[0])
t=F(int((-(1-loss).ln()*1000000))+1,1000000)
exec('d=expup(t)'+src.split('d=expup(t)')[1].split('for n in [212')[0])
for n in range(24,90,2):
 p=risk(n)
 if p<F('.21'):print(float(t),n,float(p))
 if p<F('.2'):break
