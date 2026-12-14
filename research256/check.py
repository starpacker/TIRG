from pathlib import Path
import json
import numpy as np
from decimal import Decimal as D,getcontext
from mpmath import iv
getcontext().prec=46
iv.dps=30
R=iv.mpf
L=R('3.34');g=R('.72');cap=R('.403')
for zz,s in [(R('.601'),R(31)/32),(R('.528'),R(4)/5)]:
 assert zz*L*(1+(2*L/(1-iv.exp(-L)))**(-s))<g*8*cap
print(R('.226')*L/R('2.521'),g*cap)
root=Path(__file__).resolve().parents[1]
import sys
sys.path.insert(0,str(root/'research162'))
from cover import data,compute
x=data()
print(compute(x,.42)[2].max())
assert compute(x,.42)[2].max()<.2099
assert R('.21')*L/R('2.521')<g*cap
z=R('4.4')
tail=iv.exp(-z*z/2)/iv.sqrt(2*iv.pi)/z
bound=((R('.226')-R('.21'))*tail+R('131e-9'))*L/R('2.521')+2*L*R('4e-9')
print(bound)
assert bound<R('322e-9')
s=(root/'research204/verify.py').read_text().split('u=-np.expm1')[0]
s=s.replace('2.4*value','(1/.403)*value').replace(' log+=np.log(z).sum()', ' records.extend(z[r<s])')
products=[]
for wide in (False,True):
 code=s
 if wide:
  code=code.replace(' d=load(204)',""" w=load(199)
 jx=w['rows']
 assert np.array_equal(jx,np.flatnonzero(r<s))
 v[jx]=np.minimum(v[jx],(1/.403)*value(w['vals']))
 d=load(204)""")
 records=[]
 exec(code,dict(records=records,__file__=__file__))
 assert len(records)==83397 and min(records)>0
 products.append(sum(D(float(y)).ln() for y in records))
print(products)
e=(products[0].exp()+products[1].exp())/2
U=D('.403')*(1-((e*D('.003')).ln()/393216).exp())
print(U)
