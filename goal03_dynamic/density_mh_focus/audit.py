"""Independent scalar and 15 acceptance word controls without legacy imports."""
from itertools import product
from fractions import Fraction as F
from math import prod
from pathlib import Path
import json
import mpmath as m
m.mp.dps=55
assert __debug__
root=Path(__file__).resolve().parent
receipt=json.loads((root/'checked.json').read_bytes())
iv=lambda x:m.mpf(x.numerator)/x.denominator
J=range(3)
q=(10,19,46)
h=F(1,1000)
a=[1-h*F('.975')*(Q+F('1.67'))for Q in q]
d=[a[i]**4-(a[i-1]*a[(i+1)%3])**4 for i in J]
c=[F('.115'),(-F('.115')*d[0]-F('.92')*d[2])/d[1],F('.92')]
assert min(c)>0 and sum(x*y for x,y in zip(d,c))==0
powr=[sum(k*k for k in v)for v in product(range(-3,4),repeat=3)]
H=sum(F(2,3+18*t)for t in powr if t<=9)
rates=[1-h*(Q+H/2)for Q in q]
factors=[[F(z,1000)for z in row]for row in
 ((827,827,828),(864,861,855),(886,881,868),(890,883,862))]
# Construct a linear form in three initial fields and the twelve accepted-input slots.
def coeff(mask):
    X=[{(-1,i):F(1)}for i in J]
    for t,r in enumerate(mask):
        if r:
            for i in J:
                X[i]={k:u*rates[i]for k,u in X[i].items()}
                X[i][t,i]=F(1)
    v={}
    for i in J:
        j,k=i-1,(i+1)%3
        for A in ({(-1,i):1},):
            for sign,W1,W2,W3 in ((1,X[i],{(-1,j%3):1},{(-1,k):1}),(-1,A,X[j],X[k])):
                for (a,u),(b,w),(e,z) in product(W1.items(),W2.items(),W3.items()):
                    pat=tuple(sorted((a,b,e)))
                    v[pat]=v.get(pat,F(0))+sign*c[i]*u*w*z
    return {tuple(t for t in k if t[0]>=0):x for k,x in v.items()if x and any(t[0]>=0 for t in k)}
basis={k:factors[t][j]*v for k,v in coeff([1]*4).items()if len(k)==1 for t,j in k}
R=F('.4104789020799626')
E=[F(0)]*6
for mask in product(range(2),repeat=4):
    word=coeff(mask)
    for key,v in basis.items():
        if mask[key[0][0]]:word[key]-=v
    for key,w in word.items():
        index={i for _,i in key}
        i=next(iter(index if len(index)==1 else set(J)-index))
        E[i+(len(key)-1)*3]+=w*w*(2*h)**len(key)*R**(4-sum(mask))/prod(q[j] for j in J if j not in index)
f=lambda x:m.exp(-x*x/2)/m.sqrt(2*m.pi)
# Independent integrals of the one-dimensional adversarial gain, not a grid proof.
def exact(t):
    for s in (m.mpf(1)/100,t/2,t,2*t,10*t):
        g=m.quad(lambda x:f(x)*(s*s-(s+x)**2),[-2*s,0])
        slope=m.diff(lambda y:2*f(0)*m.sqrt(y)-m.erf(m.sqrt(2*y))/2,t*t)
        offset=m.mpf('.5')+t*(f(0)+f(2*t))+f(2*t)/(2*t)
        assert 1+g<=slope*s*s+max(1,offset)
    return 1+slope,max(1,offset)
prices=[exact(m.mpf(z))for z in ('1.21','1.4','1.83')]
gains=[prod(a for a,b in prices)]+[e*prod(u for u,v in prices[j+1:])for j,(d,e)in enumerate(prices)]
M=[sum(gains[t]*iv(basis[(t,i),]**2*2*h*q[i]/prod(q))for t in range(4))for i in J]
E=list(map(iv,E))
Q=[iv(F('1.348'))*x+iv(1+1/F('.348'))*y for x,y in zip(M+[0]*3,E)]
for name,Z in (('M',M),('correction',E),('majorant',Q)):
    d=max(abs(x-m.mpf(y))for x,y in zip(Z,receipt[name]))
    print(name,'maximum absolute error',m.nstr(d,6))
    assert d<m.mpf('5e-20')
A,B=map(m.mpf,('2.03103100518E-8','0.002343757453728'))
w=m.log(B/A)+2*m.log(m.mpf('.005742588387861')/m.mpf(receipt['B_lower']))
print('log width from stored lower',m.nstr(w,16))
assert w<=m.mpf(receipt['W_upper'])
qt=m.mpf('9.0156193733e-6')**2/(m.mpf('3.671213586e-6')+m.mpf('3.222704e-7')+m.mpf('.48')**2*m.mpf('4.72e-12'))
ideal=2*sum(qt**j/(2*j-1) for j in range(1,6))
print('fixed others, omit full passive-to-even transfer',m.nstr(m.log(B/A)+2*m.log(m.mpf('.005742588387861')/ideal),14))
