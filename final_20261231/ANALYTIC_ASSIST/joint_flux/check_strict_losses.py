"""Static angular remainder checks in rational arithmetic. No integration."""
from fractions import Fraction as F
from itertools import product

def check(t, msg):
    if not t:
        raise ArithmeticError(msg)


def dot(x,y):
    return sum(a*b for a,b in zip(x,y))


for k,n in product([F(-2),F(0),F(1,3),F(3,2)], repeat=2):
    # rational stereographic points Mhat and w in the e1,e2 plane.
    r,t = (1-k*k)/(1+k*k), 2*k/(1+k*k)
    p,q = (1-n*n)/(1+n*n), 2*n/(1+n*n)
    a = r*p+t*q
    # O rotates through twice (angle(w)-angle(M)).
    S = r*q-t*p
    d = -S*S,-a*S
    v = d[0]+r*r-p,d[1]+r*t
    y = 1+p-(r+a)*r,q-(r+a)*t
    check((1+2*p)*(dot(d,d)-r*r+p)==dot(v,v)+p*(dot(y,y)+(r-a)**2)/2, 'identity')
a2=F('.0972')
m=F('1.04')/6
u=F('1.0552')
check(F(3,4)*(9-18*a2)>F('5.43'),'gradient')
check(F('.61425')**2 > m*m+F('12.5')/36 and (u-F('.61425'))**2>2*a2,'upper')
check((m/u)**2>F('.0269'),'static necessary')
for b,B,l,e,p,t in [map(F,z) for z in [
    ('.234','4.16','.09153','.0059','.490291','.5104'),
    ('.15625','8.36','.07480','.0086','.345858','.6550')]]:
    check(l**2>2*a2*b/F('5.43') and ((m-l)/u)**2>e,'pairing')
    check(B*p*p>1 and 1-p+e*p/(2*(1+2*p))>t,'threshold')
print('PASS: exact residual, static floor, two true joint thresholds.')
