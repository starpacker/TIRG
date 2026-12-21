"""Two simultaneous translated norm bounds on the same stationary defect."""
from fractions import Fraction as F
from math import isqrt,ceil
from pathlib import Path
import sys,json
root=Path(__file__).resolve().parent
def read(s):return json.loads((root.parent/(s+'.json')).read_bytes())
def up(x):
    assert x>=0
    n=ceil(x*10**16)
    return str(n//10**16)+'.'+str(n%10**16).zfill(16)
def rt(x,high=True):
    assert x>=0
    n=isqrt((x*10**40)//1)
    return F(n+int(high and n*n<10**40*x),10**20)
orig=read('density_full_drift/enclosed')['dual']
cost=list(map(F,orig['inputs']))
Q=list(map(F,(30,50,100,200)))
cam=read('density_mark_center/camera')
checked=read('density_mark_center/camera_checked')
b0=F('43.27802432937124')
k0=b0/144;ell0=1-F('.632310375')-k0
k1=F(cam['k']);ell1=1-F('.6075')-k1
assert k1==F('106.019363906016475')/288
assert F(cam['alpha'])==ell1/k1 and F(cam['weight'])==F('1.35')
p=F('.675')/ell1
v,l,t,s=map(lambda x:F(x,10**10),orig['params'])
C0=(F(orig['direct'])+F(orig['inverse']))/(4*k0*ell0)
B=F(checked['N_camera'])
C1=p*B
A0=read('density_adjoint4/fixed')['hist']
def center_bounds(l=l,t=t):
    out=[]
    for n in range(6,11):
        pair=[]
        for j,src in enumerate((A0,cam['hist'])):
            row={}
            for shell,lo,hi in src.get(str(n),[]):
                assert shell not in row and 0<=lo<=hi
                freq=F(1487*n,500)+9*shell
                assert freq>0 and freq!=144
                if freq>144:
                    k,ell=((k0,ell0),(k1,ell1))[j]
                    a=(1+t if not j else 1)/(2*((k+ell)*freq-144*k))
                    mult=a*a*freq
                else:mult=l*l/(4*ell0**2*freq)if not j else F()
                row[shell]=[rt(mult*lo/10**24,False),rt(mult*hi/10**24)]
            pair.append(row)
        out.append([(pair[0].get(i,(F(),F())),pair[1].get(i,(F(),F())))for i in sorted(set(pair[0])|set(pair[1]))])
    return out
def eval_bound(rows,q,theta,N=cost,r0=C0,r1=C1,p=p):
    assert theta>0 and theta<=1 and q>=0 and min(N)>=0 and len(N)==len(rows)
    gap=F();shift=F()
    for t0,items in zip(N,rows):
        m=F()
        for (a,b),(c,d)in items:
            gap+=max(F(),a-d,c-b)**2
            m+=((1-theta)*b+theta*d)**2
        shift+=t0*rt(m)
    available=(1-theta)*r0+theta*r1-theta*(1-theta)*gap
    common=rt(available*(sum(v*v for v in N)+q/(theta*p)))
    return shift+common,dict(offset=up(shift),gap_lower_rounded_up_for_display=up(gap),
                        common=up(common),radius2=up(available),total=up(shift+common))
def price(q,n=cost):
    rows=center_bounds()
    l0=1;u0=10**8
    def at(x):return eval_bound(rows,F(q),F(x,10**8),list(map(F,n)))
    while u0-l0>10:
        a=(2*l0+u0)//3;b=(l0+2*u0)//3
        if at(a)[0]<at(b)[0]:u0=b
        else:l0=a
    best=min(range(l0,u0+1),key=lambda t:at(t)[0])
    return at(best)[0],dict(theta=best,**at(best)[1])
def main():
    result=dict(first=up(C0),second=up(C1),penalty=up(p),theta_grid=10**8,prices={})
    for q in Q:
        x,record=price(q)
        old=F(orig['total'])+rt(q*B)
        assert x<old
        result['prices'][str(q)]=dict(separate=up(old),**record)
    return result
if __name__=='__main__':
    m=main()
    print(json.dumps(m,indent=1))
    path=root/'checked.json'
    if '--write'in sys.argv:
        with path.open('x',encoding='ascii')as h:json.dump(m,h,indent=1);h.write('\n')
    else:assert m==json.loads(path.read_bytes())
