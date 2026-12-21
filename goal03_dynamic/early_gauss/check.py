"""Reprice the signed component with no transverse displacement."""
from orbit import run as orbit, M,F,prod
from pathlib import Path
from math import comb,ceil
import json

assert __debug__
here=Path(__file__).resolve().parent
load=lambda x:json.loads((here.parent/(x+'.json')).read_bytes())
mov=load('u_project/checked')['order']
forward=load('mark_drift/forward')
old=load('early_ibp/checked')

def out(x):return format_decimal(ceil(F(x)*10**22))
def format_decimal(y):
    return ('-' if y<0 else '')+str(abs(y)//10**22)+'.'+str(abs(y)%10**22).zfill(22)
def up(x,p=F(1,2)):
    x,p=F(x),F(p)
    assert x>=0 and p>=0
    if p==0:return F(1)
    a,b=p.numerator,p.denominator
    y=ceil(float(x)**float(p)*10**26)
    while y**b*x.denominator**a<x.numerator**a*10**(26*b):
        y+=max(1,y//10**14)
    return F(y,10**26)
def moment(n):
    assert n>=0
    return F() if n%2 else prod(range(1,n,2))/M**(n//2)
def norm(k,inv):
    if k==0:return F(1)
    assert inv>0
    t=F(k,2)/inv
    a=int(t)
    return up(moment(2*a),inv*(a+1-t))*up(moment(2*a+2),inv*(t-a))
def gram(k,m,g):
    return sum(comb(6+i,m)*comb(6+j,m)*g[i][j]*moment(12+i+j-2*m-2*k)
               for i in range(3) for j in range(3) if min(6+i,6+j)>=m)

def estimate(m,g):
    candidates=[]
    for r in range(2,15,2):
        if r<=m:continue
        p=F(r,r-m)
        cost=F(mov[str(r)]['W0_root'])**m if m else F(1)
        # No optimization by unverified floats. Every candidate is an upper.
        if p<=2:
            for k in range(max(6-m,0)+1):
                inv=1/p-F(1,2)
                if not inv and k:continue
                candidates.append((cost*up(gram(k,m,g))*norm(k,inv),r,k))
            t=sum(comb(6+i,m)*up(g[i][i])*norm(6+i-m,1/p)
                  for i in range(3) if 6+i>=m)
            candidates.append((cost*t,r,'separate'))
        elif m==8:
            # T2=-A/2. The exact normalized fourth moment of A is 31/4.
            # Conditional on a,d it is Gaussian with random variance ∝ B.
            # Six Exp² and three independent Exp shared along 6 edges give
            # E B²=6*24*6+2*(3*4*6+12*4*5)=1488, E B=24.
            if p<=4:
                ratio=F(3*1488,24**2)
                candidates.append((cost*up(g[2][2])*up(ratio,F(1,2)-1/p),r,'fourth'))
    return min(candidates,key=lambda a:a[0])

def calc(slot,a,k):
    mean,g,pairs=orbit(slot)
    ref=forward[str(k)]
    center=mean[0]*moment(6)
    assert center==F(ref['leading_gaussian'])
    c=[estimate(m,g) for m in range(9)]
    assert abs(center)<=c[0][0]
    radius=sum(v for v,r,t in c[1:])+c[0][0]/2
    transverse=sum(F(row['upper']) for row in ref['groups'].values())
    ref6=F(old[a]['coefficients'][3][-1])
    former=ref6-transverse
    assert former>radius+abs(center)/2
    powers=list(map(F,old[a]['U_powers']))
    rest=sum(map(F,old[a]['coefficients'][3][:-1]))
    powers[3]=transverse+rest+radius
    rows=[]
    for row in old[a]['rows']:
        h=F(row['lag'])
        cost=sum(comb(3,j)*h**(3-j)*powers[j]*prod(F('30.41')+4*t for t in range(j,3))
                 for j in range(4))
        gradient=F(row['gradient_twice'])
        total=cost+gradient+abs(center)/2
        assert total<F(row['total'])
        rows.append(dict(lag=str(h),force_radius=out(cost),force_abs=out(cost+abs(center)/2),
                         gradient_twice=out(gradient),radius=out(cost+gradient),total=out(total)))
    return dict(gram=[[str(v) for v in r] for r in g],pairs=pairs,mean=list(map(str,mean)),
                pure_center=str(center),force_center=str(center/2),
                displacement=[dict(m=m,upper=out(v),r=r,k=t) for m,(v,r,t) in enumerate(c)],
                transverse=out(transverse),no_transverse_abs=out(radius+abs(center)/2),
                former=out(former),rows=rows)

def run():
    return {a:calc(s,a,k) for s,a,k in zip((0,1,3),'adc',(9,18,45))}
if __name__=='__main__':
    print(json.dumps(run(),indent=2))
