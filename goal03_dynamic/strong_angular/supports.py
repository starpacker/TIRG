"""Joint upper tangent planes for R=2,4,...,14. Run in a separate process."""
from fractions import Fraction as F
from pathlib import Path
from math import ceil,log
import sys,json
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'burn_stein'))
import transfer as tr
assert __debug__
base=json.loads((here.parent/'burn_stein/transfer.json').read_text())
def up(x):
    n=10**25
    return F(ceil(n*x),n)
def propose(p):
    h=2/p
    c=1-h
    rho=float(tr.R)
    alpha=float(tr.alpha)
    best={}
    ts=[F(k,100) for k in [0,5,10,15,20,25,30,35,40,45,50,55,60,65,70,75,80,85,90,95,100,110,120,130,140,150,175,200,225,250,275,300,350,400,500,600,700,900,1100]]
    for t0 in ts[:1] if p==2 else ts:
        a,b=map(float,tr.constants(p,t0))
        t=float(t0)
        for z in [0.,81.]+[10**(i/32) for i in range(-110,61)]:
            f=(1+t*z)**c
            x=.4
            for _ in range(10):x=((a+b*f+rho*x)/(1+alpha*z+x*x/24))**.5
            A=1+(1+h)*x*x/24-c*(a+b*f/(1+t*z))/(x*x)-(1-1/p)*rho/x
            B=alpha-c*b*t*f/((1+t*z)*x*x)
            L=h*x**(p-2)*(a+b*f)+rho*x**(p-1)/p+h*x**(p+2)/24
            if min(A,B)<=1e-7:continue
            a1,b1=log(A/L),log(B/L)
            for i in range(25):
                score=a1+(b1-a1)*i/24
                if i not in best or score>best[i][0]:best[i]=score,t0,round(x*10**9),round(z*10**9)
    return sorted(set((t,F(x,10**9),F(z,10**9)) for _,t,x,z in best.values()))
def support(p,t,x,z):
    assert t>=0 and x>0 and z>=0
    a,b=tr.constants(p,t)
    h=F(2,p)
    c=1-h
    f=tr.c.up((1+t*z)**(p-2),p)
    # Upward rounding of f relaxes both coefficients and the right side.
    assert f**p>=(1+t*z)**(p-2)
    A=1+(1+h)*x*x/24-c*(a+b*f/(1+t*z))/(x*x)-(1-F(1,p))*tr.R/x
    B=tr.alpha-c*b*t*f/((1+t*z)*x*x)
    L=h*x**(p-2)*(a+b*f)+tr.R*x**(p-1)/p+h*x**(p+2)/24
    assert min(A,B,L)>0
    # Store the two positive intercepts; S/X + J/Y <= 1.
    return [str(up(L/A)),str(up(L/B))]
def run():
    assert tr.verify()['margin']==str(tr.alpha)
    data={}
    for p in tr.order:
        if '--propose' in sys.argv:candidates=propose(p)
        else:
            rows=json.loads((here/'supports.json').read_text())[str(p)]
            candidates=[list(map(F,row[:3])) for row in rows]
        data[p]=[list(map(str,row))+support(p,*row) for row in candidates]
    return data
if __name__=='__main__':print(json.dumps(run(),indent=1))
