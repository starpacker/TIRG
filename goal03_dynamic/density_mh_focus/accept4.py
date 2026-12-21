"""Passive MH pulse inertia, exact input-grid proof with mpmath.iv; no new samples."""
from pathlib import Path
from itertools import combinations
from math import comb
import json,sys
place=Path(__file__).resolve().parent
history=place.parents[1]/'goal03r4_next'
sys.path.insert(0,str(history/'b_noise'))
from orbit import iv,R,s,mass,J,components,W
import tails
from edge import calibrated

iv.dps=45
def line(t):
    z=R(t)
    assert z>1
    ga=1/s(2*iv.pi)
    exp=iv.exp(-2*z*z)
    # Mills upper at 2z. Zero also checked by positivity of intercept.
    p=ga*(1-exp)/z
    c=max(R(1),(R('.5')+ga*(z*(1+exp)+exp/(2*z))).b)
    return p,c

factor=((827,827,828),(864,861,855),(886,881,868),(890,883,862))
def good(r):
    al=mass.alpha
    coeff=lambda i,m,j: mass.D(i,m)*al[i]**j
    b=[[R(d)*coeff(i,4,3-n)/1000 for i,d in enumerate(row)]for n,row in enumerate(factor)]
    weights=[2*mass.h/R(mass.q[i-1]*mass.q[(i+1)%3])for i in J]
    M=[v*v for v in b[0]]
    for x,row in zip(['1.21','1.40','1.83'],b[1:]):
        p,c=line(x)
        M=[(1+p)*g+c*u*u for g,u in zip(M,row)]
    M=[t*g for t,g in zip(weights,M)]
    delta=[R(0)for _ in range(6)]
    for m in range(1,5):
        for accepted in combinations(range(4),m):
            prob=r**(4-m)
            for i,t in enumerate(weights):
                delta[i]+=t*prob*sum((coeff(i,m,m-1-j)-b[n][i])**2 for j,n in enumerate(accepted))
                delta[i+3]+=prob*mass.rows(m)[i+3]
    v=R('.348')
    G=[(1+v)*x+(1+1/v)*y for x,y in zip(M+[0]*3,delta)]
    price=s(components(G)[2])
    return price.b,M,delta,G

def out(x,sgn=1):
    # charge 1e-22 absolute grid
    n=int(float(x.mid)*10**22)
    n+=sgn*(10+abs(n)//10**15)
    while sgn*(R(n)/10**22-x).a<=0:n+=sgn
    return str(n)+'e-22'

def compute():
    r,p=calibrated('5.9',295)
    hit=s(4*p*sum(comb(4,k)*mass.eighth(mass.rows(k))for k in range(1,5)))
    cov,M,E,G=good(r)
    rem=tails.addenda(r,4*p,False)
    g=(s(cov+s(hit))+rem)**2
    f=R('3.818418e-5')
    ell=(1+s(R(2)))*s(f*f+g*g)/8
    tab=json.loads((history/'fifth_bounds.json').read_bytes())['joint']
    A,B=map(tab['channels'].get,['A','B'])
    mu=R(B['trial']['observable_mean_lower'])
    assert mu>0 and R(B['trial']['clip'])==R('.48')
    # B: proof at goal03r4_next/b_time/b_mass.py. Center square before transfer.
    m=R('3.671213586e-6')
    v=R('.109208279')
    extra=R('3.222704e-7')
    assert (1+v*v)*m*m<ell*ell
    paid=m+v*s(ell*ell-m*m)+extra+R('.48')**2*R('4.72e-12')
    assert mu*R('.48')<paid<R(B['trial']['observable_second_upper'])
    qt=mu**2/paid
    low=2*sum(qt**j/(2*j-1) for j in range(1,6))
    width=iv.log(R(A['I'][1])/R(A['I'][0]))+2*iv.log(R(B['I'][1])/low)
    increase=2*iv.log(low/R(B['I'][0]))
    result=dict(M=list(map(out,M)),correction=list(map(out,E)),majorant=list(map(out,G)),
                passive_main=out(cov),bad=out(s(hit)),extra=out(rem),conditional=out(g),
                ell=out(ell),B_second=out(paid),B_lower=out(low,-1),
                W_upper=out(width),delta_W_lower=out(increase,-1),
                inherited_failure_union=tab['failure_union_upper'])
    W.M.rebase.guard()
    return result
if __name__=='__main__':
    assert __debug__
    data=compute()
    path=place/'checked.json'
    if '--store'in sys.argv:
        with path.open('x')as f:json.dump(data,f,indent=2);f.write('\n')
    else:assert json.loads(path.read_bytes())==data
    print(data)
