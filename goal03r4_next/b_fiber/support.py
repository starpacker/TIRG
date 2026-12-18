"""Adaptive direction support for the joint B-camera posterior.
Uses the corrected shared integer box engine with a distinct choice of witnesses.
"""
from pathlib import Path
from functools import lru_cache
from fractions import Fraction as Q
import sys,json
here=Path(__file__).resolve().parent
base=here.parent
sys.path.insert(0,str(base/'joint_fiber'))
import enclose as cover
iv=cover.iv;R=iv.mpf;exp=iv.exp;log=iv.log
N=cover.N;A=cover.A;lam=cover.L
minv=cover.minv;maxv=cover.maxv
sqrt=iv.sqrt
d=R('3.01');b=R('4.59');omega=R('1.22')
tau=R('.30');L=R('1.37')
def check():
    t=R('1.74')
    assert log((lam+cover.V*exp(t))/A)>tau
    assert L>tau>0
    assert cover.ec>60 and cover.ec<61
    x=R('.125')
    k=x*cover.odd(x)/cover.phi(x)
    r=R('.05')
    assert 2*r/(1-r)<x
    assert k<b and k*cover.phi(r)/(r*r)<d*A/2
    print('small cell K/phi upper',float(k.b))
@lru_cache(None)
def local(i,j,sign):
    r=R(i)/N
    h=cover.qterm(sign*i,j)
    G=minv(minv(h,1-r)*exp(tau),sqrt(1-r*r))
    u=minv(L,log((1+r)/G))
    v=minv(L,log((1-r)/G))
    # H_i+lambda=A exp(-u_i).  The unattenuated legs have exponents z,-z.
    z=maxv(R(0),-v)
    H1=A*exp(-u)-lam;H2=A*exp(-v)-lam
    # u>=z, u<=L, v>=-z and v<=L; l_1+l_2=u+v.
    return cover.down(d*(1-H1)/2),cover.down(d*(1-H2)/2),cover.up(d*A*exp(tau)*(u+v)/2)
def run():
    check()
    cover.d=d;cover.b=b;cover.omega=omega;cover.limit=L;cover.tau=tau
    cover.local=local
    cover.tangent.cache_clear();cover.mtail.cache_clear()
    from itertools import product
    from collections import Counter
    stack=[((0,0,0),(N,N,N),0)]
    count=Counter()
    while stack:
        low,hi,j=stack.pop()
        if max(hi)*20<=N or box(low,hi):
            count[j]+=1
            continue
        assert j<18,(j,low,hi)
        middle=tuple((x+y)//2 for x,y in zip(low,hi))
        for mask in product((0,1),repeat=3):
            stack.append((tuple(middle[k] if q else low[k] for k,q in enumerate(mask)),
                          tuple(hi[k] if q else middle[k] for k,q in enumerate(mask)),j+1))
    assert sum(Q(x,8**j) for j,x in count.items())==1
    print('full cube',sorted(count.items()),'leaves',sum(count.values()))
def box(low,hi):
    # Integer comparisons in units S*N^2 throughout. Three common choices per sign.
    from itertools import product
    S=cover.S
    i,j,k=[(x+y)//2 for x,y in zip(low,hi)]
    left=local(i,j,1);right=local(i,k,-1)
    tails=cover.mtail(low[0],hi[0])
    ok=[[True,True,True],[True,True,True]]
    for r,y,z in product(*zip(low,hi)):
        m=N+r;n=N-r
        cy,gy=cover.tangent(y,j)
        cz,gz=cover.tangent(z,k)
        rest=tails[int(r!=low[0])]*N**2+(m*cy+n*cz)*N
        def half(test,factor):
            p,q,l=test
            return (p*m+q*n)*N-(l*factor*N+S-1)//S
        a=half(left,m*gy);f=half(right,n*gz)
        # Try the stronger matched deficit, either leg or their equal average.
        for h,sgn in enumerate((-1,1)):
            target=cover.left(r,y,z,sgn)-rest
            for q,x in enumerate((a,f,(a+f)//2)):
                if x<target:ok[h][q]=False
            if not any(ok[h]):return False
    return True
def price():
    def rat(x):
        t=Q(x);return R(t.numerator)/t.denominator
    first=json.loads((base/'first_bounds.json').read_text('utf8'))
    joint=json.loads((base/'joint_fiber'/'price.json').read_text('utf8'))
    old=json.loads((base.parent/'goal03r3/CERTIFICATE.json').read_text('utf8'),parse_float=str)
    assert Q(joint['c'])==Q('4.1') and Q(joint['tau'])==Q('.3')
    D=rat(first['Dv_upper'])
    clock=rat(joint['S_upper'])
    fee=rat(old['certified_inputs']['A_log_tail_upper'])
    tail=rat(joint['components']['fixed_tail'])
    print('D charge, clock charge, mixture tail, fixed tail',*[float(v.b) for v in (d*D,2*d*A*L*clock,omega*fee,tail)])
    for key in ('certified_inputs','without_extra_fifth_column_assumption'):
        kappa=rat(old[key]['B_drive_information_upper'])
        total=d*(D+2*A*L*clock)+b*kappa+omega*fee+tail
        print(key,'kappa, upper',float(kappa.b),total.b)
if __name__=='__main__':
    assert __debug__
    run()
    price()
