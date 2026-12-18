"""Frozen H(.55) time projection to A KL, common support and hidden-law obstruction."""
from pathlib import Path
from fractions import Fraction as F
import math,os,sys
for k in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[k]='1'
from mpmath import iv
iv.dps=53
root=Path(__file__).resolve().parents[2]
sys.path[:0]=[str(root/'goal03r3/gibbs_fix'),str(root)]
import honest
from goal03r4_next.a_lower.cone import force
R=iv.mpf
sq=iv.sqrt
def rr(x):
    f=F(x)
    return R(f.numerator)/f.denominator
def show(*x):
    print(*[float(y.b) if hasattr(y,'_mpi_') else y for y in x],flush=True)
D=R('.55')
mix=R('.012635729');odd=R('.011101806');joint=R('.011149356')
tv=R('6.421563e-9')
dstar=R('.00075324060471612')
ia=R('.002344604660616')
a=1/(1-iv.exp(-R('1.37')))
t=R('.30');c=(iv.exp(t)+iv.exp(-t))/2
cred=(iv.exp(t)-iv.exp(-R('1.37')))*tv
def support():
    # Uniform curvature and two anisotropic alternatives.
    B=iv.sqrt((dstar/a-cred)/(c/2))-mix
    C=(1+c)/(2*(3-c))
    T=sq((dstar/a-cred)/C)-mix
    J=sq(dstar/a-cred)-joint
    show('coefficients, allowed mixed norms crude/refined, one-sided weighted norm',C,c/2,T,B,J)
    assert T>R('.02013382') and B>R('.02015030') and J>R('.0125535')
    show('uniform common support at .02 trial upper',a*(c/2*(mix+R('.02'))**2+cred))
    return B
def hidden(B):
    v=R('2.413e-7')*4096
    mu=(R('.1109764')-v/(4*(D-R('.113344'))))/32
    sig=sq(v)/32
    b=D/32
    G=120*mu**2-8*sig**2
    cap=120*b*b
    k=(1-iv.exp(-15*b))/(15*b)
    u=k*G*(1-k*cap/(1-16*b))
    r=sq((16*sig)**2+u)-16*sig
    show('capped gamma mean lower, sd upper, mean pair sum lower, latent norm floor',mu,sig,G,r)
    assert r>R('.0223016') and r>B
def knots():
    a,b=honest.raw(128),honest.raw(512)
    grid={F(0):F(1)}
    for k in range(1200,4001,10):
        x=F(k,10000)
        grid[x]=min(honest.bound(int(u['D'][k-1200]),u['n']) for u in (a,b))
    for k,(p,e) in force.read().items():
        x=F(k,100)
        grid[x]=min(grid.get(x,F(1)),p)
    assert max(grid)==3
    p=1
    out=[]
    for x,u in sorted(grid.items()):
        p=min(p,u)
        out.append((x,p))
    return out
def trial():
    grid=knots()
    # D<=.016*.02^2*123 Q² ; Q is dominated by chi²_123.
    tail=rr(grid[-1][1])**R('.75')*(R('.016')*R('.02')**2*123)**3*sq(sq(R(math.prod(range(123,171,2)))))
    rows=[]
    for j in range(50,251):
        x=F(j,1000)
        within=sum(p*(max(0,z-x)**3-max(0,y-x)**3) for (y,p),(z,_) in zip(grid,grid[1:]))
        cost=rr(within)+tail
        t=rr(x)
        fee=R(16)/27*iv.exp(-t)*cost+4*123*tv+R('1.8e-16')
        avail=sq((ia-fee)/(2*iv.exp(t)))-odd
        rows.append((avail.a,j,fee,cost))
    val,k,fee,cost=max(rows,key=lambda r:r[0])
    show('best t times 1000, old tail, third, total fee, allowed odd norm',k,tail,cost,fee,val)
    for r in ('.015','.019','.020','.021'):
        show('illustrative A at trial norm',r,fee+2*iv.exp(R(k)/1000)*(odd+R(r))**2)
    print('allowed odd norm lower',val)
    assert k==94 and val>R('.02124641') and fee<R('.00004552300')
    assert 2*iv.exp(R('.094'))*(R('.02124641')+odd)**2+R('.00004552300')<ia
if __name__=='__main__':
    assert __debug__
    hidden(support());trial()
