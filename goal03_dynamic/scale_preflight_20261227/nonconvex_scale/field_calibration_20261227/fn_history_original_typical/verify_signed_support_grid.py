"""Independent frozen-certificate replay. No numerical optimization or physical sampling."""
from fractions import Fraction as F
from math import isqrt, factorial
from pathlib import Path
import gzip,hashlib,json,sys
sys.set_int_max_str_digits(0)
here=Path(__file__).resolve().parent
base=here.parent/'fn_history_original_band'
form_path=base/'SOURCE_AWARE_FORMS.json'
source_path=here/'SIGNED_SOURCE_ROWS.json.gz'
forms=json.loads(form_path.read_bytes())
src=json.load(gzip.open(source_path,'rt'))
assert forms['matrix_sha256']==json.loads((base/'band144/result.json').read_bytes())['matrix_sha256']=='bbedee846ab87e34bbe8193697d76069101bdce318b42fd3cdae3d01f4ed54ec'
assert forms['source_sha256']==hashlib.sha256(source_path.read_bytes()).hexdigest()
assert forms['source_names'][5:]==src['source_names']==['M','ell','G','S0']
assert [[F(v)for v in row]for row in forms['source_gram']]==[[F(v)for v in row]for row in src['gram']]
assert list(map(F,forms['source_center']))==list(map(F,src['source_center']))
D=[[F(v)for v in row]for row in forms['matrix']]
K=[[F(v)for v in row]for row in forms['inverse_gram']]
G=[[F(v)for v in row]for row in src['gram']]
mu=list(map(F,src['source_center']))
k=F(forms['k']);dm=F(forms['d']); fl=F(forms['floor'])
assert k==F('.357') and dm==F('8.12997567062876') and fl>F(1,8192)
N=10**60
def up_sqrt(x):
    assert x>=0
    a=isqrt((x.numerator*N*N)//x.denominator)
    if F(a*a,N*N)<x:a+=1
    y=F(a,N); assert y*y>=x
    return y
def q(M,u):
    return sum(M[i][j]*x*y for i,x in enumerate(u) for j,y in enumerate(u))
def dot(a,b):return sum(x*y for x,y in zip(a,b))
cost=[F(x)*up_sqrt(1/fl) for x in forms['residual_l2_upper']]
for M in (D,K,G):
    assert all(M[i][j]==M[j][i] for i in range(len(M)) for j in range(len(M)))
# Independent rational formula for finite-gap signed source upper with fixed switch 3/4000.
h=F(1,250); alpha=F('47.974');beta=F('32.948'); t0=F(3,4000)
def exp_iv(x):
    a=sum((-x)**n/F(factorial(n)) for n in range(32))
    assert 0<=x<=1
    return a,a+x**32/F(factorial(32))
def kernel(s):
    l1,u1=exp_iv(alpha*s);l2,u2=exp_iv(beta*s)
    return (l2-u1)/(alpha-beta),(u2-l1)/(alpha-beta)
def integral_bounds(rate,l,r):
    Llo,Lhi=exp_iv(rate*l); Rlo,Rhi=exp_iv(rate*r)
    return (Llo-Rhi)/rate,(Lhi-Rlo)/rate
bu=integral_bounds(beta,0,h);au=integral_bounds(alpha,0,h)
Hhi=(bu[1]-au[0])/(alpha-beta)
bu=integral_bounds(beta,h-t0,h);au=integral_bounds(alpha,h-t0,h)
Dlo=(bu[0]-au[1])/(alpha-beta);Dhi=(bu[1]-au[0])/(alpha-beta)
EE=sum((t0/F(128))*(t0*F(i+1,128))*kernel(h-t0*F(i,128))[1] for i in range(128))
a=kernel(h)[0]/h;b=Dlo/(2*h)
c=(F('565.493')*EE+F('.440748263061116')*(Hhi-Dlo)+(Dhi-Dlo)*F('.106333973769486'))/(2*h)
eps=F('.345526233362120686');tu=F('.000000060485487861462305')/h
rv=[0,a,0,b]
xL=-mu[0]-eps*up_sqrt(G[0][0]);xU=-mu[0]+eps*up_sqrt(G[0][0])
ycenter=-dot(rv,mu)-c
yL=ycenter-eps*up_sqrt(q(G,rv));yU=ycenter+eps*up_sqrt(q(G,rv))
assert xL>0 and yL>0 and 16<=yL/xU and 484>=yU/xL
results=[]
for name in sys.argv[1:]:
    f=json.loads(Path(name).read_bytes());r=f['result'];assert f['forms_sha256']==hashlib.sha256(form_path.read_bytes()).hexdigest()
    rt=F(r['target_ratio']);step=F(r['step']);assert len(r['rows'])==int(F(18)/step)+1
    sc=2*rt*tu; gs=F(1,250)
    slope=up_sqrt(sc/gs)/2; off=up_sqrt(sc*gs)/2
    lows=[]
    for i,row in enumerate(r['rows']):
        t=F(row['t']);assert t==4+i*step
        w=[t,a/t,slope,b/t]
        var=q(G,w);assert var>0
        ball=eps*up_sqrt(var)
        if row['beta'] is None:sup=ball
        else:
            u=list(map(F,row['beta']));assert len(u)==9 and u[0]==1
            lam=u[5]/t;assert u[5:]==[lam*v for v in w]
            z=q(K,u); assert z>=0
            Q=q(D,u)+(up_sqrt(z)+dot(list(map(abs,u)),cost))**2
            coef=dm/var; discr=lam*lam+coef*Q/k
            sup=(-lam+up_sqrt(discr))/(2*coef)
        guard=step/2*(xU+yU/max(F(4),t-step/2)**2)
        margin=-dot(w,mu)-c/t-off-sup-guard
        assert margin==F(row['lower_exact']),'replay mismatch'
        lows.append(margin)
    low=min(lows);assert bool(low>0)==r['passed']
    results.append(dict(file=name,ratio=str(rt),nodes=len(lows),min_lower=float(low),positive=low>0,worst_t=r['rows'][lows.index(low)]['t'],sha256=hashlib.sha256(Path(name).read_bytes()).hexdigest()))
out=dict(scope='independent exact replay of frozen support coefficients; no optimizer, unchanged source and historical matrix',forms_sha256=hashlib.sha256(form_path.read_bytes()).hexdigest(),results=results)
Path('SIGNED_SUPPORT_INDEPENDENT_VERIFY.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))
