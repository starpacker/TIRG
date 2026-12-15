"""Original five-frame law only. Independent scalar option prices and JS transfer."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
from pathlib import Path
import csv,sys,json,math
from functools import lru_cache
import numpy as np
from scipy.special import ndtr
from mpmath import iv
home=Path(__file__).resolve().parent
repo=home.parents[1]
with open(repo/'research338/excess.csv') as f:
    EX={int(i):int(x) for i,x in csv.reader(f)}
iv.dps=70
R=iv.mpf
root=iv.sqrt
exp=iv.exp
log=iv.log
def up(x):return math.nextafter(float(x.b),math.inf)
def lo(x):return math.nextafter(float(x.a),-math.inf)

def select():
    # Proposal parameters never enter the certificate without a second interval check.
    idx=np.array(list(EX))
    action=idx[:,None]*.00064
    err=np.array(list(EX.values()),float)[:,None]*1.e-36
    grid=np.arange(60,801,10)
    A=grid[None,:]/100.
    v=np.sqrt(2*action)
    a=np.log(-A*np.expm1(-1/A))
    b=a+1/A
    ins=np.r_[np.arange(290,600,5),np.arange(600,1000,10),
              np.arange(1000,1600,25),np.arange(1600,2400,50),np.arange(2400,4001,100)]
    def F(x):return x*ndtr(-x)-np.exp(-x*x/2)/np.sqrt(2*np.pi)
    out=[]
    for i in ins:
        s=i/100
        t=np.exp(s/2-action)
        x=s/(2*v)
        def G(u):
            z=x+u/v
            w=x-u/v
            return (-np.exp(-u)*(ndtr(v-z)-np.exp(s)*ndtr(-v-w))
                    -t*(ndtr(-w)-ndtr(-z)+v*(F(w)+F(z))))
        y=A*(G(b)-G(a)+2*t*err)
        j,k=np.unravel_index(y.argmin(),y.shape)
        out.append((int(i),int(idx[j]),int(grid[k])))
    return out

def tail(x):
    # Standard normal survival. Symmetry, alternating Taylor or Mills bracketing.
    if x<0:return 1-tail(-x)
    if x<R(4):
        term=x
        total=term
        for j in range(1,90):
            term*=-x*x/(2*j)
            total+=term/(2*j+1)
        extra=-term*x*x/(180*181)
        return R('.5')-R([total.a,(total+extra).b])/root(2*iv.pi)
    def cf(n):
        f=R(0)
        for j in range(n,0,-1):f=j/(x+f)
        return 1/(x+f)
    return exp(-x*x/2)/root(2*iv.pi)*R([cf(81).a,cf(80).b])

def option(i,j,k):
    s=R(i)/100
    l=R(j)*R('.00064')
    A=R(k)/100
    ex=R(EX[j])/10**36
    v=root(2*l)
    t=exp(s/2-l)
    a=log(A*(1-exp(-1/A)))
    b=a+1/A
    def G(u):
        z=(s/2+u)/v
        w=(s/2-u)/v
        def F(x):return x*tail(x)-exp(-x*x/2)/root(2*iv.pi)
        return (-exp(-u)*(tail(z-v)-exp(s)*tail(w+v))
                -t*(tail(w)-tail(z)+v*(F(w)+F(z))))
    main=A*(G(b)-G(a))
    cost=2*A*t*ex
    assert main>0 and cost>0
    return s,main+cost,main,cost

def extreme():
    # 03R.17 single-sign call extension to infinity.
    p=exp(14)*root(2*R('4.259e-51'))
    e=R('24.4')*p+R('1e-9')
    z=49/root(28)
    exact=R('1.5')*(e+root(2*p*e)+root(28)*exp(-z*z/2)/(root(2*iv.pi)*(1+z*z)))+3*e+exp(-50)/2
    assert exact<R('1e-8')
    return R('1e-8')

def primitive(s,kind):
    if kind=='KL':
        return s-exp(-s),exp(s)+s
    if kind=='JS':
        return -log(1+exp(-s)),log(1+exp(s))
    return -exp(-s/2),exp(s/2)

def integrals(points,kind):
    # H is convex as a function of exp(s). Use a chord, not a step estimate.
    x,z=points[-1]
    total=z*(primitive(R('161.5'),kind)[0]-primitive(x,kind)[0])
    out=[total]
    for (x,h),(y,g) in zip(points[-2::-1],points[:0:-1]):
        p,q=primitive(x,kind)
        u,v=primitive(y,kind)
        total+=h*(u-p)+(g-h)*((v-q)-exp(x)*(u-p))/(exp(y)-exp(x))
        out.append(total)
    return out[::-1]

def profiles(points):
    extra=extreme()
    T=integrals(points,'KL')
    result={}
    for kind in ('JS','affinity'):
        base=integrals(points,kind)
        lines={}
        for (x,h),k,b in zip(points,T,base):
            if x>6:break
            q=exp(-x)
            if kind=='JS':
                a=log(2/(1+q))
                cost=(1+q)*a-x*q
                grad=q*(x-a)
                ratio=(1+q)**2/q
            else:
                cost=(1-root(q))**2
                grad=root(q)*(1-root(q))
                ratio=2*(1+q)/root(q)
            C=x*(1-q)/cost
            kink=1-q+x*q-C*grad
            assert kink>0 and ratio>C and C>4
            intercept=kink*h+k-C*b+extra
            lines[round(100*float(x.mid))]=(C,intercept)
        result[kind]=lines
    return result

def envelope(lines,m):
    a=min(lines,key=lambda i:up(lines[i][0]*m+lines[i][1]))
    C,b=lines[a]
    return dict(s=a/100,coefficient=up(C),offset=up(b),upper=up(C*m+b))

def quartet_constants():
    for x,b in (('.45','4.3'),('.90','5.37')):
        z=R(x)
        K=z*log((1+z)/(1-z))
        phi=(K+log(1-z*z))/2
        assert K<R(b)*phi
        if x=='.90':assert phi>R('.49')
    assert R('.988')/8-R(1)/12>R('.04')
    assert R('.489')*R('.90')-R('.511')*R('.09')>root(R('.15'))
    for x,b in (('.09','4.3'),('.45','5.37')):
        assert R('.489')*(1-R(b)/R('5.49'))*R(x)**2/2>R('.000225')
    assert R('.006')*R('.05')**2/(1-R('.012'))<R('.00004')*R('.49')

def quartet(lines,s):
    # The four-posterior inequality, with a small coefficient reserve at the pole.
    valid={i:(c/R('.99996'),b) for i,(c,b) in lines.items() if c>R('5.49')}
    return envelope(valid,R(s)+R('.988')*R('.00185556'))

def run(params):
    from short import short
    iv.dps=70
    lower=short()
    EX.update(lower)
    grid=select()
    assert all(i<j for (i,_,_),(j,_,_) in zip(grid,grid[1:]))
    prices=[option(*row) for row in grid]
    points=[(s,p) for s,p,_,_ in prices]
    lines=profiles(points)
    quartet_constants()
    # Fixed-sign bound. JS relation uses the drive-averaged B movie only.
    aff=envelope(lines['affinity'],R('.02822'))
    js={s:envelope(lines['JS'],R(s)+R('.00185556')) for s in params}
    joint={s:quartet(lines['JS'],s) for s in params}
    return dict(fixed_affinity=aff,information=js,quartet=joint,extra_clocks=lower,
        grid=[dict(i=i,j=j,k=k,H=up(y),normal=up(z),excess=up(e))
              for (i,j,k),(_,y,z,e) in zip(grid,prices)],
        js_lines={str(i):[up(a),up(b)] for i,(a,b) in lines['JS'].items()})
if __name__=='__main__':
    params=['.010','.013','.015','.017','.020','.025']+sys.argv[1:]
    print(json.dumps(run(params),indent=2))
