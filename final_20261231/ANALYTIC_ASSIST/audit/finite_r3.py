"""Read-only finite-N Bayes comparison for independent R3 stationary movies."""
from collections import defaultdict
from functools import lru_cache
from math import factorial, prod
from audit_r3 import Q, root, read, verify, require, repo_root

def up(x,grid=10**25):
    z = Q(x)*grid
    return Q(-(-z.numerator//z.denominator),grid)

def rt(x,n=2):
    while n>1:
        require(n%2==0,'dyadic root')
        x=root(x)
        n//=2
    return up(x)

def expneg(x,n=30):
    """Alternating bounds on exp(-x) for 0<=x<=1, even n."""
    require(0<=x<=1 and n%2==0,'exp domain')
    p=Q(1)
    t=Q(1)
    for j in range(1,n+1):
        t*= -x / j
        p+=t
    return -up(t-p),up(p)

def check_slots():
    # Differentiate the original six trilinear words. The endpoint stamp of
    # each factor is either 0 (x) or 1 (Z=x+delta). Work on every weight basis.
    for active in range(3):
        w=[int(i==active) for i in range(3)]
        rows=[(tuple(int(i==active) for i in range(3)),1),
              (tuple(int(i!=active) for i in range(3)),-1)]
        for i in range(3):
            j,k=(i+1)%3,(i+2)%3
            left=[0]*4
            right=[0]*4
            for stamps,sgn in rows:
                rule=(left,right)[stamps[i]]
                rule[0]+=sgn
                rule[1]+=sgn*stamps[j]
                rule[2]+=sgn*stamps[k]
                rule[3]+=sgn*stamps[j]*stamps[k]
            c=w[j]+w[k]-w[i]
            require(left==[c,w[j]-w[i],w[k]-w[i],-w[i]],'left noise slot')
            require(right==[-c,-w[k],-w[j],0],'right noise slot')
            require([v+c for v in right]==[0,w[j]-w[i],w[k]-w[i],c],'internal cancellation')

def witness_fourth(repo):
    check_slots()
    base=repo/'goal03_dynamic'
    def get(s):
        return read(base,'density_'+s)
    sigma=Q(get('mark_center/mass_checked')['sigma'])
    force=get('force_p/creator')
    multiplier=Q(get('round_three/spectra')['multiplier'])
    D=[]
    for k in 'adc':
        z=force[k]['higher']
        # Use a conservative upward pad on the archived double precision norms.
        a,b=[(Q(z[str(i)])+Q('1e-12'))*multiplier for i in (8,16)]
        D.append(rt(a**8+sigma*b**8,8))
    tab=get('tri_variance/extended')
    ix=list(map(tuple,tab['powers']))
    means=list(map(Q,tab['means']))
    gram=[list(map(Q,row)) for row in tab['gram']]
    require(all(x>=0 for row in gram for x in row) and min(means)>=0,'monotonicity of positive upper table')
    def support(coeff):
        ids=[(ix.index(z),up(v)) for z,v in coeff.items()]
        mu=sum(val*means[i] for i,val in ids)
        v=sum(f*g*gram[i][j] for i,f in ids for j,g in ids)
        return up(mu+sigma*rt(v))
    legs=range(3)
    cycles=[(i,(i+1)%3,(i+2)%3) for i in legs]
    h=Q(1,250)
    u=(12,21,48)
    q=[Q(x)-Q('.026') for x in u]
    w=list(map(Q,get('tri_variance/checked')['weights']))
    pad=Q('1e-15')
    for i,w0 in enumerate(map(Q,['-.115','-.195','-.92'])):
        x,y=sorted([u[i],81-u[i]])
        L=(expneg(h*x)[0]-expneg(h*y)[1])/(y-x)
        U=(expneg(h*x)[1]-expneg(h*y)[0])/(y-x)
        require(L>0 and max(abs(h*w0/a-w[i]) for a in (L,U))<Q('1e-17'),'weight precision')
    rho=[expneg(h*x)[1] for x in q]
    lo=[expneg(h*x)[0] for x in q]
    @lru_cache(maxsize=None)
    def pair4(i,j):
        return rt(support({tuple(2*int(t in (i,j)) for t in legs):Q(1)}),4)
    X4=[pair4(i,i) for i in legs]
    # Direct single-leg density bound with conjugate orbit counts 3,6,12.
    X8=[rt((24+sigma*rt(Q(factorial(8)-24**2,orb)))/q[i]**4,8)
        for i,orb in enumerate([3,6,12])]
    def var(i,t):
        return up((1-expneg(2*t*q[i])[0])/q[i])
    def H4(t):
        # For all ages up to t. Coefficients of x_j x_k, U_j x_k, x_j U_k.
        V=[var(i,t) for i in legs]
        def decay(i):return expneg(q[i]*(h-t))[1]
        rows=[]
        defects=[]
        for i,j,k in cycles:
            line={():decay(i)*(abs(w[i]-w[j]*rho[k]-w[k]*rho[j])+pad),
                  (j,):decay(i)*decay(j)*(abs(w[k])+pad),
                  (k,):decay(i)*decay(k)*(abs(w[j])+pad)}
            rows.append(line)
            defects.append(t*(line[j,]*D[j]*X8[k]+line[k,]*D[k]*X8[j]))
        radial=defaultdict(Q)
        for i,left in enumerate(rows):
            for j,right in enumerate(rows):
                parts=defaultdict(Q)
                for s,x in left.items():
                    for v,y in right.items():
                        r=tuple(s.count(l)+v.count(l) for l in legs)
                        parts[r]+=x*y
                for z,m in parts.items():
                    key=tuple(2-(i==l)-(j==l)-z[l] for l in legs)
                    radial[key]+=m*m*prod(factorial(z[l])*V[l]**z[l] for l in legs)
        return rt(support(radial),4)+rt(sum(x*x for x in defects))
    first,last=H4(h/2),H4(h)
    ito=3*h*(first**2+last**2)/2
    Y=Q(get('tri_sharp/checked')['forward4'])
    clean=Q()
    for _ in range(4):
        clean=rt(clean**2+ito)+Y
    clean/=4
    # Linear noise. All past increments are expanded at their earlier endpoint.
    s=list(map(Q,['.000747662','.000438392','.000223659']))
    require(all(0<Q(x)<=y for x,y in zip(read(base,'paired_caps/narrow')['noise_upper'],s,strict=True)),'noise')
    def jump(i):
        return (1-lo[i])*X8[i]+rt(24*var(i,h)**4,8)+h*D[i]
    def mixed(i,j):
        return (1-lo[i])*pair4(i,j)+rt(2*var(i,h)**2,4)*X4[j]+h*D[i]*X8[j]
    lin=Q()
    quad=Q()
    for i,j,k in cycles:
        diff=lambda x:abs(x)+pad
        c=diff(w[j]+w[k]-w[i])
        a,b,z=mixed(j,k),mixed(k,j),jump(j)*jump(k)
        left=diff(w[j]-w[i])*a+diff(w[k]-w[i])*b+diff(w[i])*z
        right=diff(w[j]-w[i])*a+diff(w[k]-w[i])*b+c*z
        start=c*pair4(j,k)+left
        end=c*pair4(j,k)+diff(w[k])*a+diff(w[j])*b
        lin+=s[i]*(start**2+end**2+3*(left+right)**2)/32
        quad+=s[j]*s[k]*X4[i]**2*(14*diff(w[i])**2+8*(diff(w[j])+diff(w[k]))**2)/32
    n01=rt(clean**4+6*clean**2*lin+3*lin**2,4)
    n2=rt(15*quad**2,4)
    n3=2*sum(abs(x)+pad for x in w)*rt(8,4)*rt(prod(s))
    N=n01+n2+n3
    print('Two age bounds, clean L4, clean + linear, quadratic, cubic (rounded up)')
    print(*(up(x,10**8) for x in [first,last,clean,n01,n2,n3]))
    return N**4

# Rational pi brackets via Machin's formula.
def atan_recip(n,m):
    return sum(Q((-1)**j,(2*j+1)*n**(2*j+1)) for j in range(m+1))

pi0=Q('3.14159265')
pi1=Q('3.14159266')
require(pi0<16*atan_recip(5,11)-4*atan_recip(239,4)
        and 16*atan_recip(5,10)-4*atan_recip(239,5)<pi1,'pi bracket')
cplus=root(1/(2*pi0))
cminus=1/root(2*pi1)

def Phi_minus(x,upper):
    require(0<x<Q(7,5),'normal argument')
    m=11 if upper else 10
    integral=sum(x*(-x*x/2)**j/((2*j+1)*factorial(j)) for j in range(m+1))
    return Q(1,2)-(cminus if upper else cplus)*integral

def J(j,c):
    # Integral of t^j exp(-c t^2) over [0,infinity).
    if j==0:
        return root(pi1/c)/2
    if j==1:
        return 1/(2*c)
    return (j-1)*J(j-2,c)/(2*c)

def bayes_A(U):
    n=28230
    z=Q('.8415')
    v=U/4
    require(n%2==0 and 2*n*v<=z*z,'A scale')
    lam=n*v
    debit=n*v*v*expneg(lam)[1]*(J(0,lam)+J(2,lam))/pi0
    error=Phi_minus(z,False)-debit
    print('A lower at 28230 in millionths:',int(error*10**6))
    require(error>Q('.20002'),'A necessary count')

def bayes_B(repo,L,H,M,O4):
    M0=Q('.000005221196')
    n=28200
    a,b=Q('.84575'),Q('.9')
    K=Q(222)
    B=Q('5.33')
    T=Q(58)
    z=Q('.00007321')
    Bupper=Q(read(repo/'goal03_dynamic','density_replica/movie')['B']['price']['upper'])
    require(M<=M0 and 0<a*a<=n*L*L/M0 and n*H*H/M0<=b*b,'B normalized mean')
    require(O4/M0**2<=K and Bupper/2<=z and z*K**3<=B**4,'B moments')
    print('B fourth moment in M0 units <=',int(up(O4/M0**2,1000)*1000),'/1000')
    # Intervals on which an elementary chord gives the coarse cosine bound.
    for lo,hi in [(pi0,Q(5)),(Q(5),Q('5.3')),(Q('5.3'),Q('5.5')),(Q('5.5'),Q('5.657'))]:
        arg=max(Q(1,2),lo**2/32)
        require(2*(2*pi0-hi)**2/pi1**2>=arg*(1-arg),'cosine chord')
    require(Q('5.657')**2>=32 and 2/pi1**2>Q(1,32),'cosine range')
    require(1-T**2/(4*n)-z>=Q('.96'),'modulus factor')
    require(sum(Q(2**i,factorial(i)) for i in range(9))>T/8,'log tail')
    require(T/25<1+1+Q(1,2),'log tail high')
    require(cplus*expneg(Q(1,2))[1]/2<=Q('.1211'),'smoothing constant')
    A=B*root(Q(1,n))/6
    D=K/(24*n)
    # Sign-only decision on the original cubic witness plus one fixed dither V.
    # No population variance, drift, distribution fit or restart calibration.
    intervals=list(map(Q,['.345','.42','.49','.7','.9','.98','.995','1']))
    require(z*n*intervals[0]<=a*a,'Cauchy lower on the second moment')
    def exp_upper(y):
        return expneg(y/32)[1]**32
    worst=Q()
    for v0,v1 in zip(intervals[:-1],intervals[1:],strict=True):
        c=v0/2-Q('.03')
        require((1-Q(1,n))*(v0/2-D*64-(b+4)**2/(2*n))>=c>0,'decay')
        # On [8,25 sqrt(v)] use concavity in t^2, evaluating both endpoints.
        require(8**2<=25**2*v0,'endpoint order')
        f1=Q('.96')*min(32*v0-D*8**4,v0**2*(Q(625,2)-D*625**2))
        # On [25 sqrt(v), T sqrt(v)] the second chord again gives a concave quadratic.
        require(min(Q('.96')*(u*u*(1-K*u*u/(32*n))/32) for u in [Q(25),T])>15,'second chord')
        require(f1>0 and 64*v0>=3,'comparator decreases')
        inv=root(1/v0)
        tail=(2*exp_upper(f1)+exp_upper(15*v0**2)+2*exp_upper(32*v0)*(1+A*8**3))/pi0
        # Beyond T sqrt(v), k(t) <= pi^2 (1-t/T)^3 / 3.
        tail+=pi1*inv*(1-1/inv)**4/12
        xx=-up(-a/root(v1),10**12)
        yy=b*inv
        sm=Q('.1211')*pi1**2/(v0*T**2)
        skew=A*inv**3*(cplus*expneg(xx*xx/2)[1]*max(abs(1-xx**2),abs(1-yy**2))
                        +pi1**2/(2*v0*T*T)*3*cplus)
        fourth=2*D/(pi0*v0*v0)
        square=(A*A*J(5,c)+2*A*D*J(6,c)+D*D*J(7,c))/(2*pi0)
        poisson=(b*b*J(1,c)+b*J(2,c)+J(3,c)/4)/(2*n*pi0)
        terms=[Phi_minus(xx,True),sm,skew,fourth,square,poisson,tail]
        worst=max(worst,sum(terms))
        print('v in',v0,v1,'individual upper debits in millionths:',*(int(up(x,10**6)*10**6) for x in terms),
              'total <=',int(up(sum(terms),10**6)*10**6))
    print('B upper at 28200 in millionths:',int(up(worst,10**6)*10**6))
    require(worst<Q('.19995'),'B sufficient count')
    print('Conditional iid threshold: N_B <= 28200 < 28231 <= N_A at equal-prior error 0.2.')

if __name__=='__main__':
    repo=repo_root()
    U,_,lo,hi,M=verify(repo)
    bayes_A(U)
    bayes_B(repo,lo,hi,M,witness_fourth(repo))
