"""Physical lower prices for the original B six nonnegative moments. No samples."""
from graph import *
from math import ceil
assert __debug__
def read(path):return json.loads((here.parent/(path+'.json')).read_bytes())
def low(x,n=2):
    A=10**25
    z=F(x)*A**n
    assert z>=0
    lo=0;hi=1<<((int(z).bit_length()+n-1)//n)
    while hi>lo+1:
        t=(hi+lo)//2
        if t**n<=z:lo=t
        else:hi=t
    assert lo**n<=z<(lo+1)**n
    return F(lo,A)
def rt(x):return low(x)+F(1,10**25)
def text(x,up=True):
    assert x>=0
    a=ceil(x*10**20) if up else int(x*10**20)
    s=str(a).zfill(21)
    return s[:-20]+'.'+s[-20:]
def expo(x):
    if x>=35:return F()
    # Reciprocal of an upper bound for exp(x), positive series.
    p=term=F(1)
    for i in range(1,26):
        term*=x/(16*i)
        p+=term
    return F(int(10**26/(p+term/8)**16),10**26)
def hinges(k,L):
    a=b=v=F()
    for j in range(1,161):
        t=F(j,20)
        u=4*t**3/(1+4*t**3/L)
        w=3*t**4
        assert u>a
        v+=(u-a)*expo((w-b)/(u-a))
        a,b=u,w
    return v/(M+k)**4

def force_space(K,g):
    # Derivative in the Gaussian covariance direction of field evaluation at 0.
    s=shell(K)
    n=len(s)
    n2=n*n
    def d1(i):
        return F(2,1000*den)*sum((10*(T[i]+T[k-i]-K)-412)*V[k-i] for k in s if k-i in V)
    def d11(i):return -F(sum(pair[k-i] for k in s),den**2)
    one={i:d1(i) for i in T}
    first=lin*sum(one[i]/q[i] for i in s)
    second=lin*sum(d11(i)/q[i] for i in s)
    norm=(lin*sum(1/q[i] for i in s))**2+sum(one[i]**2/q[i] for i in T)
    mixed=quad=0
    for i,j in product(T,repeat=2):
        a=-sum(V[k-i-j] for k in s)
        quad+=a*a*V[i]*V[j]
        if i+j in s:mixed+=a*V[i]*V[j]*(10*(T[i]+T[j]-K)-412)
    norm+=F(quad,2*den**4)
    first+=F(mixed,1000*den**3)
    return ((beta**2+F(sum(V.values()),den))*g*n+4*beta*first+2*(norm+second))/n2

alpha=F('.66871')
second=read('burn_stein/transfer')['2']
T2=F(second['gradient'])
S2=F(second['s'])
H=F(read('stein/signed')['bounds']['2']['HS'])**2+F('.00141911')*S2
moments=read('free_mean/mixed')
def m(r,j,kind='moment'):return F(moments[str(r)]['steps'][str(j)][kind])
def force(K,s):
    n=len(shell(K))
    base=F(s['base'])
    g=z=F()
    fourth=base**2
    for j,(u,v) in s['gram'].items():
        fourth+=F(u)
        g+=int(j)*F(u)
        z+=F(v)
    assert g>=z>=0
    L=rt(H*(M*z+(9+M)/(1+9*alpha)*(g-z)))/2
    P=force_space(K,base)
    SP=rt(P)
    HS=rt(rt(fourth*(1+F(2,n))/(K+M)**2))
    R0=HS*F(moments['4']['s'])**2/2
    R1=SP*rt(m(4,1))
    R2=SP*rt(sum(F(1,x) for x in T.values() if x)*m(4,2,'gradient'))/2
    grad=F('.02')*rt(base*81*m(4,2,'gradient'))
    cubic=rt(base)/6*(3*rt(m(6,1)/n)+3*rt(m(6,2))+rt(122*m(6,3)))
    val=base-L-R0-R1-R2-grad-cubic
    assert val>0
    norm=val/rt(base)
    return dict(gaussian_lower=text(base,False),weighted_space=text(P),
                linear=text(L),potential=list(map(text,[R0,R1,R2])),
                drive=text(grad),cubic=text(cubic),norm2_lower=text(norm,False),
                moment_lower=text(low(norm**8,3),False))
def run():
    stat=read('b_positive/graph')
    rows={}
    price=combined=cost=F()
    for i,k in enumerate(K0):
        row=rows[k]=force(k,stat[str(k)])
        d=F(['.00105006','.00125120','.00355730'][i])
        x=F(['.010521','.079245','.155744'][i])
        n=len(shell(k))
        L=[410,1020,2150][i]
        P=hinges(k,L)-T2*L/((M+k)**3*k*n)
        row['field8_lower']=text(P,False)
        price+=d*F(row['moment_lower'])+x*F(row['field8_lower'])
        l=[793,2263,68908][i]
        combined+=d*F(row['moment_lower'])+x*hinges(k,l)
        cost=max(cost,x*l/((M+k)**3*k*n))
    v=combined-cost*T2
    assert v>=price
    return dict(shells=rows,individual_F_lower=text(price,False),
                common_F_lower=text(v,False),additional_risk=0)
if __name__=='__main__':print(json.dumps(run(),indent=1))
