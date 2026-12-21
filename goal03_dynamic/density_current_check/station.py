"""Use the real stationary Fisher identity on four weighted Wick orders."""
from polar import *
from review import record,maps
from itertools import combinations_with_replacement,combinations
from math import prod as times
from functools import cache
sys.path.insert(0,str(here.parent/'density_multiplier_t'))
from size import raw
m=F('2.974')
beta=F('.824')
Q={i:9*sum(x*x for x in i)+m for i in product(range(-3,4),repeat=3)if sum(x*x for x in i)<=9}
R={i:4*(q-m)/q**2 for i,q in Q.items()}
zero=(0,0,0)
@cache
def weight(n,q):return sum(h.u[1,i,n]*q**i for i in range(3 if n>1 else 1))
@cache
def coeff(a,b,c):return (b*(b-a)+c*(c-a))/(50*(a+b+c))
def words(n):
    for pre in combinations_with_replacement(Q,n-1):
        v=tuple(-sum(x)for x in zip(zero,*pre))
        if v not in Q or (n>1 and v<pre[-1]):continue
        y=pre+(v,)
        g={tuple(sorted(G[z]for z in y))for G in maps}
        if min(g)!=y:continue
        yield y,len(g)*fac(n)//times(fac(j)for j in Counter(y).values())
def lower():
    n=Counter()
    for i,j in product(Q,repeat=2):
        k=tuple(-a-b for a,b in zip(i,j))
        if k not in Q:continue
        n[k]+=4*R[i]*coeff(Q[i],Q[j],Q[k])**2/Q[j]
    assert sum(n[k]/Q[k]for k in Q)==2*F(read('density_current/verified')['weighted_U'])
    return n
def momentum(x):
    return tuple(sorted(map(abs,(sum(y)for y in zip(zero,*x)))))
def multiplicity(v):
    return 6*2**sum(int(bool(x))for x in v)//times(fac(z)for z in Counter(v).values())
class Table:
    def __init__(self):
        self.bucket=Counter()
        self.norm=Counter()
    def push(self,y,k,c):
        # c is coefficient squared divided by all q of the remaining Gaussian
        # inputs, already summed over orderings and the signed-axis orbit.
        n=len(y)
        self.norm[n]+=fac(n)*c
        for t in range(n+1):
            z=ceil(c*10**32/comb(n,t))
            for word in combinations(y,t):
                self.bucket[n,t,0,momentum(word)]+=z
                self.bucket[n,t,2,momentum(word+(k,))]+=z
    def variance(self):
        rows={f'0_{n}':[[]for i in range(n+1)]for n in range(5)}
        ix={}
        for (n,t,s,k),v in self.bucket.items():
            i=ix.setdefault(k,len(ix))
            rows[f'0_{n}'][t].append([s,0,i,v])
        parts,count=raw(dict(grid=10**32,counts=[multiplicity(v)for v in ix],blocks=rows))
        return sum(parts[1,j]for j in count)
    def price(self,sig):
        mean=sum(self.norm.values())
        std=sqrt(self.variance())
        return mean+sig*std,dict(mean=up(mean),std=up(std),upper=up(mean+sig*std))
def build():
    e0=sum((q-m)/(50*q)for q in Q.values())-beta*(1+sum(1/q for q in Q.values())/2)-beta**3/6
    e1=m-1-(beta**2+sum(1/q for q in Q.values()))/2
    N=lower()
    u=Table()
    Y=Table()
    grad=Table()
    counts=Counter()
    Y.push((),zero,F(read('density_current/verified')['weighted_U'])**2)
    for n in range(1,5):
        for y,w in words(n):
            counts[n]+=1
            q=[Q[v]for v in y]
            lam=sum(q)
            L=sum(Q[v]*R[v]for v in y)
            if n==1:
                b=e0
                z=F()
            elif n==2:
                b=e1/2
                z=N[y[0]]
            elif n==3:
                b=sum(d*((lam-2*d-m)/100-beta/2)for d in q)/(3*lam)
                z=-sum(Q[i]*R[i]*coeff(Q[i],Q[j],Q[k])for i,j,k in [y,y[1:]+y[:1],y[2:]+y[:2]])/3
            else:
                b=F(-1,24)
                z=F()
                for a in (1,2,3):
                    d=tuple(i+j for i,j in zip(y[0],y[a]))
                    if d not in Q:continue
                    v,t=(q[l]for l in (1,2,3)if l!=a)
                    z+=R[d]*coeff(Q[d],q[0],q[a])*coeff(Q[d],v,t)/3
            x=b*weight(n,lam)
            mul=w/times(q)
            u.push(y,zero,x*x*mul)
            Y.push(y,zero,z*z*mul)
            f=(x*L+z)/lam
            if not f:continue
            for a,v in enumerate(y):
                grad.push(y[:a]+y[a+1:],v,n*f*f*Q[v]*mul)
    assert sum(u.norm.values())==h.U0
    b=energy()
    assert all(sqrt(Y.norm[j])==b[j]for j in (2,3)) and sqrt(Y.norm[4])<=b[4]
    assert counts[3]==54 and counts[4]==782
    return u,Y,grad
def fisher(sig):
    source=read('density_resolve/split')
    a,d,e=h.r.data('free')
    z=[F(1)]+[F()]*10+list(map(F,source['V_control']))
    return 2*(h.b-sum(w*t for w,t in zip(z,a))+sig*sqrt(sum(s*r*v for s,row in zip(z,e) for r,v in zip(z,row))))
def account(sig):
    u,Y,grad=build()
    f=fisher(sig)
    s0=F(read('density_current/verified')['weighted_U'])
    p=Counter()
    ux,p['u2']=u.price(sig)
    yx,p['Y2']=Y.price(sig)
    gx,p['grad2']=grad.price(sig)
    p['fisher']=up(f)
    mixed=s0+sqrt(f*gx)+sqrt(ux*yx)
    Ns=max(F(),s0-sqrt(h.U0*(sum(Y.norm.values())-s0**2)))**2/s0
    p['mixed']=up(mixed)
    p['trial_lower']=str(int(Ns*10**18))+'/1000000000000000000'
    return mixed,Ns,dict(p)
def run():
    sig=h.limits(F(144),F('1.02'))
    assert sig<=F(read('density_high/summary')['bands']['144']['sigma'])
    m,y,table=account(sig)
    out=solve(m,y)
    assert F(out['history'])<F('1.8')
    return dict(uncontrolled=solve(),mixed_terms=table,price=out)
if __name__=='__main__':record('checked',run())
