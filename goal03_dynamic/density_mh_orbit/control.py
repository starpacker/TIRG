"""Exact finite Gaussian path derivative (mask diagnostic), and one-time Gibbs projection."""
from orbit import *
from power import c as direct
from itertools import permutations
from math import lcm
def effective():
    out={}
    for sign,k,v in zip('adc',a,direct):
        V=U=F()
        for p in K:
            q=add(k,neg(p))
            if q not in K or p in B or q in B:continue
            w=F(1,modes[p]*modes[q])
            V+=w;U-=F(9,50)*dot(p,q)*w
        e=v-U/(1+V/2)
        out[sign]=[fmt(V),fmt(U),str(e),fmt(e)]
    return out
def estimate(n=16):
    D=lcm(*set(modes.values()))
    amp=lambda p,q:-9*dot(p,q)
    tab=Counter();word=Counter()
    for p,q in product(K,repeat=2):
        i=neg(add(p,q))
        if i not in modes or not dot(p,q):continue
        d=sum(k not in B for k in (i,p,q))
        if d==0:continue
        u,v,w=[modes[k]for k in(i,p,q)]
        scale=2*amp(p,q)*(D**3//(u*v*w))
        tab[d,u,v,w,0]+=scale*amp(p,q)
        tab[d,u,v,w,1]+=scale*amp(q,i)
        tab[d,u,w,v,1]+=scale*amp(i,p)
        word[d]+=F(2*amp(p,q)**2,2500*u*v*w)
    # Q^-1 times rho^lag, rho=1-.001 Q. Numerators use a common 1000**n.
    pwr={q:[(1000-q)**k*1000**(n-k) for k in range(n+1)]for q in set(modes.values())}
    def kernel(i,j,k,t,cross):
        A=pwr[i];B=pwr[j];C=pwr[k]
        if not cross:
            return (2*A[abs(t)]-A[abs(t+1)]-A[abs(t-1)])*sum(B[abs(t+d-c)]*C[abs(t+d-c)]for c,d in product((0,1),repeat=2))
        return sum((A[abs(t+d-1)]-A[abs(t+d)])*(B[abs(t+1-c)]-B[abs(t-c)])*C[abs(t+d-c)]for c,d in product((0,1),repeat=2))
    m=Counter()
    for (d,i,j,k,branch),u in tab.items():
        if not u:continue
        for t in range(1-n,n):
            m[d,abs(t)]+=u*kernel(i,j,k,t,branch)
    D=4*50**2*D**3*1000**(3*n)
    delta=tau**2/200
    out={}
    for h in range(n+1):
        J={d:F(sum(m[d,t]*(h-t)for t in range(h)),D)for d in (1,2,3)}
        J[1]+=2*delta**2*(1-F(999,1000)**h)
        r=sum(v/d for d,v in J.items())
        out[str(h)]={'J':{str(d):fmt(root(v))for d,v in J.items()},'U':fmt(root(r))}
    return dict(gibbs=effective(),masks=out,force2={str(d):fmt(x)for d,x in word.items()})
if __name__=='__main__':
    data=estimate()
    print(json.dumps(data,indent=1))
    out=here/'control.json'
    if '--write' in sys.argv:
        with out.open('x')as fp:json.dump(data,fp,indent=1);fp.write('\n')
    else:assert json.loads(out.read_bytes())==data
