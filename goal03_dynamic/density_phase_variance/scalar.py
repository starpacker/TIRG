"""Lagged power times forward drift via a single reversed scalar power."""
from power import *
sys.path[:0]=[str(here.parent/'density_phase_reverse'),str(here.parent/'density_phase_force')]
import direct as m
import fock
from itertools import combinations
def move(H,p):
    V=Counter()
    for w,v in H.items():
        V[tuple(sorted(w+(p,)))]+=v
        if m.neg(p)in w:
            i=w.index(m.neg(p));V[w[:i]+w[i+1:]]+=v*w.count(m.neg(p))/m.q[p]
    return V
def neutral(V):
    out={}
    for deg in sorted({len(H)for H in V}):
        bins=[Counter()for i in range(deg+1)]
        for H,v in V.items():
            if len(H)!=deg or not v:continue
            assert all(sum(p[i]for p in H)==0 for i in range(3))
            w=v*v*prod(fac(n)for n in Counter(H).values())/prod(m.q[i]for i in H)
            y=[1024*i+32*j+k for i,j,k in H]
            for n in range(deg+1):
                for U in combinations(y,n):
                    bins[n][sum(U)]+=ceil(10**32*w)
        out[deg]=[{i:R(z,10**32*fac(deg)*m.comb(deg,h))for i,z in b.items()}for h,b in enumerate(bins)]
    s2=m.cov(V);s4=m.walk(out)
    return s2,s4
@cache
def calc():
    G=m.marked(m.Y,1)
    mass,bins=m.bins(G)
    second=sum(mass.values())
    fourth=m.walk(bins)
    eighth=fock.rbound(bins)
    u2=second+sig*root(fourth-second**2)
    u4=fourth+sig*root(eighth-fourth**2)
    s2,s4=neutral(move(G,m.c))
    v2=s2+sig*root(s4-s2**2)
    tau2=R(load('density_prefix/tail.json')['tau2'])
    # |E conj(c) (D_c-2U_c) P |G|^2|; C exponent 2m.
    df=root(R(load('density_history_filter/moments.json')['-1']['c']['norm4_squared']))
    def power(k):return root((C**(k//2)).upper(),k)
    def primary(k):
        # with 1/p = .75-1/k, ||G||_2p^2 <= u2^(2/p-1) u4^(1-1/p)
        GU=root(u2**(2*k-8)*u4**(k+4),4*k)
        return power(k)*df*GU
    sel=min((primary(k),k)for k in range(6,50,2))
    def residual(k):
        # 2/p = 1-2/k. Need L^(4p) under gamma for G. From L8 by OU rescaling.
        # p = 2k/(k-2). theta^2 = (4p-1)/7 = (7k+2)/(7k-14)
        adj={n:[{i:y*R(7*k+2,7*k-14)**n for i,y in v.items()}for v in b] for n,b in bins.items()}
        w=fock.rbound(adj)
        g=root(w,4)*root((1+sig**2)**(k-2),4*k)
        return 2*root(tau2/24)*power(k)*g
    sel2=min((residual(k),k)for k in range(12,68,4))
    cost=sel[0]+sel2[0]
    # E C_0 |G_t|^2 <= v2+(1-exp(-2 alpha t))*( (u2+cost)/alpha-v2).
    hi=max((u2+cost)/alpha-v2,R())
    area=J(beta)-(exp(beta*h)[0]-exp(2*alpha*h)[1])/(2*alpha-beta)
    charge=root(J(beta)*(J(beta)*v2+hi*area))
    return dict(G2=out(root(u2)),G4=out(root(root(u4))),cG2=out(root(v2)),gaussG=[out(v)for v in [second,fourth,eighth]],
        gauss_cG=[out(s2),out(s4)],primary=out(sel[0]),primary_k=sel[1],residual=out(sel2[0]),residual_k=sel2[1],
        scalar=out(charge))
if __name__=='__main__':
    x=calc();print(x)
    p=here/'input.json'
    if '--write'in sys.argv:
        with p.open('x',encoding='ascii')as f:json.dump(x,f,indent=2);f.write('\n')
    else:assert x==json.loads(p.read_bytes())
