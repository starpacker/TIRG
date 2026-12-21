"""Independent static calibration and endpoint identities, no density solve."""
from transfer import *
sys.path[:0]=[str(home.parent/'density_phase_current'),str(home.parent/'density_power_current')]
import phase_input as phase
import static
def multiply(H,P):
    s=P
    for p in H:
        z=Counter()
        for w,v in s.items():
            z[tuple(sorted(w+(p,)))]+=v
            for k,i in enumerate(w):
                if i==neg(p):
                    z[w[:k]+w[k+1:]]+=v/q[p]
        s=z
    if len(H)==2 and H[1]==neg(H[0]):
        for w,v in P.items():s[w]-=v/q[H[0]]
    return s
def inverse(k):
    if k=='c':
        x=(modes['c'],)
        y=tuple(modes[i]for i in 'add')
        fac0=1
    else:
        i,j=(modes[k0]for k0 in k)
        x=(j,neg(j));y=(i,neg(i))
        fac0=2
    a,b=(sum(q[i]for i in H)for H in (x,y))
    raw=Counter()
    for H,W,v in [(x,y,b),(y,x,-a)]:
        for m,t in multiply(W,marked(H,1)).items():
            w=phase.c.canon(bytes(phase.c.id0[h] for h in m))
            raw[w]+=v*t*fac0/(a+b)
    raw={h:v for h,v in raw.items()if v}
    if k=='c':
        out=list(phase.sources())[1]
        active={h:v for h,v in out.items()if v}
        assert set(active)==set(raw)
        assert all(float(v)*1e6==out[h] for h,v in raw.items())
        A,C,D=[phase.endpoint(i)for i in range(3)]
        assert all(v==(b*C[w]-a*(A[w]+2*D[w]))/((a+b)*phase.c.B)for w,v in raw.items())
    else:assert raw==static.source(k)
    print(k,len(raw),'nonzero source words')
def recurrence():
    # Exact formal derivative algebra, with the stationary skew part reversing.
    from itertools import product
    a,b=F('47.974'),F('53.922')
    Z=[[F(1,1+i+3*j)for j in range(5)]for i in range(5)]
    L=[[Z[i][j]-Z[j][i]-(11+i if i==j else 0)for j in range(5)]for i in range(5)]
    T=list(zip(*L))
    x,y=([[F(int(i==m))for i in range(5)]for m in [0,1]])
    def dot(x,y):return sum(i*j for i,j in zip(x,y))
    def step(v,L=L,t=0):return [dot(w,v)+t*z for w,z in zip(L,v)]
    u,v=x,y
    P,Q=step(x,L,a),step(y,L,b)
    R,S=step(x,T,a),step(y,T,b)
    h=[];c=[]
    for j in range(14):
        h.append(dot(y,u)-dot(x,v));c.append(dot(S,P)-dot(R,Q))
        u,v,P,Q=[step(z)for z in (u,v,P,Q)]
    assert h[0]==0 and h[1]==2*dot(y,step(x))
    assert all(h[k+2]+(a+b)*h[k+1]+a*b*h[k]==c[k]for k in range(12))
if __name__=='__main__':
    recurrence()
    for key in ['c','ad','ac','dc','ae']:inverse(key)
