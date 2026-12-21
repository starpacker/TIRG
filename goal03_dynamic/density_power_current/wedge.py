"""Resolution diagnostic for the unconditioned residual ball after the two-form split."""
from static import *
def linked(name):
    H=words(name)
    return set((min(g[H[0]],g[H[1]]),min(g[H[2]],g[H[3]])) for g in c.trans)
def field(name):
    links=linked(name)
    h=words(name)
    L=c.q[h[0]]+c.q[h[2]]
    amp=Counter()
    for b in (0,1):
        j,side=next(iter(links))[b],set(p[b]for p in links)
        x=Counter()
        for a in (p[1-b] for p in links if p[b]==j):
            for m in [a,122-a]:
                # x_j x_{-m} D_m
                R=bytes([j,122-m])
                for l in range(3):
                    for I in combinations(range(2),l):
                        A=c.without(R,I)
                        C=bytes(R[i]for i in I)
                        for k in range(4-l):
                            for U,z in c.vertex(m,C,k):x[bytes(sorted(A+U))]+=z
        for W,z in x.items():
            w=c.mul(W)*500**len(W)/prod(c.q[t]for t in W)
            amp[b,len(W)]+=2*len(side)*(z/c.B*500e6/(len(links)*L))**2*w
    return [sum(y for (r,d),y in amp.items()if r==b)**.5 for b in [0,1]]
if __name__=='__main__':
    for name in pairs[:4]:
        x,y=field(name)
        print(name,len(linked(name)),x,y,(x*x+y*y)**.5*.03936)
