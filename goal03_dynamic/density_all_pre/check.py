"""Small algebra-only comparison: brackets and compression, no physical substitution."""
from profile import *
from itertools import product
from functools import cache

def subset(S,ops):
    b,v,rates,slots=ops
    sel=[];out={}
    for P,(a,z0)in slots.items():
        if not set(P)<=S:continue
        m=len(sel)
        for k in range(a,z0):
            if set(map(int,b[k,1:b[k,0]+1]))<=S:sel.append(k)
        if len(sel)>m:out[P]=(m,len(sel))
    return b[sel],v[sel],rates,out
def match(R,V):
    if not V:
        yield R,1.
        return
    j=V[0]
    for H,u in match(R,V[1:]):yield canon(H+(j,)),u
    for n,k in enumerate(R):
        if k+j!=122:continue
        for H,u in match(R[:n]+R[n+1:],V[1:]):yield H,u*iv[j]
def labels(R,V):
    if not V:
        yield R,(),1.
        return
    j=V[0]
    for H,m,u in labels(canon(R+(j,)),V[1:]):yield H,(0,)+m,u
    for n,k in enumerate(R):
        if k+j!=122:continue
        for H,m,u in labels(R[:n]+R[n+1:],V[1:]):yield H,(1,)+m,u*iv[j]
def pressure(S):
    raw=defaultdict(list)
    for r in range(4):
        for x in product(sorted(S),repeat=r):
            v0=tuple(f.ms[j] for j in x)
            g=z.total(v0) if r else z.zero
            j=idx.get(g)
            if j not in S:continue
            if not r:w=f.bias
            elif r==1:w=f.lin
            elif r==2:w=-.412-.18*z.dot(*v0)
            elif r==3:w=-1/6
            raw[j].append((x,w))
    @cache
    def act(H):
        T=Counter()
        for n,j in enumerate(H):
            for Q,v in raw[j]:
                for V,a in match(H[:n]+H[n+1:],Q):
                    T[V]+=a*v
        return T
    return act
def crosscheck(api,E,S,ops):
    F=subset(S,ops)
    A=pressure(S)
    pre=groups()[E]
    vals,M,info,pj=calculate(api,E,pre,F,projection(E,targets(F)))
    index={v:i for i,v in enumerate(vals)}
    e=canon(122-idx[k]for k in E)
    def hz(a):return sum(int(q[j])for j in a)
    rows=defaultdict(lambda:np.zeros(len(vals)))
    for n,(a,b,c)in enumerate(pre):
        a,b,c=[canon(idx[j]for j in x)for x in (a,b,c)]
        for u,w in A(a).items():
            i=hz(u)-hz(a)
            for t,m,x in labels(u,b):
                for v,r in A(t).items():
                    j=hz(v)-hz(t)
                    for y,h,p in labels(v,c):
                        tag=n,sum(s<<k for k,s in enumerate(m+h)),(i,j)
                        rows[y][index[tag]]+=w*x*r*p
    target=0.
    blocks=defaultdict(lambda:np.zeros(len(vals)))
    for y,coeff in rows.items():
        target+=coeff*A(y)[e]*f.nu(E)
        h=tuple(f.ms[j]for j in y)
        k,b=f.orbit(h,f.stab(E))
        blocks[k]+=coeff*sqrt(f.nu(h)/b)
    T=np.asarray(list(blocks.values()))
    gram=T.T@T
    a=np.max(abs(target-pj));b=np.max(abs(gram-M.toarray()))
    print('direct',code(E),len(rows),a,b)
    assert max(a,b)<2e-11
def verify():
    S0=set(z.legs)|{z.zero}
    ops=raw()
    with compiled()as api:
        for E in sorted(groups()):
            if code(E)not in {'d','da','ddc'}:continue
            S={idx[z.image(k)[j]]for j in f.stab(E)for k in S0}
            S|={122-i for i in S}
            crosscheck(api,E,S,ops)
if __name__=='__main__':verify()
