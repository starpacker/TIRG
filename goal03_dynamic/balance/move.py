"""Add a total derivative of the common history, then jointly price all signed faces."""
from pathlib import Path
import sys,json
from fractions import Fraction as F
from collections import defaultdict,Counter
from functools import cache
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'collapse'))
import transport as t
from estimate import load,out
h=F(1,250)
q={i:F(v,1000) for i,v in zip('acd',t.rates)}
n=dict(a=1,c=1,d=2)
Q=sum(n[i]*q[i] for i in n)
N=t.kk.N
B=t.M
scale=10**15
zero=''
def dot(v,u):return sum(v[i]*x for i,x in u.items())
def merge(m,*rows):
    for z,row in rows:
        for k,v in row.items():m[k]+=z*v
    return m
@cache
def faces():
    return t.batches()
def relation(pr):
    # Each tuple gives a radius, a signed center, an affine form and a category.
    rate=lambda j:F(j,100)
    def P(p,j):
        k=p*N+j
        return {} if k==4*N else {'p'+str(k):rate(1)}
    C,D=map(F,load('six/kernel')['stationary_coefficient'])
    assert 0<C<=D
    ref=F(load('joint/lag')['stationary'])/C
    for x in [C,D]:
        # checked separately at both endpoints in the exact calculation
        yield ref,F(),{zero:x,**P(0,0)},'stat'
    groups=faces()
    for p in range(4):
        for j in range(N+1):
            v=Counter()
            merge(v,(Q*h,P(p,j)))
            if j:merge(v,(j,P(p,j)),(-j,P(p,j-1)))
            if j<N:merge(v,(N-j,P(p,j+1)),(j-N,P(p,j)))
            for i in n:v['c'+i+str(p)+'_'+str(j)]+=2*q[i]
            yield F(pr['common'][str(p)])/(N+1),F(),v,'common'
        for i in n:
            tag=i+str(p)
            m=pr['labels'][tag]
            G,R,L,A=[F(m[k]) for k in ('early','radius','late','center')]
            v,e=t.base_block()[i,p]
            b=['b'+tag+'_'+str(r) for r in range(B+1)] if (i,p) in groups else []
            for j,x in enumerate(v):
                u='c'+tag+'_'+str(j)
                a={zero:x,u:-1,**{k:-w for k,w in zip(b,t.elev()[j]) if w}}
                yield G/(N+1),F(),a,'early'
                yield R/(N+1),A/(N+1),merge(Counter({u:-1}),(-h*n[i],P(p,j))),'ibp'
            yield G,F(),{zero:e},'early'
            for k in b:
                yield L*F(t.kk.exp0(t.q(i)*(p+1))+2,t.kk.S*(B+1)),F(),{k:1},'late'
def pairrows(pr):
    info=load('collapse/two')['rows']
    changed=set()
    for (i,p),rows in faces().items():
        assert i in 'ad' and p<3
        b=['b'+i+str(p)+'_'+str(r) for r in range(B+1)]
        for idx,pair,u,e,A,err in rows:
            assert idx not in changed
            changed.add(idx)
            mult=2 if pair[1]=='d' and i!='d' else 1
            yield idx,b,u,A,mult,e,mult*err
    assert len(changed)==45
    for j,row in enumerate(info):
        if j not in changed:
            yield j,[],{},None,None,2*F(row['variation'][1]),F()
def propose(pr):
    import numpy as np
    from scipy.sparse import coo_matrix,eye,vstack,hstack
    from scipy.optimize import linprog
    I,J,V=[],[],[]
    l,r=[],[]
    index={}
    def row(a,w):
        a={k:v for k,v in a.items() if v}
        if not any(a.keys()):return
        m=len(l)
        for k,v in a.items():
            if k:
                I.append(m);J.append(index.setdefault(k,len(index)));V.append(float(v))
        l.append(-float(a.get(zero,0))*1.e6)
        r.append(float(w))
    for w,center,a,name in relation(pr):row(a,w/2 if name=='stat' else w)
    for idx,b,u,A,m,e,err in pairrows(pr):
        if not b:continue
        price=sum(map(F,pr['pairs'][idx].values()))/(2*len(u))
        for j,x in u.items():
            row({zero:x,**{k:-m*y for k,y in zip(b,A[j])}},price)
    M=coo_matrix((V,(I,J)),shape=(len(l),len(index))).tocsr()
    W=hstack([vstack([M,-M]),vstack([-eye(len(l))]*2)]).tocsr()
    sol=linprog(np.r_[np.zeros(len(index)),r],A_ub=W,b_ub=np.r_[l,-np.array(l)],
               bounds=[(None,None)]*len(index)+[(0,None)]*len(l),
               method='highs-ipm')
    assert sol.success,sol.message
    return {k:round(sol.x[j]*1.e9) for k,j in index.items()}

def run(pr,params):
    c={k:F(v,scale) for k,v in params.items()}
    assert zero not in c
    def check(tag):
        z=defaultdict(F)
        z[zero]=1
        z.update({k:v for k,v in c.items() if k[0] in tag})
        total=Counter()
        center=F()
        for w,mid,a,name in relation(pr):
            v=dot(z,a)
            if name=='stat':total[name]=max(total[name],w*abs(v))
            else:total[name]+=w*abs(v)
            center+=v*mid
        detail={}
        for idx,b,u,A,m,e,err in pairrows(pr):
            h1=[z[k] for k in b]
            variation=e
            if b:
                variation+=err*max(map(abs,h1))
                variation+=sum(abs(x-m*sum(y*v for y,v in zip(A[j],h1))) for j,x in u.items())/len(u)
            variation/=2
            detail[str(idx)]=out(variation)
            for key,r in pr['pairs'][idx].items():total[key]+=variation*F(r)
        fee=sum(total.values())
        ans=dict(by_term={k:out(v) for k,v in total.items()},center=str(center),
               radius=out(fee),sector_upper=out(fee+abs(center)))
        if tag=='bcp':ans['variation']=detail
        return ans
    return dict(gate_D=False,reopen=False,baseline=load('joint/lag')['sector_upper'],
                full=check('bcp'),omit_p_same_controls=check('bc'),unmoved=check(''))
if __name__=='__main__':
    assert __debug__
    pr=load('balance/prices')
    print(json.dumps(propose(pr) if '--propose' in sys.argv else run(pr,load('balance/params')),indent=1))
