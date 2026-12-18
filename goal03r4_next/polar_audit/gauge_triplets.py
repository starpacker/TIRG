"""Exact Wick model of the leading high-shell contrast and extra phase symmetries."""
from fractions import Fraction as F
from itertools import product
from collections import Counter
def sq(a):return sum(t*t for t in a)
def rep(a):return a if a>=zero else tuple(-t for t in a)
zero=(0,0,0)
modes=[k for k in product(range(-3,4),repeat=3) if sq(k)<=9]
vertices=sorted({rep(k) for k in modes if sq(k)!=5})
def high(x):return sq(x)==5
def triangle(k):
    i,j=next((i,j) for i,j in product(range(3),repeat=2) if abs(k[i])==2 and abs(k[j])==1)
    a=tuple(k[l]//2 if l==i else 0 for l in range(3))
    c=tuple(k[l]-a[l] for l in range(3))
    assert sq(a)==1 and sq(c)==2
    return a,c
def labels(k):return tuple(map(rep,triangle(k))) if high(k) else (rep(k),)
key=lambda k:sum(1<<vertices.index(j) for j in labels(k))
def q(x):return 9*sq(x)+F('1.6')
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def cells():
    allcost=Counter();project=Counter()
    for a,b in product(modes,repeat=2):
        c=tuple(-u-v for u,v in zip(a,b))
        if sq(c)>9:continue
        highset=[rep(k) for k in (a,b,c) if high(k)]
        if not any(highset.count(k)%2 for k in highset):continue
        term=F(2*9**2*dot(a,b)**2,50**2*4000)/(q(a)*q(b))
        TV=sum(sq(k) in (3,9) for k in (a,b,c))%2
        flip=(3-len(highset))%2
        k=key(a)^key(b)^key(c)
        allcost['unprojected']+=term
        if not flip:allcost['T']+=term
        if not TV and not flip:allcost['G4']+=term
        if not k:
            M=next(t for t in (a,b,c) if high(t))
            assert sorted(map(rep,(a,b,c)))==sorted(map(rep,(*triangle(M),M)))
            allcost['full']+=term
        if not TV and not flip and term>0:project[k]+=term
    return allcost,project
def cuts(project):
    # Adaptive deterministic maximum-cut on the residual hypergraph.
    # A sign assigned to a non-high vertex induces the high sign by incidence.
    n=len(vertices)
    m=0;N=0
    while True:
        while True:
            v,i=max((sum(w*(1-2*((m&k).bit_count()%2)) for k,w in project.items() if k>>i&1),i) for i in range(n))
            if v<=0:break
            m^=1<<i;N+=1
        who=sum(w for k,w in project.items() if (m&k).bit_count()%2)
        if not who:break
        out={k:w for k,w in project.items() if not (m&k).bit_count()%2}
        yield m,sum(out.values()),N
        project=out
        m=0
def main():
    cost,project=cells()
    assert len(modes)==123 and len(vertices)==50
    assert sum(project.values())==cost['G4'] and project[0]==cost['full']
    print('mode pairs incl. zero, free non-high signs, residual terms',62,len(vertices),len(project))
    for k,v in cost.items():print(k,float(v),'exact',v)
    for j,(m,v,i) in enumerate(cuts(project),3):
        print('binary axes',j,'labels',2**j,'mask',m,'cost',float(v),'flips',i)
if __name__=='__main__':main()
