"""One-time upper envelopes of U^n |D_j X_k X_l|^2 with the same orbit."""
from pathlib import Path
import sys,json
from fractions import Fraction as F
from math import factorial,comb,prod
from functools import cache
from collections import Counter
from itertools import product,permutations
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'force_review'))
import single as fs
from weighted_force import graph,up,upstream,Uterms,displacement,ranks,rt,load,out
assert __debug__
K={'a':9,'c':45,'d':18}
names='acdd'
seq=('ac','ad','ca','cd','da','dc','dd')
slots={'a':(1,0,0),'c':(1,2,0),'d':(-1,-1,0)}
high=load('force_review/high2')
single=load('collapse/moments')
def remaining(pair):
    row=Counter(names)
    row.subtract(pair)
    return tuple(sorted(row.elements()))
def baseline(pair,n):
    k,l=remaining(pair)
    vals=[]
    for a in (0,1):
        for b in range(4):
            c=4*n-2*a-b
            if 0<=c<=3:
                D=F(high[str(K[pair[1]])]['4'][a])
                X=F(single[str(K[k])]['8'][b])
                Y=F(single[str(K[l])]['8'][c])
                vals.append(rt(D*rt(X*Y)))
    return min(vals)


@cache
def counts(chars):
    def sample(name,P,s):
        v=tuple(a*slots[name][b] for a,b in zip(s,P))
        return min(v,tuple(-x for x in v))
    rows=Counter(tuple(sample(n,p,z) for n in chars)
                 for p in permutations(range(3)) for z in product((-1,1),repeat=3))
    assert all(x*len(rows)==48 for x in rows.values())
    return len(rows)


@cache
def orient(mults,x,e):
    # e gradient slots assigned to the individually marked displacement modes.
    m=sum(mults)
    if not m:return F(1)
    keep=[i for i,r in zip(K,mults) if r]
    vals=[]
    for selection in product((0,1),repeat=len(keep)):
        group=tuple(i for i,u in zip(keep,selection) if u)
        if not group:continue
        expo=min([x]+[F(r,2) for i,r in zip(K,mults) if i in group])
        vals.append(up(F(1,counts(group)),expo))
    return min(vals)*up(F(1,2),F(m,2))*prod(
        up(F(r,m),F(r,2))*up(F(1,K[i]),F(r,2*m)*e)
        for i,r in zip(K,mults) if r)


@cache
def singleG(k,m,r):
    if not m:return F(1)
    q=F('2.974')+K[k]
    assert r>0
    target=F(m,2*r)
    n=target//1
    a=F(factorial(n),q**n)
    return up(a,(n+1-target)*r)*up(a*(n+1)/q,(target-n)*r)


@cache
def gauss(k,kind,mode,theta,g,l,inv,p):
    assert p==2
    if not inv:return graph.intensity(k,kind,mode,theta,g,l,inv)
    step=2 if mode[1] and mode[2] else 1
    total=F(1)
    for hz,u in fs.adjacent(1/(inv*step)):
        sub=F(1)
        for hg,v in fs.adjacent(g/inv):
            low=F(1)
            for hv,w in fs.adjacent(l/(2*inv)):
                low*=up(graph.gmoment(k,kind,mode,theta,hz*step,hg,hv),w)
            sub*=up(low,v)
        total*=up(sub,u)
    return up(total,inv)


@cache
def gx(k,mode,theta,g,l,inv,gp):
    a,b,random=mode
    # First deterministic sector b=1 is kept as one explicit W_j.
    kind='single' if random else 'D'
    if not sum(gp):
        z=gauss(k,kind,mode,theta,g,l,inv,2)
        if z is None:return None
        return z*(upstream.sized[k] if b==1 and not random else 1)
    if inv<=0:return None
    options=[]
    if not random:
        # Gaussian zero profile is independent of all nonzero Gaussian modes.
        zero=gauss(k,kind,mode,theta,g,0,inv,2)
        if b==1:zero*=upstream.sized[k]
        for bfrac in ((F(1),) if not l else (F(1,2),F(2,3))):
            t=inv*bfrac
            v=F(1)
            if l:
                v=prod(up(graph.gmoment(k,kind,mode,theta,0,0,i),w*(inv-t))
                       for i,w in fs.adjacent(F(l,2*(inv-t))))
            options.append(zero*v*prod(singleG(key,m,t) for key,m in zip(K,gp)))
    else:
        for h in [F(1,2),F(2,3),F(1,3)]:
            t=inv*h
            if t<F(1,18):continue
            # Split xi^g so each expectation sees exponent g/inv.
            z=gauss(k,kind,mode,theta,g*h,l,t,2)
            if z is None:continue
            z*=prod(up(graph.abs_g(j)/F(graph.unit),w*(inv-t))
                    for j,w in fs.adjacent(F(g,inv)))
            options.append(z*prod(singleG(key,m,inv-t) for key,m in zip(K,gp)))
    return min(options) if options else None


@cache
def sector(j,mode,g,l,i,v,wp,gp):
    a,b,random=mode
    mlist=list(wp)
    if b==1 and not random:
        mlist[list(K).index(j)]+=2
        b=0
    m=sum(mlist)
    A=i+2*a
    B=v+2*b+m
    options=[]
    for r in ranks:
        n=A+B
        if r<n:continue
        x=F(n,r)
        e=min(F(m),2*x)
        for u in ({e,F()} if e and b else [e]):
            theta=x-u/2 if b else F()
            d=displacement(A,B,r,2*theta+u)
            d*=orient(tuple(mlist),x,u)
            y=gx(K[j],mode,theta,g,l,1-x,gp)
            if y is not None:options.append(d*y)
        if not A+B:break
    assert options,(j,mode,g,l,i,v,wp,gp)
    return min(options)


@cache
def keys(j):
    v,d=upstream.bins(K[j],'D')
    return sorted({(a,b,int(h>0)) for a,b,c,h in [*v,*d]})


def calculate(pair,n):
    j=pair[1]
    mult=Counter(remaining(pair))
    full=tuple(2*mult[k] for k in K)
    total=F()
    for g,l,i,v,coef in Uterms(n):
        for wp in product(*(range(z+1) for z in full)):
            gp=tuple(a-b for a,b in zip(full,wp))
            terms=[rt(sector(j,t,g,l,i,v,wp,gp)) for t in keys(j)]
            total+=coef*prod(comb(a,b) for a,b in zip(full,wp))*sum(terms)**2
    ref=baseline(pair,n)
    return dict(direct=out(total),baseline=out(ref),upper=out(min(total,ref)))


def report():
    data={}
    for p in seq:
        data[p]=[calculate(p,n) for n in range(3)]
        print(p,[(round(float(x['direct']),6),round(float(x['baseline']),6)) for x in data[p]],file=sys.stderr,flush=True)
    return data


if __name__=='__main__':
    print(json.dumps(report(),indent=2))
