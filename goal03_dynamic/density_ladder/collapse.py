"""Collapse the two leading stationary full-contraction channels on the real low-rank words."""
from products import *
from collections import Counter
grid=10**28
def exact(x):return F(ceil(x*grid),grid)
def low(tab,d):
    A=Counter();B=Counter()
    for (i,j),(l,u)in tab.items():
        for v,w in ([(i,j),(j,i)]if d==7 else [(i,j)]):
            c=lift(v)*500**len(v)*rate(v)/(den(v)*(rate(v)+rate(w))*10**49)
            a,b=interval(c,(l,u))
            A[w]+=a*grid//1
            B[w]+=ceil(b*grid)
    return {w:(x,B[w])for w,x in A.items()}
def direct(y):
    a=b=F()
    sd=h=F()
    for t,(lo,hi) in y.items():
        w=lift(t)*500**len(t)/den(t)
        l,r=interval(w,(lo,hi))
        a+=l;b+=r
        s=weight(t)*max(abs(lo),abs(hi))**2
        sd+=exact(s/grid**2)
        h+=exact(500*s/(grid**2*rate(t)))
    return dict(center=[floor(a/grid),above(b/grid)],rms=above(below(sd)+F('1e-20')),hminus=above(below(h)+F('1e-20')),size=len(y))
def work(check=None):
    pro={};parts={};Y=Counter();Z1=Counter()
    for d in (7,8):
        n,tab=matrix(d)
        if check is not None:check(d,tab)
        y=low(tab,d)
        x=direct(y)
        for v,(l,u)in y.items():Y[v]+=l;Z1[v]+=u
        parts[str(d)]=x
        pro[str(d)]=dict(paths=n,entries=len(tab),**summary(d,tab))
        a,b=map(F,x['center'])
        l,u=map(F,pro[str(d)]['projection'])
        assert a<=u and l<=b
        print(d,json.dumps(x),file=sys.stderr,flush=True)
    rows={i:(a,Z1[i])for i,a in Y.items()}
    return pro,dict(parts=parts,joint=direct(rows),grid=grid,words=[[i.hex(),a,b]for i,(a,b)in sorted(rows.items())])
if __name__=='__main__':
    x,y=work()
    record('products',x)
    record('collapsed',y)
