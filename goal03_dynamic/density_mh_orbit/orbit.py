"""B-camera sign subgroup, true passive-MH directional flux budgets."""
import sys,json
from collections import Counter
from itertools import product
from fractions import Fraction as F
from pathlib import Path
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'density_mh_observed'))
from power import Q,modes,a,tau,root,fmt,neg,add
K=tuple(modes)
O=(0,0,0)
B={t:1<<j for j,k in enumerate(a)for t in (k,neg(k))}
def sgn(m):return 1-2*(m.bit_count()%2)
def g(s,k):
    # e1=s1+p, e1+e2=s2+p, -2e1-e2=s3+p, p=s1+s2+s3.
    p=s.bit_count()%2
    i=(s&1)^p;j=i^((s>>1)&1)^p
    return sgn((s&B.get(k,0))) * (-1 if (i*k[0]+j*k[1]+p)%2 else 1)
def tag(*ts):
    m=0
    for k in ts:m^=B.get(k,0)
    return m
def dot(p,q):return sum(i*j for i,j in zip(p,q))
def result():
    for k in K:
        for s in range(8):
            if k in B:assert g(s,k)==1
            assert g(s,k)==g(s,neg(k))
            for t in range(8):assert g(s^t,k)==g(s,k)*g(t,k)
    count=Counter()
    names=("0","a","d","ad","c","ac","dc","adc")
    deg=Counter();vertices=Counter();var=[Counter()for _ in range(8)];trace=[Counter()for _ in range(8)]
    examples={};mean=F()
    for p,q in product(K,repeat=2):
        i=add(p,q)
        if i not in modes or not dot(p,q):continue
        t=tag(i,p,q)
        for s in range(8):assert g(s,i)*g(s,p)*g(s,q)==sgn(s&(7^t))
        count[t]+=1
        deg[(t,sum(k in B for k in (p,q,i)))]+=1
        if t==0:vertices[sum(k in B for k in (p,q,i)),i==O]+=1
        if i==O:
            assert t==0
            mean+=F(-9*dot(p,q),50*modes[p])
        var[t][i]+=2*F(9*dot(p,q),50)**2/(modes[p]*modes[q])
        trace[t][p]-=F(9,25)**2*dot(p,q)*dot(p,i)
        examples.setdefault(t,(neg(i),p,q))
    assert mean==(123-tau)/50
    h=F(1,1000)
    c=mean-tau*tau/200
    entries={}
    for m in range(8):
        if m not in count:continue
        V=sum(var[m].values())
        bound=V+((mean-c)**2 if not m else 0)
        M=sum(max(F(),x)/modes[p] for p,x in trace[m].items())
        H=sum(v*modes[p]for p,v in var[m].items())+((mean-c)**2 if not m else 0)
        H+=tau*(root(bound)+root(6*V))**2/2
        cst=(M+H)*h*h
        J=16*(2*h*bound+cst)
        entries[names[m]]=dict(terms=count[m],visible={str(i):deg[m,i]for i in range(4) if deg[m,i]},
                 example=examples[m],
                 gaussian_centered_force2=fmt(V),passive_force2=fmt(bound),trace=fmt(M),hessian=fmt(H),
                 leading=fmt(root(32*h*V)),passive_MH_norm=fmt(root(J)))
    assert sum(count.values())==6020
    return json.loads(json.dumps(dict(gaussian_f0=fmt(mean),shift=fmt(c),shift_error=fmt(mean-c),
               empty_label={str(k):v for k,v in vertices.items()},entries=entries)))
if __name__=='__main__':
    data=result()
    print(json.dumps(data,indent=1))
    out=here/'checked.json'
    if '--write' in sys.argv:
        with out.open('x')as fp:json.dump(data,fp,indent=1);fp.write('\n')
    else:assert json.loads(out.read_bytes())==data
