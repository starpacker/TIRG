"""Two directed propagations. Charge the common early product at fixed lag."""
from pathlib import Path
import sys
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'six'))
import kernel as k
from kernel import Counter,defaultdict,merge,h,rates,F,D,totals,write,enclose,json
def raw():
    data=defaultdict(Counter)
    for t,w in k.weights().items():
        for j in range(max(t)):
            P=k.cut(t,j,w)
            merge(data[j,tuple(-1 if r>j else r for r in t)],P)
    return data
def edge(P,f,t,b,R,p,s):
    # At z=p+w, integrate exp((t+b u-R v)/D) over v=s+u-p-w in [0,1].
    assert p==s or p+1==s
    base=t+R*(p-s)
    if b==R:
        if p==s:
            P[base,R,0]+=f
            P[base,R,1]-=f
        else:
            P[base,R,1]+=f
    else:
        m=f*F(D,b-R)
        if p==s:
            P[base+b-R,R,0]+=m
            P[base,b,0]-=m
        else:
            P[base,b,0]+=m
            P[base,R,0]-=m
def two(data,decay=1):
    P=defaultdict(Counter)
    for (j,T),H in data.items():
        for l in range(j+1):
            early=[i for i,r in enumerate(T) if 0<=r<=l]
            s=j-l
            b0=sum(q*(l-r if i in early else decay*(s if r<0 else r-l))
                   for i,(q,r) in enumerate(zip(rates,T)))
            R=sum(q*(1 if i in early else -decay) for i,q in enumerate(rates))
            A=sum(q for i,q in enumerate(rates) if T[i]<0)*decay
            for i in early:
                for p in ([s-1,s] if s else [s]):
                    for (t,b,o),v in H.items():
                        assert not o
                        edge(P[min(i,2),p],v*h,t-b0,b-A,R,p,s)
    return P
def integrate(P):
    out={}
    for label,slots in dict(a=(1,0,0),c=(0,1,0),d=(0,0,1),sum=(1,1,1),qsum=rates[:3]).items():
        rows=[]
        for p in range(4):
            B=Counter()
            for i,v in enumerate(slots):
                merge(B,P[i,p],F(v,1000) if label=='qsum' else v)
            rows.append(enclose(B))
        out[label]=dict(**write(totals(rows)),rows=list(map(write,rows)))
    return out
def run():
    data=raw()
    plain=integrate(two(data,0))
    ref=json.loads((here.parent/'six/kernel.json').read_bytes())
    for key in 'acd':
        k.intersect(tuple(map(F,plain[key]['signed'])),tuple(map(F,ref['derivative'][key]['after']['signed'])))
    forward=integrate(two(data))
    # Independent integral of the coefficient of M_* from differentiating forward damping.
    check=Counter()
    for (j,T),H in data.items():
        r=sum(q for q,u in zip(rates,T) if u<0)
        m=sum(q*(j if u<0 else u) for q,u in zip(rates,T))
        merge(check,H,1,-m,-r)
    return dict(plain=plain,forward=forward,direct_initial=write(enclose(check)))
if __name__=='__main__':
    print(json.dumps(run(),indent=2))
