"""Group the true reverse drift kernels by translated histories and cubic symmetry."""
from measure import *

def parts(data):
    groups=defaultdict(Counter)
    for (j,labels),row in data.items():
        for l in range(j+1):
            early=[(a,r) for a,r in labels if 0<=r<=l]
            R=sum(q(a) for a,r in early)
            offset=sum(q(a)*(l-r) for a,r in early)
            k=j-l
            mid=any(r>l for a,r in labels)
            history=tuple((a,r if r<0 else max(0,r-l)) for a,r in labels)
            marked=Counter()
            for i,(a,r) in enumerate(history):
                if r==0:
                    label=canonical(history[:i]+((a,-2),)+history[i+1:])
                    marked[label]+=1
            assert sum(marked.values())==len(early)
            for label,n in marked.items():
                assert R==sum(q(a) for a,r in label if r in (0,-2))
                if mid:
                    assert k>0
                    base=groups['middle',k,label]
                    for (t,b),v in row.items():
                        c=v*F(1000*n,R)
                        base[t-offset,b,0]+=c
                        base[t-offset-R,b,0]-=c
                    continue
                for p in ([k-1,k] if k else [0]):
                    base=groups['lag',p,label]
                    for (t,b),v in row.items():
                        a=t-offset+R*(p-k)
                        if b==R:
                            if k==p:
                                base[a,b,0]+=v*h*n
                                base[a,b,1]-=v*h*n
                            else:
                                base[a,b,1]+=v*h*n
                        else:
                            c=v*F(1000*n,b-R)
                            if k==p:
                                base[a+b-R,R,0]+=c
                                base[a,b,0]-=c
                            else:
                                base[a,b,0]+=c
                                base[a,R,0]-=c
    return {k:{z:v for z,v in row.items() if v} for k,row in groups.items() if any(row.values())}

@cache
def basis(b,k):
    if k==0:return shape(b)
    assert k==1 and abs(b)*10<=11*D
    p=[F(),F(1)]
    for i in range(1,N):p.append(p[-1]*F(b,i*D))
    assert 4*F(11,10)**N/factorial(N)<err/2
    return [down(sum(p[i]*F(comb(j,i),comb(N,i)) for i in range(j+1))) for j in range(N+1)]

def estimate(row):
    a=[0]*(N+1)
    e=0
    for (t,b,k),v in row.items():
        c=down(v)*exp0(t)
        for i,g in enumerate(basis(b,k)):a[i]+=c*g
        e+=abs(v.numerator)//v.denominator+2
    e*=err
    lo,up=variation(a)
    d=den*(N+1)
    m=F(sum(a),d)
    assert F(up-lo,d)+2*e<F('1e-18')
    return m-e,m+e,max(F(),F(lo,d)-e),F(up,d)+e
def check_cross(a,b):
    assert max(a[0],b[0])<=min(a[1],b[1])
def run_reverse():
    old=json.loads((here/'measure.json').read_bytes())
    data,raw=table()
    assert len(data)==old['groups'] and raw==old['unordered_terms_with_preparation']
    groups=parts(data)
    bins=defaultdict(list)
    for (kind,p,t),row in groups.items():
        i,=[q(k) for k,u in t if u==-2]
        assert i in Q
        z=opposites(t)
        bins[kind,p,i,z].append(estimate(row))
    def summarize(by):
        zset=[by] if by is not None else range(3)
        prev=old['total'] if by is None else old['by_opposites'][str(by)]
        joined=[]
        report={}
        weighted=[]
        for q0,s in zip(Q,'acd'):
            ar=[x for (k,p,i,z),arr in bins.items() if i==q0 and z in zset for x in arr]
            val=addall(ar)
            report[s]=dict(count=len(ar),**mass(val))
            joined+=ar
            weighted.append(tuple(w*F(q0,1000) for w in val[:2]))
        total=addall(joined)
        costs=addall(weighted)
        pre=prev['drift_before_regrouping']
        check_cross(total,list(map(F,pre['signed'])))
        assert total[3]<F(pre['variation'][1])
        E=addall([tuple(map(F,v['endpoint'])) for v in old['static_details']
                  if v['opposites'] in zset])
        check_cross(addall([costs,E]),list(map(F,prev['kernel']['signed'])))
        return dict(count=len(joined),by_slot=report,**mass(total),q_weighted=interval(costs))
    return dict(total=summarize(None),by_opposites={z:summarize(z) for z in range(3)},
                aggregate=[dict(kind=k,p=p,rate=i,opposites=z,count=len(ar),**mass(addall(ar)))
                           for (k,p,i,z),ar in sorted(bins.items())],
                new_draws=0,gate_D=False,reopen=False)
if __name__=='__main__':print(json.dumps(run_reverse(),indent=1))
