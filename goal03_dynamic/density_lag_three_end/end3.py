"""Advance A=3 high-rank upper Grams to the root and compare the three costs."""
from pathlib import Path
import sys
site=Path(__file__).resolve().parent
sys.path.insert(0,str(site.parent/'density_lag_three_pair'))
from theta import *
from ellipse import *
import ellipse
from tighter import cost4
def read(k):return json.loads(k.read_bytes())
@cache
def harmonic():
    T=ordered()
    op=np.zeros((14,12))
    for j,(a,b)in enumerate(channels):
        for n in range(a,12):
            m=n-a+b
            if m:op[m,n]+=sqrt(T[j].max()*factorial(n)*factorial(m))/factorial(n-a)
    # a=4,b=0 only enters for n>=5. Read the n=5 exact constant.
    old=np.array(read(stage.parent/'density_lag_three_early/middle5.json')['op'])
    for n in range(5,12):
        op[n-4,n]=old[1,5]*sqrt(factorial(n)/factorial(n-4)/120)
    np.testing.assert_allclose(op[:10,:8],old,rtol=2.e-10)
    return op
def data(E):
    # Rebuild ordering of the angular.py (k,r,a,b) blocks, omit ones paid by the exact input.
    c=code(E)
    vals=read(stage/'angular.json')[c]['gram']
    positions=Counter()
    out=defaultdict(list)
    for n,r in ((4,3),(5,2),(5,3)):
        L=n+r-1
        use_exact=L==6 or c=='ddc'
        for a,b in channels:
            m=L-a+b
            if m<4:continue
            if not use_exact:out[m].append(root(np.asarray(vals[str(m)][positions[m]])))
            positions[m]+=1
    for n in (6,7):
        if n==7 and c!='ddc':continue
        src=read(site0/(c+str(n)+'.json'))
        for ab,M in src['matrices'].items():
            a,b=map(int,ab)
            out[n-a+b].append(root(np.asarray(M)))
    for m,v in vals.items():
        n=int(m)
        tail=len(v)-positions[n]
        assert tail=={6:2,7:1}.get(n,0)
        for t in v[positions[n]:]:out[n].append(root(np.asarray(t)))
    return dict(out)
def weighted(E,V,S):
    out={}
    for sub in subsets(len(S)):
        read=tuple(S[j][0]for j in sub)
        vals=np.zeros((len(V)+len(read),V.shape[1]))
        for mask in product(range(2),repeat=len(read)):
            for m in range(1,len(V)):
                if not V[m].any()or m<sum(mask):continue
                gain=read_cost(E,read,mask,m)if read else 1.
                vals[m+len(read)-2*sum(mask)]+=V[m]*gain
        out[''.join(str(j)for j in sub)]=np.sqrt((vals*vals).sum(axis=0)).tolist()
    return out
def prices(E,maps):
    candidates={}
    for tag,V in maps.items():
        t=tag.replace('-','/')
        i,s,k=key(t)
        A=direct(i,s,k,V**2)
        w=weighted(E,V,s)
        A[0]=min(A[0],cost4(t,w,V**2))
        candidates[tag]=A.tolist()
    return candidates
def project(E,N):
    R=data(E);A=N.assignment(E)
    out={}
    for tag,T in A.items():
        X=np.zeros((10,len(T)))
        for m,P in R.items():
            X[m]=sum(np.linalg.norm(T@U,axis=1)for U in P)
        out[tag]=X
    return prices(E,out)
def run():
    N=Time(18);op=harmonic()
    ends=defaultdict(list)
    latest={};mid={};prec={}
    for E in selected():
        prec.update(project(E,N))
        def injected(E,N,op):return data(E)
        prev=ellipse.power_rows
        try:
            ellipse.power_rows=injected
            a,b,c=ellipse.total(E,N,op)
        finally:ellipse.power_rows=prev
        print(code(E),a,flush=True)
        for i,t in a.items():ends[i].append(t)
        latest.update(prices(E,b))
        for h,W in c.items():
            values=price(h,W**2)
            for k,v in values.items():
                if k not in mid:mid[k]=v
                else:mid[k][:3]=list(np.array(mid[k][:3])+np.array(v[:3]))
    matrix=np.zeros((3,4))
    for j,i in enumerate(f.root):
        G=sum(ends[i])[:,None]**2
        field=f.read('density_multiplier_t/inputs.json')['moments'][str(tuple(sorted(map(abs,i))))]
        norm=lambda p:float(circular(G,p)[0])
        matrix[j]=[norm(2),norm(4),min(norm(1/(.5-1/t))*float(field[str(t)])for t in range(4,25,2)),float(field['2'])]
    parts=dict(end=fees(matrix),latest=aggregate(latest,lambda _:True),middle=aggregate(mid,lambda _:True))
    net=sum(np.array(v['matrix'])for v in parts.values());net[:,3]/=3
    print('initial',aggregate(prec,lambda _:True))
    print({k:v['total']for k,v in parts.items()},fees(net))
    return dict(endpoint={f.abc[i]:sum(v).tolist()for i,v in ends.items()},parts=parts,all=fees(net),start=aggregate(prec,lambda _:True))
if __name__=='__main__':
    r=run()
    p=site/'endpoint.json'
    if '--store'in sys.argv:
        with p.open('x')as g:json.dump(r,g,indent=1);g.write('\n')
    else:
        old=json.loads(p.read_bytes())
        for k,s in r['parts'].items():np.testing.assert_allclose(s['matrix'],old['parts'][k]['matrix'],rtol=1e-5,atol=1e-10)
