"""Check stored prices and incidence sizes. No application of B77."""
from rows import *
import numpy as np
from collections import defaultdict
from math import prod
from independent import root
sys.path.insert(0,str(here.parent/'density_seven_check'))
from rates import classes
def census():
    # Count degree-five words *with an admissible closing pair* by Burnside.
    final={tuple(9-v for v in plus(a,b))for a in modes for b in modes}
    n=0
    for g,s in classes():
        left=set(range(123))
        X=np.zeros((6,19,19,19),np.int64)
        X[0,9,9,9]=1
        while left:
            i=min(left);v=[]
            while i in left:
                left.remove(i);v.append(modes[i]);i=g[i]
            d=len(v)
            z=plus(*v)
            for a in range(d,6):
                high=3*min(a,7-a)
                src=[];dest=[]
                for x in z:
                    l=max(x,9-high);r=min(19+x,10+high)
                    if r<=l:break
                    src.append(slice(l-x,r-x))
                    dest.append(slice(l,r))
                if len(src)==3:X[(a,*dest)]+=X[(a-d,*src)]
        n+=s*sum(int(X[(5,*p)])for p in final)
    assert n%48==0
    return n//48
def run(work):
    # Reprice all final residuals in one pass, testing all 48 actions to
    # find orbit cardinalities. Include only moments to filter stabilizers.
    q=json.loads((here.parent/'density_pair7'/'checked.json').read_bytes())
    meta=json.loads((here/'rows.json').read_bytes())
    C=np.array(modes,dtype=np.int64)
    K=np.sum(C**2,axis=1)
    axes=[num[(1,0,0)],num[(0,1,0)],num[(0,0,1)]]
    G=np.array([list(g[:123])for g in swap])
    transforms=[]
    for g in G:
        R=C[g[axes]]
        transforms.append((g,np.argmax(abs(R),axis=0),np.sum(R,axis=0)))
    digest=hashlib.sha256();ans=hashlib.sha256()
    edges=rows=mx=0
    A=Counter();B=Counter()
    xmax=0
    with (work/'out7').open('rb')as f,(work/'ans7_7').open('rb')as a:
        while raw:=f.read(40*20000):
            w=a.read(len(raw))
            digest.update(raw);ans.update(w)
            H=np.frombuffer(raw,np.uint8).reshape(-1,40)[:,:7]
            M=np.einsum('nki,nkj->nij',C[H],C[H])
            stab=np.zeros(len(H),np.int64)
            for g,p,r in transforms:
                eligible=np.ones(len(H),bool)
                for i in range(3):
                    for j in range(i,3):
                        if p[i]==i and p[j]==j and r[i]==r[j]:continue
                        eligible&=M[:,i,j]==M[:,p[i],p[j]]*(r[i]*r[j])
                u=np.flatnonzero(eligible)
                Y=H[u]
                stab[u]+=np.all(np.sort(g[Y])==Y,axis=1)
            assert np.all(stab>0)and not np.any(48%stab)
            unique=1+np.sum(np.diff(H,axis=1)!=0,axis=1)
            repeated=H[:,1:]==H[:,:-1]
            pairs=np.count_nonzero(repeated[:,0])+np.count_nonzero(repeated[:,1:]&~repeated[:,:-1])
            edges+=int(np.sum(unique*(unique-1)//2))+pairs
            for i in range(1,7):stab*=1+np.sum(H[:,:i]==H[:,[i]],axis=1)
            sp=np.sort(K[H],axis=1)@(10**np.arange(7))
            for (x,t,e),k,mul in zip(solver.iter_unpack(w),sp.tolist(),stab.tolist(),strict=True):
                A[k]+=mul*(abs(dec(t))+e)**2
                B[k]+=mul*dec(x)**2
                mx=max(mx,e)
                xmax=max(xmax,abs(dec(x)))
            rows+=len(H)
        assert not a.read(1)
    assert digest.hexdigest()==meta['out7'] and ans.hexdigest()==meta['ans7']==q['sha256']
    assert rows==q['rows']and edges==q['edges']and mx==q['max_error_units']
    S=F();trial=F();Z=defaultdict(F)
    for k,v in A.items():
        R=[1487+4500*int(j)for j in str(k).zfill(7)]
        c=F(500**7,48*10**36*prod(R))
        S+=v*c
        Z[R.count(1487)]+=v*c*500/sum(R)
        trial+=B[k]*c*500/sum(R)
    E=F(json.loads((here.parent/'density_high'/'summary.json').read_bytes())['bands']['144']['energy'])
    def bound(x,f):
        y=F(x)
        assert (y-F('1e-22'))**2-F(rows,10**42)*max(1,E)<=f<=y*y
        return up(root(f))
    result={name:bound(q[name],v)for name,v in dict(trial_negative=trial,rms=S,residual_negative=sum(Z.values()),physical=E*sum(Z.values())).items()}
    for k,v in Z.items():bound(q['residual_by_zero'][str(k)],v)
    stems=census()
    assert stems==q['stems']
    return dict(stems=stems,edges=edges,rows=rows,spectra=len(A),max_trial=xmax,max_error_units=mx,**result)
if __name__=='__main__':
    if len(sys.argv)>1:compare(run(Path(sys.argv[1])),'totals.json')
    else:
        n=census()
        assert n==json.loads((here.parent/'density_pair7'/'checked.json').read_bytes())['stems']
        print('five-slot orbits',n)
