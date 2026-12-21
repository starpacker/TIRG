"""Direct temporal reconstruction of the pair-sector columns including the six-mode rank cut."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'density_lag_two'))
from rough import *
import hashlib
rootp=Path(__file__).resolve().parent
def checksum(a):return hashlib.sha256(np.ascontiguousarray(a).tobytes()).hexdigest()
def analysis(E,A,work):
    name=paircode(E,A)
    N=f.Nodes(10)
    B,times,err=before(E,A,N)
    z,D=weights2(E,A,N)
    with np.load(work/('angles_'+name+'.npz'))as ang:
        np.testing.assert_array_equal(z['L'][-1],ang['L'])
    with np.load(work/('r6_'+name+'.npz'))as r6:
        np.testing.assert_array_equal(z['L'][:,:54,:,:12],r6['L'])
    vals=[(c,m,tuple(r))for c,m,r in json.loads((base/code(E)/'vals.json').read_bytes())]
    X,_=assign(E,groups()[E],vals,N)
    merged={key0:sum(t for (_,p,early),t in X.items()if key0==(p,early))for key0 in times}
    V=list(E)
    for i in A:V.remove(i)
    m0=len(z['labels']);L0=m0*10
    tags=np.array([(n,j)for n in range(1,9)for j in range(1,n*9+1)])
    rates=tags[:,0]*2.974+9*tags[:,1]
    by={t:i for i,t in enumerate(z['labels'])}
    bound={}
    for mask in range(1<<len(V)):
        W=np.zeros((len(tags),L0,10*len(times)))
        for col,(p,early)in enumerate(times):
            for act,cross,k,y in each(early,p):
                if tuple(b for b,t in act)!=A:continue
                F0=weight(N,rates,mask,p,act,cross,k,y)
                for j,(i,t)in enumerate(act):
                    if y is not None and t>y:continue
                    labels=tuple((b,0 if y is None else max(0,r-y))for b,r in act[:j]+act[j+1:])
                    a=by[f.shape_name(i,labels,k)]
                    W[:,10*a:10*a+10,10*col:10*col+10]+=F0
        raw=np.vstack(list(merged.values()))
        Q=W@np.vstack(list(times.values()))
        S=raw.shape[-1]
        i0=0
        rr={}
        for m in range(1,9):
            r=9*m
            a=W[i0:i0+r]
            if m<6:T=Q[i0:i0+r];C=B
            else:
                T=z['L'][mask,i0-135:i0-135+r]
                C=D
                if m==6:T=T[:,:,:12];C=D[:,:12]
            i0+=r
            # For every exact frequency, every lag node, and every raw column.
            # kinematics of invalid columns can grow in the mask factor, still harmless.
            peak=np.zeros((m0,3))
            a=a.reshape(-1,a.shape[-1]);T=T.reshape(-1,T.shape[-1])
            for k in range(0,S,300):
                J=slice(k,k+300)
                X0=a@raw[:,J]
                Y=T@C[J].T
                for j,R in enumerate([abs(X0-Y),abs(T)@abs(C[J].T),abs(a)@abs(raw[:,J])]):
                    peak[:,j]=np.maximum(peak[:,j],R.reshape(r,m0,10,-1).max((0,2,3)))
            rr[str(m)]=peak.tolist()
        bound[str(mask)]=rr
    return dict(labels=[str(v)for v in z['labels']],values=bound,D=checksum(D),B=checksum(B),columns=len(vals),
                terms=len(times),scale=float(abs(raw).max()),before=err)
def tables(work):
    data={}
    for A in groups():
        if len(A)!=2:continue
        for E in family(A):
            name=paircode(E,A)
            x=data[name]=analysis(E,A,work)
            print(name,np.array([np.max([t[str(m)]for t in x['values'].values()],axis=(0,1))for m in (5,6,7,8)]),file=sys.stderr,flush=True)
    return data
if __name__=='__main__':print(json.dumps(tables(Path(sys.argv[1])),indent=1))
