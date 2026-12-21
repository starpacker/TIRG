"""Literal ordered-leg checks, using deterministic short input words.
No trajectories, no auxiliary Gaussian draws and no time-gram cache are read."""
from early import *
import moments as impl
from itertools import combinations

def actual(case,V,mark,api,words,phi):
    ids=tuple(idx[x]for x in V)
    if len(V):assert not api.set_early(ids[0],ids[1]if len(ids)==2 else -1)
    r0=idx[mark]
    canonical=lambda h: min(tuple(sorted(map(int,g[list(h)])))for g in sym[list(f.stab(case))])
    base0=canonical(words)
    assert len(base0)+len(ids)==4
    raw=np.zeros(2,dtype=hdtype)
    raw['h'][:]=255
    short=(base0,canonical(base0+(61,)))
    for j,h in enumerate(short):
        assert sum((f.ix[z]for z in list(h)+list(ids)+[r0])).tolist()==[0,0,0]
        raw['n'][j]=len(h)
        raw['h'][j,:len(h)]=h
    old=impl.readbox
    try:
        impl.readbox=lambda E,Z:(raw,np.eye(2))
        A,G,stats=sample(case,mark,None,api)
    finally: impl.readbox=old
    result=[]
    codes=f.ix@np.array([1,32,1024])
    lut=np.full(32768,-1)
    lut[16384+codes]=np.arange(123)
    for j,d in enumerate((3,2)):
        h=short[j]
        values=np.zeros((64,8))
        for s,x in enumerate(h):
            initial=h[:s]+h[s+1:]
            I=initial+ids
            k=int(sum(K[i]for i in I))
            lhs=np.indices((123,)*(d-1)).reshape(d-1,-1)
            last=lut[16384+codes[x]-codes[lhs].sum(axis=0)]
            Q=np.vstack((lhs,last))[:,last>=0]
            assert np.array_equal(f.ix[Q].sum(0),np.broadcast_to(f.ix[x],(Q.shape[1],3)))
            v=np.prod(iv[Q],axis=0)
            if d==3:v/=36
            else:v*=(-.412-.18*(f.ix[Q[0]]*f.ix[Q[1]]).sum(axis=1))**2
            v*=prod(iv[b]*(1+initial.count(b))for b in ids)
            v*=factorial(6)/factorial(6-d)/iv[x]
            full=np.vstack((np.broadcast_to(codes[list(I),None],(len(I),Q.shape[1])),codes[Q]))
            for t,(a,b)in enumerate(hooks):
                # Direct sum over ALL subsets of the six slots, never distinguishing old/new.
                for B in combinations(range(6),a):
                    hits=16384+full[list(B)].sum(axis=0)
                    values[k,t]+=v@phi[hits,t]/comb(6,a)
        ref=A[0 if d==3 else 5,:,j,j]
        rel=(np.max(abs(ref-values),axis=0)/np.maximum(1.e-290,np.max(abs(values),axis=0)))
        assert max(rel)<1e-9,(code(case),d,ref.sum(0),values.sum(0),rel)
        result.append(dict(input=list(map(int,h)),V=list(map(int,ids)),mark=int(r0),d=d,
                           direct=values.sum(0).tolist(),relative=rel.tolist()))
    return result

def verify():
    a,c,d=f.root
    idxneg=lambda v:idx[tuple(-np.array(v))]
    cases=[((a,),(),a,(idxneg(a),61,61,61)),
           ((d,),(),d,(idxneg(d),idx[a],idxneg(a),61)),
           ((a,c),(c,),a,(idx[c],idxneg(c),idxneg(np.array(a)+c))),
           ((d,c),(c,),d,(idxneg(d),idxneg(c),61)),
           ((d,d,c),(d,c),d,(idx[a],61)),
           ((d,a,c),(d,c),a,(idx[d],61))]
    p=forces()
    out={}
    for function,subset in ((build,cases[:2]),(earlylibrary,cases[2:])):
        with function()as api:
            for E,V,i,h in subset:
                out[code(E)]=actual(E,V,i,api,h,p)
    print('largest relative discrepancy',max(max(v['relative'])for a in out.values()for v in a))
    path=folder/'direction_check.json'
    if '--store'in sys.argv:
        with path.open('x',encoding='ascii')as h:json.dump(out,h,indent=1);h.write('\n')
    if path.exists():
        past=json.loads(path.read_bytes())
        for key,value in out.items():
            for j,row in enumerate(value):
                np.testing.assert_allclose(row['direct'],past[key][j]['direct'],rtol=1e-9,atol=1e-16)
if __name__=='__main__':verify()
