"""Recompute the pilot or run development-stage algebra checks. Read-only by default."""
import gc
import static as st
import joint as jt
import roots
from forward import *
def near(u,v,err=2e-7):
    if isinstance(u,dict):
        assert u.keys()==v.keys()
        for k in u:near(u[k],v[k],err)
    elif isinstance(u,(list,tuple)):
        for a,b in zip(u,v,strict=True):near(a,b,err)
    elif isinstance(u,str):assert u==v
    else:assert abs(u-v)<=err*max(1,abs(u),abs(v)),(u,v)
def frozen(file):
    return json.loads((here/file).read_bytes())
def transfer(N,src):
    # Freeze all times in the comparison drift identity and retain Wick
    # coefficients for each of the three values of j separately.
    diff=defaultdict(lambda:np.zeros(3))
    def insert(i,s,x,w):
        for u,a in mult(x,tuple(v for v,r in s)):
            y,d=repr0(u,stabs(i,()))
            diff[i,y]+=a*w
    def gen():
        for X,d,H in src:
            for (i,s,k),u in H.items():
                for x,w in zip(X,N.w@u):insert(i,s,x,w*np.array(coef))
            yield X,d,H
    P=Propagate(N).all(gen())
    for i,M in P.end.items():
        for x,w in M.items():diff[i,x]-=w
    for (i,s,k),G in P.G.items():
        for x,u in G.items():insert(i,s,x,-(u@N.w)*rates(x)/h)
    err=max(float(np.max(abs(v)))for v in diff.values())
    assert err<1e-7,err
    return P,dict(joint_forward_keys=3*len(diff),max_forward_difference=err)
def cross(W):
    # Same action as an undifferentiated D times tagged Wick terms, or
    # normal ordered once with the derivative included in the annihilators.
    G={}
    rows=Counter()
    for x,a in st.first().items():
        if not x or len(x)>9:continue
        U=tuple(v for v in x if v!=z.zero)
        if len(U)>5:continue
        j=len(x)-len(U)
        if U not in G and len(G)>=72:continue
        A=G.setdefault(U,np.zeros((3,1)))
        A[j//2,0]=a
        for k,c in Counter(x).items():
            v=list(x);v.remove(k)
            rows[st.tagged(k,tuple(v))]+=a*c
    b=st.charge(rows,{})
    H=next(jt.grams([(None,G)],tuple(G),tuple(range(48)),W,{'all':lambda a,b:True}))[2][:,:,:,:,0]
    cm2=H[0,0,0,0]
    H[0,0,0,0]=0.
    norm=np.sqrt(np.maximum(0,np.trace(H,axis1=2,axis2=3).sum(axis=1)))
    near(cm2,b['center']**2,1e-9)
    near(norm.tolist(),b['partial'],1e-9)
    return dict(checked_words=len(G),constant_square=float(cm2),partial=norm.tolist())
def both(P,W,full):
    v=defaultdict(dict);y=defaultdict(dict)
    groups=defaultdict(list)
    for key,G in P.G.items():
        i,s,k=key
        groups[i,tuple(x for x,r in s)].append((key,G))
    sel=jt.variants if full else {'all':jt.variants['all']}
    for (i,e),H in groups.items():
        X=sorted(set(x for key,G in H for x in G))
        for key,t,B in jt.grams(H,X,stab((i,)+e),W,sel):
            v[t][shape_name(*key)]=jt.cost(P.N,key,B)
            y[t][shape_name(*key)]=jt.yprice(P.N,key,B)
    a=frozen('joint10.json');b=frozen('band10.json')
    for t in sel:
        near(jt.account(v[t]),a[t])
        near(jt.final(y[t]),b[t])
def reproduce(src=None,full=False):
    N=Nodes(10)
    book=Counter()
    fees={}
    def source():
        for E,t in groups().items():
            X,d,A,_=N.project(E,t)
            K,H,e=N.reverse(E,X,A)
            book.update(K)
            fees.update(price4(N,X,d,H))
            yield X,d,H
    P,d=transfer(N,src or source())
    if src is None:
        near(fees,frozen('pilot10.json')['shape_fees'])
        expected={tuple(st.modes[i]for i in bytes.fromhex(word)):(int(a)+int(b))*.5e6/z.grid for word,a,b in read('density_next/coeff.json')}
        assert max(abs(book[k]-expected.get(k,0))for k in book.keys()|expected.keys())<1e-6
    d.update(report(P))
    z.general.cache_clear()
    gc.collect()
    W=jt.spectra()
    d['cross']=cross(W)
    print(json.dumps(d,indent=1),flush=True)
    if src is None:
        both(P,W,full)
        del W
        gc.collect()
        near(st.report0(P),frozen('static10.json'))
        near(st.interface(P)[0],frozen('endpoint10.json'))
        near(roots.mass(P),frozen('roots10.json'))
    return d
if __name__=='__main__':
    d=reproduce(full='--full'in sys.argv)
    near(d,frozen('audit.json'))
    print('floating cross-checks passed')
