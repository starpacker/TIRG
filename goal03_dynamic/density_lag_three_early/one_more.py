"""Joint D4 time propagation to the root marker in the single-late sector.
Retain the true extra D5 remainder as an explicit unpaid quantity.
"""
from budget import *
from check import labels
from account import fees,charge
def rho(x):return int_exp(x,1.)
def schedules(E):
    for t,w in z.weights().items():
        e=canon((b,x)for b,x in zip(z.legs,t)if x<max(t))
        if tuple(b for b,x in e)!=E:continue
        a=max(x for b,x in e)
        assert all(x in (0,a)for b,x in e)
        yield e,max(t),a,float(w)
def terms(H,early,j,split):
    b=max(x for i,x in early)
    mid=tuple(idx[i]for l,(i,x)in enumerate(early)if j!=l and x==b and split)
    rem=tuple(idx[i]for l,(i,x)in enumerate(early)if j!=l and (x==0 or not split))
    i=early[j][0]
    G=sym[list(f.stab((i,)))]
    # For b=0 we call only with split False.
    assert not split or b
    for R,mask,a in labels(H,mid):
        rate=sum(int(q[j]) for j in R)if split else 0
        for V,m,c in labels(R,rem):
            if len(V)>3:continue
            out=min(tuple(sorted(int(g[j])for j in V))for g in G)
            yield out,rate,a*c
def factors(E,timer,root,T,b,w,split,rate):
    h=f.h
    if split:
        # y in [0,b], output rate applies after the b legs have been multiplied.
        L=sum(f.q(i)for i,t in root if t==0)
        val=b*np.exp(-h*b*L)*rho(h*b*(rate/1000-L))
        return 1e6/h*w*val*timer.interp(np.array([T-b]))[0]
    x=(T-b)*timer.quad.u
    d=np.exp(-h*sum(f.q(i)*(T-x-t)for i,t in root))
    return 1e6/h*w*(T-b)*(timer.quad.w*d)@timer.interp(x)
def condense(E,H,Y,timer):
    # Shared momentum before marker. Generate possible H with at least
    # (degree+2-3)/2 partners from early roots.
    # Reorient the late root along every coset before selecting readouts.
    reps={}
    for r in f.stab((active(E),)):
        inv=np.argsort(sym[r])
        key=tuple(inv[idx[k]]for k in E)
        reps.setdefault(key,r)
    assert len(reps)*len(f.stab(E))==len(f.stab((active(E),)))
    req=Counter()
    count=Counter()
    for e,T,b,w in schedules(E):
        for j,(i,r)in enumerate(e):
            rows=tuple(g for t,(g,x)in enumerate(e)if t!=j)
            for split in ([False,True]if b and r==0 else [False]):
                tag=i,tuple((g,int(split and x==b))for l,(g,x)in enumerate(e)if j!=l),split
                req[tag,e,j,T,b]+=w
    data=defaultdict(Counter)
    for tag,e,j,T,b in req:data[tag][e,j,T,b]+=req[tag,e,j,T,b]
    merged=defaultdict(Counter);individual={}
    for (i,slots,split),values in data.items():
        terms0=defaultdict(lambda:np.zeros(Y.shape[1]))
        e,j,_,_=next(iter(values))
        for rep in reps.values():
            xraw=np.where(H<0,-1,sym[rep][H].astype(int))
            keep=(xraw>=0).sum(axis=1)+2
            for c,k in Counter(122-idx[g]for g,_ in slots).items():
                keep-=2*np.minimum((xraw==c).sum(axis=1),k)
            for row in np.flatnonzero(keep<=3):
                W=canon(map(int,xraw[row][xraw[row]>=0]))
                for R,r,a in terms(W,e,j,split):terms0[r,R]+=Y[row]*(a/len(reps))
        capacity=Counter()
        for (e,j,T,b),w in values.items():
            target=Counter()
            rate0={}
            for (r,R),v in terms0.items():
                if r not in rate0:rate0[r]=factors(E,timer,e,T,b,w,split,r)
                target[R]+=v@rate0[r]
            capacity.update(target)
            individual[i,slots,e,j,T,b,split]=target
        merged[i].update(capacity)
    return merged,individual
def norms(i,c):
    d=np.zeros(4)
    for H,y in c.items():
        h=tuple(f.ms[k]for k in H)
        assert z.total(h+(i,))==z.zero
        d[len(h)]+=f.nu(h)*y*y/f.orbit(h,f.stab((i,)))[1]
    return np.sqrt(d)
def report(states):
    prior=json.loads((here/'signed3.json').read_bytes())
    out={};qty=defaultdict(Counter);price=[]
    for code0,(m,ls)in states.items():
        obj={}
        for i,c in m.items():
            a=sum((norms(i,d)for k,d in ls.items()if k[0]==i),np.zeros(4))
            b=norms(i,c)
            obj[f.abc[i]]=dict(separate=a.tolist(),combined=b.tolist())
            qty[i].update(c)
        out[code0]=obj
    joint={}
    for i in f.root:
        c=qty[i];b=norms(i,c)
        a=Counter(c)
        for H,x in prior[f.abc[i]].items():a[tuple(bytes.fromhex(H))]+=x[0]
        joint[f.abc[i]]=dict(D4=b.tolist(),after_prior=norms(i,a).tolist())
        price.append(charge((b*b)[:,None],i))
    return dict(by_group=out,merged=joint,charge=fees(price))
def run(n=18):
    time=Time(n);states={}
    for E in selected():
        p=np.load(tmp/(code(E)+'_D4.npz'))
        V=time.integrate(p['tag'],p['W'])
        states[code(E)]=condense(E,digest(p['tag'],5),V,time)
        print(code(E),'done',flush=True)
    return report(states)
if __name__=='__main__':
    data=run()
    print(data)
    dest=local/'arrival.json'
    if '--store'in sys.argv:
        with dest.open('x')as g:json.dump(data,g,indent=1);g.write('\n')
    else:
        old=json.loads(dest.read_bytes())
        np.testing.assert_allclose(data['charge']['fees'],old['charge']['fees'],rtol=2e-8)
