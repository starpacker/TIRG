"""Price t5>=last early frame; all 3 early slots at or before physical t5."""
from tracer import *
from budget import gram as simple_gram
from tighter import cost4
from charge4 import powers
def action(E,api,ops,d=18):
    N=Time(d)
    k=z0(E);src=np.load(tmp/(code(E)+'_D4.npz'))
    ids=src['tag']
    X=N.integrate(ids,src['W'])
    tag,Y=shift5(api,ops,(k,),decode(ids),X)
    return ids,X,tag,Y
def frame_prices(E,timer,ids,X,tag,Y):
    k=z0(E)
    h=digest(ids,5)
    out=digest(tag,5)
    n0,lam0,w0=metrics(ids,k)
    n,lam,w=metrics(tag,k)
    low=lowergrams(E,out,n,w,Y)
    R=force()
    A=defaultdict(list)
    for b,r in [(4,3),(5,2),(5,3)]:
        mask=n0==b;J=h[mask,-b:]
        weights=w0[mask]*(R[r,J]*q[J]/1000.).sum(axis=1)
        A[b+r-1].append(simple_gram(X[mask],weights)*comb(b+r-1,r))
    B={}
    for name,T in timer.assignment(E).items():
        y=np.maximum(0.,np.einsum('ti,nij,tj->nt',T,low,T))
        H=np.zeros((8,len(T)));H[:6]=y
        for j,rows in A.items():
            H[j]=sum(np.sqrt(np.maximum(0.,np.einsum('ti,ij,tj->t',T,r,T)))for r in rows)**2
        B[name]=H
    return B
def price(E,api,ops,d=18):
    N=Time(d)
    inp=action(E,api,ops,d)
    A=frame_prices(E,N,*inp)
    return {k:dict(full=direct(*key(k.replace('-','/')),v).tolist(),
                   partial=direct(*key(k.replace('-','/')),v[:6]).tolist(),
                   kernel=v.tolist())for k,v in A.items()}
def run():
    ops=spans_array((),raw());alpha={};X={}
    with native()as api:
        for E in selected():
            y=price(E,api,ops)
            X.update(y)
            print(code(E),len(y),flush=True)
    for k in ('partial','full'):
        alpha[k]=aggregate({t:v[k]for t,v in X.items()},lambda _:True)
    print(alpha)
    return dict(report=alpha,rows=X)
if __name__=='__main__':
    data=run()
    dest=local/'latest5.json'
    if '--store'in sys.argv:
        with dest.open('x')as g:json.dump(data,g,indent=1);g.write('\n')
    else:
        old=json.loads(dest.read_bytes())
        for k,r in data['report'].items():np.testing.assert_allclose(r['fees'],old['report'][k]['fees'],rtol=2e-8)
