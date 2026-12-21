"""Spot checks by ordered high splits and a direct time identity for every grouped shape."""
from occ import *
from stop import collect,transfer,translated
from dual import trials
def close(E,N,rate,raw):
    R=transfer(len(raw),raw,rate)
    w=f.Nodes(10).w
    full=sum(w@M for M in raw)
    # Replace the true semigroup by identity.  Then its shifted drift is exactly the added OU rate.
    combined=R[0]+np.einsum('r,t,trk->rk',rate,np.tile(w,len(raw)),R[1:])
    return float(np.max(abs(combined-full))/max(np.max(abs(full)),1.))
def bisect(raw):
    N=f.Nodes(10)
    return [np.polynomial.legendre.legvander(N.u+j-1,9)@N.inv@T/2 for T in raw for j in range(2)]
def ordered_q(r,j):
    x=np.indices((123,)*(r-1)).reshape(r-1,-1).T
    grid=np.full(2*rad+1,-1,int)
    grid[rad+mom]=np.arange(123)
    tag=grid[rad+mom[j]-mom[x].sum(axis=1)]
    Q=np.column_stack([x,tag])[tag>=0]
    if r==2:g=-.412-.18*np.sum(f.ix[Q[:,0]]*f.ix[Q[:,1]],axis=1)
    else:g=-1./6
    return Q,(g*g)*iv[Q].prod(axis=1)*factorial(r)/iv[j]
def angle_trial(E,N,n,r):
    k=idx[active(E)]
    I=[(k,61,61,61),(k,61,0,122),(k,61,112,10)]if n==4 else [(k,61,61,61,61),(k,61,61,0,122),(k,11,111,103,19)]
    S=needed(E)
    B=np.stack([np.cos(k*N.x/5+.3*k)for k in (1,2,4)])
    cap=projection(E,np.array(I),B,n,r)
    T=op_series(N,9000*np.arange(64)+2974*(n+r-1))
    exact={s:np.zeros((18,18))for s in S}
    for h,w in zip(I,B):
        for j,a in enumerate(h):
            Q,W=ordered_q(r,a)
            J=np.column_stack([Q,np.repeat(np.delete(h,j)[None,:],len(Q),axis=0)])
            tot=K[J].sum(axis=1)
            angle=metric_occ(E,J)[0]
            v=T@w
            for s in S:
                y=np.bincount(tot,W*angle[s],minlength=64)*comb(n+r-1,r)
                exact[s]+=v.T@(y[:,None]*v)
    return float(max(np.max(abs(exact[s]-cap[s]))/max(np.max(abs(exact[s])),1e-35)for s in S))
def test():
    N=Time(18);_,delta=translated(.85)
    result={}
    for E in selected():
        i=code(E)
        r=np.concatenate([modes(E,u)/1000.+delta[u]for u in range(4,10)])
        result[i]=dict(time=max(close(E,N,r,H)for _,_,_,_,H in collect(E,N)),occ=max(angle_trial(E,N,n,q0)for n,q0 in [(4,3),(5,2),(5,3)]))
        result[i]['halved']=max(close(E,N,r/2,bisect(H))for _,_,_,_,H in collect(E,N))
        G=read(site/'counted.json')[i]
        from norms import transfers
        ref=transfers(E,N)
        err=[]
        for n,j,c,d in ((6,0,4,3),(6,1,5,2),(7,0,5,3)):
            M=ref[c,d]
            d=np.array(G[str(n)][j]['()'])
            err.append(np.linalg.norm(M-d)/np.linalg.norm(M))
        result[i]['empty']=float(max(err))
        print(i,result[i],flush=True)
    return result
if __name__=='__main__':
    x=test();p=site/'audit.json'
    assert all(t['time']<1e-10 and max(t[k]for k in ('empty','halved','occ'))<3e-11 for t in x.values())
    if '--store'in sys.argv:
        with p.open('x')as g:json.dump(x,g,indent=1);g.write('\n')
    else:
        old=read(p)
        for k,v in x.items():
            assert abs(old[k]['time']-v['time'])<3.e-12
