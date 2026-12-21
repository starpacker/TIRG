"""Pointwise controls of the same cumulative kinetic split, without a time-frequency inequality."""
from major import *
def quadratic(H,X,Y):
    return np.einsum('knij,ktj,kti->knt',H,X,Y,optimize=True)
def psd(H,x,y):
    a=quadratic(H,x,x)
    b=quadratic(H,y,y)
    c=quadratic(H,x,y)
    return ((a-b)+np.sqrt(np.maximum((a+b)**2-4*c**2,0)))/2
def point(T,U,G,hi):
    out=quadratic(G[None],T[:1],T[:1])[0]
    x,y=T[1:],T[:-1]
    if len(x):
        R=np.cumsum(U[::-1],axis=0)[::-1][1:,None]
        L=np.cumsum(U,axis=0)[:-1,None]
        right=psd(R,x,y)*hi[:,None]
        left=psd(L,y,x)*hi[:,None]+quadratic(G[None],x,x)-quadratic(G[None],y,y)
        center=psd(G[None],x,y)
        out+=np.minimum(center,np.minimum(left,right)).sum(axis=0)
    out[-1]=quadratic(U[:,None],T,T).sum(axis=0)[0]
    assert out.min()>-1.e-12
    return np.maximum(out,0)
def add(s,tag,P,op):
    original=np.zeros((12,3,30))
    if tag==s:
        doc=json.loads((adj/'shape.json').read_bytes())['terms'][s]
        original=np.array(doc['singlet'])[:,1:]
        data=json.loads((adj/'pre.json').read_bytes())[s]['terms']
        tiny=float(data[str((7,7,1,1,0))])/min(weights)
        extra=np.zeros_like(original)
        rawop=np.asarray(json.loads((adj/'scale.json').read_bytes())['op'])
        extra[:,0]=rawop[:,7,None]*tiny
    else:
        doc=json.loads((adj/'expanded.json').read_bytes())['terms'][tag]
        extra=np.array(doc['contacts'])[:,1:]
        original=np.array(doc['matrix'])[:,1:]+extra
    M=np.zeros((len(branch),8,30))
    for j,k,T,U,G,hi,r,f0 in P:
        M[j]+=point(T,U,G,hi)*scale(branch[j][0])[:,None]**2
    R=extra.copy()
    for t in range(30):
        by=bill(np.sqrt(M[:,:,t]),op)
        for j,(m,r)in enumerate(branch):
            if m>=7:R[:,m-7,t]+=by[:,j]
    return np.minimum(R,original)
def material(ang,rh):
    caps={};compare={}
    for s in 'ad':
        by,op=main_terms(ang,s)
        table=sum(add(s,tag,pieces(ang,rh,s,tag)[0],op)for tag in by)
        original=lag.remainder(s)[:,1:]
        assert np.max(table-original)<1.e-10
        caps[s]=table.tolist()
        compare[s]=np.array([np.linalg.norm(z,axis=0)@weights for z in table.transpose(1,0,2)])/np.array([np.linalg.norm(z,axis=0)@weights for z in original.transpose(1,0,2)])
        print(s,compare[s],flush=True)
    return caps
def recost(caps):
    fixed=json.loads((own.parent/'density_lag_onepair/checked.json').read_bytes())
    low={s:lag.balance(d,s)['joint']for s,d in fixed['rows'].items()}
    high={s:np.sum(B,axis=1)for s,B in caps.items()}
    A=lag.price({s:M*M for s,M in high.items()})
    B=lag.price({s:(np.sqrt(np.pad(low[s],((0,3),(0,0))))+M)**2 for s,M in high.items()})
    old=json.loads((own/'timecuts.json').read_bytes())['budgets']
    def take(M,N):
        x=np.minimum(np.asarray(M['matrix']),N['matrix'])
        return fees(x)
    return dict(nodes_high=A,nodes_all=B,high=take(A,old['high']),all=take(B,old['all']))
if __name__=='__main__':
    file=own/'nodecheck.json'
    if len(sys.argv)>1:
        T=material(Path(sys.argv[1]),Path(sys.argv[2]))
        P=recost(T)
        if '--store'in sys.argv:
            with file.open('x')as g:json.dump(dict(caps=T,budgets=P),g,separators=(',',':'));g.write('\n')
    else:
        Z=json.loads(file.read_bytes())
        P=recost(Z['caps'])
        for k,r in P.items():np.testing.assert_allclose(r['matrix'],Z['budgets'][k]['matrix'])
    print(P)
