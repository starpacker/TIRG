"""Restricted dual through inverses of the positive weighted Gram blocks."""
from laguerre import *
from itertools import product
from collections import Counter
def jacobi(d,j):
    n=np.arange(j+1)
    M=np.diag(2*n+1.+d)
    side=np.sqrt(n[1:]*(n[1:]+d))
    return M+np.diag(side,1)+np.diag(side,-1)
@cache
def simplex(d,n):
    if d==0:return ((),)
    return tuple((i,)+v for i in range(n+1)for v in simplex(d-1,n-i))
@cache
def gaps(d,n):
    if d==0:return ((),)
    return tuple((i,)+v for i in range(-n,n+1)for v in gaps(d-1,n-abs(i)))
@cache
def blocked(gap,pairs,grade):
    h=np.array(simplex(len(gap),grade),int)
    G=np.zeros((len(h),len(h)))
    for pair in pairs:
        M=np.ones_like(G)
        for i,g in enumerate(gap):
            power=pair.count(i)
            J=jacobi(abs(g),grade+power)
            if power:J=np.linalg.matrix_power(J,power)
            else:J=np.eye(len(J))
            M*=J[h[:,i,None],h[None,:,i]]
        G+=M/len(pairs)
    return h,np.linalg.inv(G)
def orbit(E,read,nav):
    k=active(E)
    i=idx[read[0]]
    j=idx[read[-1]]
    vals=sorted(set(tuple(int(sym[t,idx[g]])for g in read)for t in f.stab((k,))))
    choose=[(i,)if len(read)==1 else(i,j)]
    s=set(choose[0])
    for val in vals:
        if val in choose:continue
        if len(s|set(val))<=nav:
            choose.append(val);s.update(val)
    if set(122-x for x in s)&s:
        raise ValueError('Repeated orientations should share one complex plane')
    labels=tuple(sorted(s))
    return labels,tuple(tuple(labels.index(k)for k in row)for row in choose)
def objectives(c,t):
    num=len(t['betas']);v=np.zeros((4,num,18))
    for s,d in t['features'][c].items():
        n=int(s)if len(s)==1 else sum(map(int,s))-1
        for m in range(6,10):
            h=m-n+1
            if 0<=h<=3:v[m-6]+=np.array(d)[:,h,:]
    return v.reshape(-1,18)
def covariances(beta,s,locations):
    dots=np.unique(locations,axis=0)
    index={tuple(v):i for i,v in enumerate(dots)}
    c=np.zeros((10,len(dots),len(beta),len(beta)))
    coords=tuple(dots.T)
    for j,b in enumerate(beta):
        for k in range(j+1):
            h=trials(b+beta[k])*iv
            for a in s:h[a]=h[122-a]=0.
            X=np.zeros((32,32,32))
            X[tuple(f.ix.T)]=h
            kernel=np.fft.fftn(X)
            W=np.ones_like(kernel)
            for m in range(10):
                Y=np.fft.ifftn(W).real[coords]
                c[m,:,j,k]=c[m,:,k,j]=np.maximum(Y,0.)
                W*=kernel/(m+1)
    return c,index
def dual(E,read,betas,data,nav):
    s,pairs=orbit(E,read,nav)
    nh=len(s)
    assert nh<=4
    delta=np.array(gaps(nh,9))
    positions=np.array(active(E))[None,:]-delta@f.ix[list(s)]
    c,index=covariances(betas,s,positions)
    V=np.stack([trials(b)[list(s)]for b in betas])*np.sqrt(iv[list(s)])
    fact=np.array([factorial(j)for j in range(10)])
    d=len(betas)
    matrix=np.zeros((4,d,4,d))
    for g,place in zip(delta,positions):
        state=index[tuple(place)]
        mass=sum(abs(g))
        for r in range(10-mass):
            if r+mass+2*((9-r-mass)//2)<6:continue
            Y=c[r,state]
            if Y.max()<1.e-25:continue
            h,L=blocked(tuple(abs(g)),pairs,(9-r-mass)//2)
            grade=r+mass+2*h.sum(axis=1)
            val=np.prod(V[None,:,:]**((2*h+abs(g))[:,None,:]),axis=2)
            val/=np.sqrt((fact[h]*fact[h+abs(g)]).prod(axis=1))[:,None]
            B=np.zeros((len(h),4,d))
            keep=grade>=6
            B[np.nonzero(keep)[0],grade[keep]-6]=val[keep]
            H=B.reshape(len(h),4*d)
            matrix+=(H.T@L@H).reshape(4,d,4,d)*Y[None,:,None,:]
    full=matrix.reshape(4*d,4*d)/prod(iv[idx[g]]for g in read)
    eig=np.linalg.eigvalsh(full)
    assert eig[0]>0
    F=objectives(code(E),data)
    fld=np.linalg.solve(np.linalg.cholesky(full),F)
    return fld.T@fld,eig[-1]/eig[0],len(pairs)
def screen(data,nav=2):
    N=Time(18)
    rows={};blocks={};diagnostics={}
    for E in selected():
        u=data['prices'][code(E)]['gram']
        blocks[code(E)]={}
        for tag,T in N.assignment(E).items():
            t=tag.replace('-','/')
            i,s,k=key(t)
            H=np.zeros((10,len(T)))
            for h,G in u.items():H[int(h)]=np.maximum(0,np.einsum('ti,ij,tj->t',T,G,T))
            fee=direct(i,s,k,H)
            raw={}
            for sub in subsets(len(s)):
                read=tuple(s[j][0]for j in sub)
                floor=end_two(E,read)@H
                if sub:
                    if (E,read)not in blocks:
                        bound,cnd,sz=dual(E,read,data['betas'],data,nav)
                        blocks[E,read]=bound
                        blocks[code(E)][code(read)]=dict(m=bound.tolist(),condition=cnd,images=sz)
                    floor=np.maximum(floor,np.einsum('ti,ij,tj->t',T,blocks[E,read],T))
                raw[''.join(map(str,sub))]=np.sqrt(floor).tolist()
            x=cost4(t,raw,H)
            diagnostics[tag]=[fee[0],x]
            rows[tag]=[min(x,fee[0]),*fee[1:]]
        print(code(E),'ready',flush=True)
    z0=aggregate(rows,lambda _:True)
    print(z0,flush=True)
    return dict(matrix={s:c for s,c in blocks.items()if isinstance(s,str)},cases=diagnostics,movement=z0)
if __name__=='__main__':
    data=json.loads((site0/'dual.json').read_bytes())
    nav=4 if '--four'in sys.argv else 2
    r=screen(data,nav)
    path=site0/f'inverse{nav}.json'
    if '--store'in sys.argv:
        with path.open('x')as g:json.dump(r,g,separators=(',',':'));g.write('\n')
    else:
        old=json.loads(path.read_bytes())
        np.testing.assert_allclose(old['movement']['matrix'],r['movement']['matrix'],rtol=3.e-7)
