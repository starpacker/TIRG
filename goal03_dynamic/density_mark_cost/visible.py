"""Upper-envelope pilot preserving visible-shell populations in the output symmetrizer."""
from trial import *
from math import comb,prod
from scipy.optimize import minimize
from itertools import product
import hashlib
@cache
def flag(x):
    a=sum(i*i for i in x)
    return np.array([a==1,a==2,a==5,a not in (1,2,5)],dtype=int)
def signature(H):return tuple(sum((flag(i)for i in H),np.zeros(4,dtype=int)))
@cache
def changes(x,y):
    n=tuple(a+b for a,b in zip(x,y))
    d=sum(y)
    for_free=[]
    for u in product(*(range(min(j,d)+1)for j in n)):
        if sum(u)==d:
            prob=prod(comb(j,k)for j,k in zip(n,u))/comb(sum(n),d)
            for_free.append((tuple(j-k for j,k in zip(n,u)),prob))
    assert abs(sum(t[1]for t in for_free)-1)<1e-10
    return for_free
@cache
def distribution(d,k):
    modes=[i for i in st.modes if i!=nz]
    row=defaultdict(lambda:np.zeros((2,2)))
    if d==2:
        a,b,c=st.profiles()[0][k]
        for x in modes:
            y=z.total((k,z.neg(x)))
            if y not in modes:continue
            vec=np.array([1/a,(z.dot(x,y)-b)/c if c>1.e-12 else 0.])
            row[signature((x,y))]+=np.outer(vec,vec)/(q(x)*q(y))
    else:
        a=st.profiles()[1][k]
        for x in modes:
            for y in modes:
                u=z.total((k,z.neg(x),z.neg(y)))
                if u not in modes:continue
                row[signature((x,y,u))][0,0]+=1/(a*a*q(x)*q(y)*q(u))
    S=sum(row.values())
    assert abs(S[0,0]-1)<1e-8 and abs(S[0,1])<1e-8
    return row
def finalize(v,labels,J):
    v=v.reshape(-1,J+4)
    first=np.zeros((12,J+4))
    blocks=defaultdict(lambda:np.zeros((2,2,J+4)))
    for (d,V,r),i in labels.items():
        if d==1:
            first[len(V)]+=v[i]**2
        elif r==0:
            h=signature(V)
            p=z.neg(z.total(V))if V else nz
            k=tuple(sorted(map(abs,p)))
            b=labels.get((d,V,1))
            vec=np.array([v[i],np.zeros_like(v[i])if b is None else v[b]])
            blocks[d,h,k]+=vec[:,None,:]*vec[None,:,:]
    first[0,0]=0
    table=defaultdict(lambda:np.zeros(J+4))
    for (d,h,k),u in blocks.items():
        for l,M in distribution(d,k).items():
            T=np.einsum('ab,abj->j',M,u)
            assert T.min()>-1e-11
            table[d,h,l]+=np.maximum(T,0)
    levels=[]
    for d in [2,3]:
        g=defaultdict(lambda:np.zeros((J+4,)))
        index={}
        for (dd,x,y),u in table.items():
            if dd!=d:continue
            a=index.setdefault(x,len(index));k=d+sum(x)
            for xp,w in changes(x,y):
                b=index.setdefault(xp,len(index))
                g[a,b,k]+=w*u
        ix,iy,n=np.asarray(list(g),dtype=int).T
        e=np.asarray(list(g.values()))
        levels.append((ix,iy,n,e,len(index)))
    ns=sum(l[-1]for l in levels)
    def fun(s,objective=True):
        base=np.sqrt(first)
        vec=[]
        off=0;part=[np.linalg.norm(base)]
        for ix,iy,n,e,m0 in levels:
            t=s[off:off+m0];off+=m0
            w=e*np.exp(t[iy]-t[ix])[:,None]
            c=np.zeros_like(base)
            np.add.at(c,n,w)
            c=np.sqrt(c)
            part.append(np.linalg.norm(c))
            base+=c
            vec.append((ix,iy,n,c,w,m0))
        if not objective:
            nh=np.arange(12)[:,None]+np.arange(J+4)[None,:]
            small=np.linalg.norm(base[nh<9])
            high=np.linalg.norm(base[nh>=9])
            rms=np.linalg.norm(base)
            sigma=.689263
            gamma=np.sqrt((5.251418-.565564)/26.2974)
            h=min(gamma,sigma*high/rms)
            charge=small*np.sqrt(sigma*sigma-h*h)+high*h
            return dict(rms=rms,parts=part,small=small,high=high,sigma=sigma,gamma=gamma,charge=charge)
        grad=[]
        for ix,iy,n,c,w,m0 in vec:
            term=((base/np.maximum(c,1e-10))[n]*w).sum(axis=1)
            grad.append(np.bincount(iy,term,minlength=m0)-np.bincount(ix,term,minlength=m0))
        return np.sum(base**2),np.concatenate(grad)
    y=np.zeros(ns)
    base=fun(y,False)
    assert abs(base['rms']-2.54664113859)<2e-4,base
    result=minimize(fun,y,method='L-BFGS-B',jac=True,bounds=[(-5,5)]*ns,options={'maxiter':50})
    return dict(vars=ns,base=base,final=fun(result.x,False))
if __name__=='__main__':
    file=None if len(sys.argv)<2 else sys.argv[1]
    W,S=rawdata(file)
    data=screen(W,S,finalize=finalize)
    print(json.dumps(data,indent=1))
    path=here1/'screen.json'
    if '--store'in sys.argv:
        with path.open('x',encoding='ascii')as fp:json.dump(data,fp,indent=1);fp.write('\n')
    elif path.exists():
        ref=json.loads(path.read_bytes())
        for name in ('rms','charge'):
            assert abs(ref['sym']['final'][name]-data['sym']['final'][name])<5e-4
