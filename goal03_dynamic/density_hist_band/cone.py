"""Stationary dual on all known negative rows with residual mass penalty."""
from rows import *
import itertools
from math import ceil
from functools import lru_cache
P=1<<40
X=10**18
D=10**12
Y=10**20
k=F(357,1000)
d=k*144-F('43.27802432937124')
B0=read('density_hist_radius/357')
assert F(B0['d'])==d
@cache
def reference():
    f=read('density_hist_radius/357_forms')
    v=[D]+B0['point']
    rhs=[sum(t*y for t,y in zip(v,a))for a in zip(*f['rhs'])]
    cost=[sum(abs(t)*y for t,y in zip(v,a))for a in zip(*f['width'])]
    return rhs,cost
def ur(t):
    a=isqrt(t.numerator*10**60//t.denominator)
    return F(a+(a*a*t.denominator<t.numerator*10**60),10**30)
def out(t):
    z=ceil(t*10**24)
    return ('-'if z<0 else '')+str(abs(z)//10**24)+'.'+str(abs(z)%10**24).zfill(24)
def budget(cam,tag):
    new=read('density_hist_band/low6')[cam][tag]
    old=read('density_hist_join/checked')[cam][tag]
    high={6:F(new['high'])}
    high.update({j:F(t)for j,t in enumerate(old['tail'],7)})
    dep=read('density_hist_seven/'+cam)[tag]
    high[7]=F(dep['mass'])
    assert high[7]==F(sum(dep['nums']),3*10**36)
    cols=read('density_hist_eight/'+cam)[tag]
    assert len(cols)==4551
    table={h:(F(v,new['den']),F(e,new['den']),F(w,48))for h,(w,v,e)in new['neg'].items()}
    for h,o,x,e,l in cols:
        n=len(h)//2
        assert 7<=n<=12 and h not in table and l>=0
        wt=F(prod(factorial(j)for j in Counter(bytes.fromhex(h)).values()),o)
        z=F(4,10**18)
        table[h]=(z*x,z*e,wt)
        if n==7:high[n]-=wt*(z*(abs(x)+e))**2
        else:high[n]-=wt*(z*l)**2
    assert high[7]==F(sum(dep['nums'][7:]),3*10**36) and min(high.values())>=0,high[7]
    source=[]
    total=F(old['center'])+F(old['width'])
    for h,p,r,_ in read('density_hist_band/rows'):
        if len(h)//2>12:continue
        x,e,w=table.pop(h)
        root=ur(w)
        source.append((x*root,e*root+abs(x)*F(1,10**30)))
    assert len(source)==6051 and not table
    return total,source,high
def matrix(space):
    words,i,j,x=band(space)
    rows=read('density_hist_band/rows')
    assert [w.hex()for w in words]==[h for h,p,q,r in rows]
    mask=np.array([len(w)<=12 for w in words])
    ids=mask.cumsum()-1
    sub=mask[i]
    return np.stack([ids[i[sub]],j[sub],x[sub]],axis=1),[(p,r)for (h,p,r,_),use in zip(rows,mask)if use]
def proposed(space,E,neg):
    from scipy.sparse import coo_matrix
    from scipy.sparse.linalg import LinearOperator,cg
    from scipy.linalg import cho_solve
    from scipy.linalg.lapack import dpotrf
    sys.path.insert(0,str(here.parent/'density_outer'))
    import signed as s
    m=s.matrix(space)
    M=np.empty(m.shape,dtype='d',order='F')
    for j in range(0,7959,128):M[j:j+128]=m[j:j+128]
    del m
    M/=P
    C,ok=dpotrf(M,lower=1,clean=0,overwrite_a=True)
    assert ok==0 and np.shares_memory(C,M)
    mat=coo_matrix((E[:,2]/P,(E[:,0],E[:,1])),shape=(len(neg),7959)).tocsr()
    def solve(v):return cho_solve((C,True),v,check_finite=False)
    c=np.array(reference()[0],float)/(P*D*D)
    de=np.array([t/500 for t,r in neg])
    src=np.array([r/Y for t,r in neg])
    a=float(k/d)
    u=solve(c)
    z=src+mat@u
    b=float(B0['raw'])+c@u
    H=LinearOperator((len(z),len(z)),lambda y:mat@solve(mat.T@y)+(a*de-1)*y,dtype='d')
    pre=LinearOperator(H.shape,lambda y:y/(.001+a*de),dtype='d')
    def go(v):
        cnt=[]
        y,info=cg(H,v,M=pre,rtol=1e-8,maxiter=40,callback=lambda x:cnt.append(1))
        print('CG',info,len(cnt),np.linalg.norm(H@y-v),flush=True)
        return y
    y0=go(z)
    print('base',b,b-z@y0,flush=True)
    out={}
    for cam in 'AB':
        out[cam]={}
        for tag in ('plus','minus'):
            center,source,hi=budget(cam,tag)
            f=np.array([float(x) for x,e in source])
            v=a*de**.5*f
            y1=go(v)
            top=b-z@y0
            bot=a*(f@f+float(sum(hi.values())))-v@y1
            tau=(top/bot)**.5
            y=-y0-tau*y1
            g=c+mat.T@y
            yi=[round(t*D)for t in y.tolist()]
            xi=[round(t*X)for t in solve(g).tolist()]
            out[cam][tag]=dict(y=yi,x=xi,tau=round(float(tau)*D))
            fee=(float(B0['raw'])+2*y@src-y@y+g@solve(g)+a*((tau*f+de**.5*y)@(tau*f+de**.5*y)+tau**2*float(sum(hi.values()))))/(4*float(k)*tau)
            print(cam,tag,float(sum(hi.values())),float(f@f),bot,tau,fee,float(center)+fee,flush=True)
    return out
if __name__=='__main__':
    space=Path(sys.argv[1])
    E,neg=matrix(space)
    print(E.shape,len(neg),flush=True)
    for cam in 'AB':
        for tag in ('plus','minus'):
            t,u,h=budget(cam,tag)
            print(cam,tag,float(t),[float(x)for x in h.values()],flush=True)
    if '--try'in sys.argv:
        obj=proposed(space,E,neg)
        if '--save'in sys.argv:
            with (here/'trial.json.gz').open('xb')as f:
                f.write(gzip.compress(json.dumps(obj,separators=(',',':')).encode(),mtime=0))
