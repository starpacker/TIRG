"""Diagnostic only. No outward rounding. Check the unused low-frequency square."""
import os,sys
os.environ['OPENBLAS_NUM_THREADS']='1'
from pathlib import Path
where=Path(__file__).resolve().parent
sys.path.insert(0,str(where.parent/'density_adjoint4'))
import radius as r
from radius import c, np, json, sha256, k, ell
from scipy.linalg.lapack import dpotrf,dpotrs
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import cg,LinearOperator
from time import monotonic
from collections import Counter
alpha=ell/k
def Nrows(p,api,keys,resid):
    dic={};rr=[];cc=[];vv=[]
    for i in range(128):
        a=np.fromfile(p/('p'+str(i)),dtype=[('key','16u1'),('i','i8'),('v','i8')])
        z=a[(a['i']>0) | (a['key'].sum(axis=1)==0)]
        for key,j,x in z:
            if key[0]>8:continue
            word=bytes(key)
            H=bytes(sorted(bytes([61])*word[0]+bytes(j-1 for j in word[1:] if j)))
            if len(H)>8:continue
            rr.append(dic.setdefault(H,len(dic)));cc.append(abs(int(j))-1);vv.append(x/(2**40))
    lam=np.asarray([c.rate(H)/500 for H in dic])
    L=dict(zip(keys,resid))
    R=np.asarray([L[H] if len(H)<6 else api.sample(H,len(H))*(r.weight(H)*c.orbit(H))**.5 for H in dic])
    D=lam-144;D[lam==0]=2.88
    assert len(D)==2776 and sum(D>0)==1
    C=coo_matrix((vv,(rr,cc)),shape=(len(dic),7959)).tocsr()
    C=C.multiply((np.sqrt(abs(D))/D)[:,None]).tocsr()
    return lam,R,1/D,C
def init(space):
    keys,W,rates,B=r.load()
    stats,a,g,R=r.low(keys,W,rates,B)
    with r.native('support.c') as api:
        raw=r.init(api,a)
        v,st=r.rhs(api,keys,g,R,space)
        lam,L,D,C=Nrows(space,api,keys,R)
    assert np.isclose((L*D)@L,r.read('density_adjoint4/probe')['rows'][-1]['negative'])
    n=len(v)
    M=np.memmap(space/'mat',dtype='<i8',mode='r',shape=(n,n))
    assert sha256(M).hexdigest()==r.read('density_high/exact')['matrix_sha256']
    A=np.empty(M.shape,dtype='d',order='F')
    for i in range(0,n,80):A[i:i+80,:]=M[i:i+80,:]
    del M
    A/=2**40
    chol,info=dpotrf(A,lower=1,overwrite_a=1,clean=0)
    assert info==0
    def mi(b):
        y,info=dpotrs(chol,b,lower=1,overwrite_b=0)
        assert info==0
        return y
    return mi,v[:,-1],lam,L,D,C
def run(space):
    mi,v,lam,L,D,C=init(space)
    probe=r.read('density_adjoint4/probe')['rows'][-1]
    assert np.isclose(v@mi(v),probe['inverse'])
    ans=probe['sum'];out={'unchanged':ans/(4*k*ell)}
    f=D*L+C@mi(v)
    d=D+1/(alpha*np.where(lam==0,np.inf,lam))
    def m(x):
        return d*x+C@mi(C.T@x)
    s=np.sqrt(alpha*np.where(lam==0,100,lam))
    def mat(x):
        return s*m(x*s)
    n=len(lam)
    constant=(lam==0).astype(float)
    for name,t in [('mean',constant[:,None]),('mean and residual',np.column_stack((constant,L)))]:
        w=np.column_stack([m(x)for x in t.T])
        b=t.T@f
        out[name]=(ans-b@np.linalg.solve(t.T@w,b))/(4*k*ell)
    c=0
    def cb(x):
        nonlocal c
        c+=1
        if c<=6 or c%10==0:out[str(c)]=(ans-(s*f)@x)/(4*k*ell)
    y,info=cg(LinearOperator((n,n),matvec=mat,dtype='d'),s*f,rtol=1.e-6,atol=0,maxiter=50,callback=cb)
    y*=s
    out['count']=c
    out['optimized']=(ans-2*f@y+y@m(y))/(4*k*ell)
    print(json.dumps(out,indent=1))
if __name__=='__main__':
    run(Path(sys.argv[1]))
