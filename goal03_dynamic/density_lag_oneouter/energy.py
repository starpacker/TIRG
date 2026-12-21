"""Mix the unitary-dilation ellipsoid with dissipation along the adjoint orbit."""
from core import *
def packages(s,by,op):
    out=[]
    for tag,G in by.items():
        for j,k,T,V in G:
            m,r=branch[j]
            kin=np.arange(max(1,k),min(9*m,k+9*r)+1)
            kin=kin[kin%2==(1 if s=='a'else 0)]
            for t,(a,b)in enumerate(hooks):
                # The unlabelled residual includes (1,0),(1,1); minimum output rank m-1.
                n=m-a+b if a else m-1
                u=kin-9*max(1,a)
                k0=1 if s=='a'else 2
                Kout=np.maximum(k0,u+(u-k0)%2)
                h=2*.004*(1-.68261479)*(2.974*(n-1)+9*(Kout-k0))
                assert min(h)>0
                out.append((tag,j,t,T@V[t],h))
    return out
def traceprice(data,op,W,diag,alpha,soft=1.):
    # For G=UU^T, vectors T_U. E = [(1-alpha) W^-1 + alpha * lambda M^-1]^-1.
    U=np.sqrt(diag)
    val,Q=np.linalg.eigh(U[:,None]*np.linalg.inv(W)*U[None,:])
    assert min(val)>0
    tags=sorted(set(t[0]for t in data))
    res={t:np.zeros((8,8))for t in tags}
    for tag,j,t,A,h in data:
        rows=Q.T@(U[:,None]*A)
        mat=rows.swapaxes(-1,-2)@(rows/((1-alpha)*val[None,:,None]+alpha*h[:,None,None]))
        if soft==0:
            res[tag][j,t]+=np.trace(mat[len(mat)//2]);continue
        C=mat[0]
        for H in mat[1:]:
            q=root(H-C)
            C+=q@q.T
        res[tag][j,t]+=np.trace(C)
    total=sum(lag0 for lag0 in [bill(np.sqrt(y),op).sum(axis=1)for y in res.values()])
    return total
def screen(work):
    old=json.loads((own/'baseline.json').read_bytes())
    for s in 'ad':
        by,op=main_terms(work,s)
        data=packages(s,by,op)
        row=old['data'][s]
        W=np.array(row['W'])*row['test']['factor']
        diag=weights*expansion(s)**2
        print(s,len(data),row['price']-row['extra'],flush=True)
        for a in (0.,.015,.06,.15,.3,.5,.8):
            r=traceprice(data,op,W,diag,a,soft=0.)
            print(a,np.linalg.norm(r),flush=True)
if __name__=='__main__':screen(Path(sys.argv[1]))
