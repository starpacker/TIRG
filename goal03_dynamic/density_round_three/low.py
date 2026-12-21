"""Low explicit return. Reprice table Gram reductions including the defect of the saved lag controls."""
from norms3 import *
from lowprice import moving,direct_positive
def latest(E,D):
    P,eps=render(E,4,Time(18))
    out={}
    for t,v in P.items():
        U=np.vstack([v.reshape(-1,18),np.eye(18)])
        wt=np.r_[np.full(148,1./148),np.full(18,.001)]
        V=np.zeros((8,len(U)))
        for n,row in D.items():
            for M in row:
                cap=np.abs(U)@np.sqrt(np.diag(M))
                V[int(n)]+=np.sqrt(evaluate(U,M)+2.e-9*cap**2)
        out[t]=direct_positive(*key(t.replace('-','/')),V**2,wt,True).tolist()
    return out
def middle(A,D):
    op=np.asarray(read(local/'middle5.json')['op'])
    out={}
    for k in range(3):
        V=np.zeros((8,180))
        for n,d in D.items():
            rates=np.array(d['rates'])
            gram=np.array(d['gram'])
            X,R=moving(A,rates,k,4,43)
            assert np.max(R)<1.e-11
            norm=np.sqrt(np.diagonal(gram,axis1=1,axis2=2))
            tail=1.e-8*np.linalg.norm(norm.sum(axis=1))
            cap=np.einsum('ijk,ik->ij',abs(X),norm)
            sq=np.maximum(0.,np.einsum('nts,nsj,ntj->t',X,gram,X))
            V[int(n)]=np.sqrt(sq+2.e-9*(cap**2).sum(axis=0))+tail
        levels=(op@V)**2
        for u,i in enumerate(A):
            s=tuple((a,0)for a in A[:u]+A[u+1:])
            t=f.shape_name(i,s,k)
            y=direct_positive(i,s,k,levels,np.full(180,1./180),True)
            if t not in out:out[t]=np.zeros(4)
            out[t][:3]+=y[:3];out[t][3]=y[3]
    return out
def main():
    late={};mid={}
    raw=read(root3/'lower.json')
    for E in selected():
        base=raw[code(E)]
        late.update(latest(E,base['latest']))
        for A in intermediate(E):mid.update(middle(A,base['middle'][code(A)]))
    L=aggregate(late,lambda _:True)
    M=aggregate(mid,lambda _:True)
    fixed=read(stage/'response.json')['parts']['end']
    W=np.array(fixed['matrix'])
    W[:,:3]*=1.00000001
    W[:,:3]+=np.array(L['matrix'])[:,:3]+np.array(M['matrix'])[:,:3]
    return dict(late=L,middle=M,total=fees(W))
if __name__=='__main__':
    y=main()
    print(y['total'])
    dest=base3/'low.json'
    if '--store'in sys.argv:
        with dest.open('x')as fp:json.dump(y,fp,indent=1);fp.write('\n')
    else:np.testing.assert_allclose(y['total']['matrix'],read(dest)['total']['matrix'],rtol=1.e-7)
