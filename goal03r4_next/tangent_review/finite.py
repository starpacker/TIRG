"""Six-state analogue of transport. Exact state, record and exposure moments.
Reuse only the prior integer transition test and the readout definitions.
"""
from pathlib import Path
import numpy as np
import sys,math
from itertools import product
from fractions import Fraction as F
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'goal03r3/fold'))
from exact import chain,read
n=6;one=np.ones(n,dtype=object);S=100
def marks():
    K,A=chain(0)
    T=np.stack([chain(s)[0] for s in (1,-1)])
    B=np.stack([chain(s)[1] for s in (1,-1)])
    R=408-A.sum(1);U=408-B.sum(2)
    assert min(R)>0 and np.array_equal(K,K.T) and min(A.flat)>0
    # A tilted transition on rejection moves back to its source while its
    # likelihood still uses the rejected proposal's actual destination.
    rows=[]
    for i,j in product(range(n),repeat=2):
        same=i//3==j//3
        a=(j-i)%3
        q=12*([9,12,4][a] if same else 3)
        x=(1-2*(i//3))*(1+i%3)*[0,1,-3][a] if same else 0
        w=np.array([12+x,12-x],dtype=object)
        assert np.all(w*A[i,j]==12*B[:,i,j])
        for accept,mass in ((True,A[i,j]),(False,q-A[i,j])):
            if mass:rows.append((i,j if accept else i,mass,w,accept))
    assert len(rows)>36
    return K,A,T,B,R,U,rows
def check(arm,c):
    K,A,T,B,R,U,rows=marks()
    E=read(arm);H=np.zeros((n,n),dtype=object)
    for i in range(n):
        candidates=[j for j in range(n) if j!=i and np.array_equal(E[i],E[j])]
        assert len(candidates)==1
        H[i,candidates[0]]=i+1
        H[i,i]=-i-1
    assert all(H@one==0) and any(one@H)
    assert all(np.array_equal(H@np.diag(v),np.diag(v)@H) for v in E.T)
    # H/S is a test displacement. Its divergence under the uniform initial law
    # is (one @ H)/S. Both signs below are necessary.
    comm=H@K-K@H
    rder=H@R
    C=comm-np.diag(rder)
    assert any(rder) or len(set(R))==1
    c=np.array(c,dtype=object)
    # Build mark-dependent update matrices for v=(1,W+,W-,S*score).
    # H K-K H row has zero total. If r is constant, give acceptance another
    # visible-fiber-preserving shift on its diagonal to stress the reject atom.
    change=np.arange(1,7,dtype=object)
    C-=np.diag(change);rder+=change
    L=math.lcm(12,*R,*A.flat)
    trans=[]
    total=np.zeros((n,n,4,4),dtype=object)
    for i,j,mass,w,accept in rows:
        if accept:
            theta=np.r_[C[i,j],S*c*(B[:,i,j]-A[i,j])]
            den=A[i,j]
        else:
            theta=np.r_[rder[i],S*c*(U[:,i]-R[i])]
            den=R[i]
        Z=np.diag(np.array([L,L*w[0]//12,L*w[1]//12,L],dtype=object))
        Z[3,:3]=theta*(L//den)
        trans.append((i,j,mass,Z,accept))
        total[i,j]+=mass*Z
    assert np.all(total%L==0)
    total//=L
    assert np.array_equal(total[:,:,0,0],K)
    for k in (0,1):assert np.array_equal(total[:,:,k+1,k+1],T[k])
    assert np.array_equal(total[:,:,3,0],comm)
    assert np.all(total[:,:,3,:3].sum(1)==0)
    # Compute the unconditional score square directly, independently summing
    # the initial square plus accepted and rejected second moments.
    init=np.column_stack((one,one,one,-one@H))
    m=init[:,:,None]*init[:,None,:]
    sums=[m[:,3,3].sum(),0,0]
    for i in range(64):
        out=np.zeros_like(m)
        sums=[z*(408*L*L) for z in sums]
        for a,j,rate,Z,accept in trans:
            d=Z[3,:3]
            sums[1 if accept else 2]+=rate*(d@m[a,:3,:3]@d)
            out[j]+=rate*(Z@m[a]@Z.T)
        m=out
        assert sum(sums)==m[:,3,3].sum()
    den=6*(408*L*L)**64*S*S
    assert min(sums)>0
    upper=F(sum(sums),den)
    # Enumerate every five-frame movie, retaining all first 48 steps.
    block=total.transpose(0,3,1,2).reshape(24,24)
    data={():init.reshape(-1)@np.linalg.matrix_power(block,48)}
    B4=np.linalg.matrix_power(block,4)
    for j in range(5):
        nxt={}
        for prefix,base in data.items():
            if j:base=base@B4
            for k,row in enumerate(E.T):
                nxt[prefix+(k,)]=(base.reshape(n,4)*row[:,None]).reshape(-1)
        data=nxt
    values={key:row.reshape(n,4).sum(0) for key,row in data.items()}
    assert len(values)==243
    N=6*408**64*10**5
    assert (sum(values.values())==[N,N,N,0]).all()
    q=F(0)
    for key,(zero,plus,minus,s) in values.items():
        assert zero==values[key[::-1]][0]
        assert (s==S*(c[0]*(plus-zero)+c[1]*(minus-zero)))
        if arm=='A':assert plus==minus
        q+=F(s*s,S*S*zero*N)
    assert any(v[1]!=v[2] for v in values.values())==(arm=='B')
    assert (q==0)==(arm=='A' and c.sum()==0)
    assert q<=upper
    print(arm,tuple(c),'chi2, transported upper, initial, accepted, rejected',
          *map(float,[q,upper]+[F(z,den) for z in sums]))
def main():
    for arm in 'AB':
        for c in [(1,0),(1,1),(1,-1)]:check(arm,c)
if __name__=='__main__':
    assert __debug__
    main()
