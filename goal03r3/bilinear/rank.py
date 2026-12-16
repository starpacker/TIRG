"""Exact ranks over a finite field for the rational interpolation system."""
from basis import *
from collections import Counter,defaultdict
p=1000003
def rank(R):
    A=np.array(R,dtype=np.int64).T%p
    j=0
    for i in range(A.shape[0]):
        t=np.nonzero(A[i,j:])[0]
        if not len(t):continue
        u=t[0]+j
        A[:,[j,u]]=A[:,[u,j]]
        A[i:,j]=A[i:,j]*pow(int(A[i,j]),-1,p)%p
        A[i:,j+1:]=(A[i:,j+1:]-A[i:,j,None]*A[i,j+1:])%p
        j+=1
        if j==A.shape[1]:break
    return j
def verify():
    assert all(p%r for r in range(2,1001))
    def damp(sub):
        val=1
        for j,u in enumerate(sub):
            if u:val=val*(100000-267-900*int(sq[j]))*pow(100000,-1,p)%p
        return (47*val+3)*pow(50,-1,p)%p
    lam=[damp(s) for s in subset]
    Z=defaultdict(lambda:[0]*186)
    cols=defaultdict(lambda:[0]*186)
    for i,row in enumerate(((4*both[:,None,:]>rset[None,:,None])@np.array([6,3,1,1])).tolist()):
        a=[1]*17;b=[1]*17
        for j in range(16):
            a[j+1]=a[j]*lam[11-row[j]]%p
            b[15-j]=b[16-j]*lam[row[15-j]]%p
        u=i%186
        sign=1 if i<186 else -1
        Z[-1,0][u]+=sign*b[0]
        for j in range(4):
            Z[j,row[4*j]][u]+=sign*a[4*j]*b[4*j+4]%p
        for s in range(12):
            y=11-row[s]
            if not y:continue
            for r in range(4*(s//4+1),16):
                v=row[r]
                if not v:break
                w=sign*a[s]*b[r+1]%p
                cnt=Counter(row[s+1:r])
                cols[0,y,v,()][u]+=w
                cols[1,y,v,()][u]+=w*(s-7)
                cols[2,y,v,()][u]+=w*((s-7)*(s-8)//2)
                for j,m in cnt.items():
                    cols[0,y,v,(j,)][u]+=w*m
                    cols[1,y,v,(j,)][u]+=w*m*(s-7)
                    cols[0,y,v,(j,j)][u]+=w*(m*(m-1)//2)
                    for l,n in cnt.items():
                        if l<j:cols[0,y,v,(j,l)][u]+=w*n*m
    R=list(Z.values())
    assert rank(R)==22
    print('prime',p,'operator rows',len(R),'rank',rank(R))
    for order,expected in [(1,70),(2,171),(0,186)]:
        rows=[v for (e,i,j,t),v in cols.items() if e+len(t)==order]
        R+=rows
        assert rank(R)==expected
        print('order',order,'added',len(rows),'aggregate rank',rank(R))
if __name__=='__main__':verify()
