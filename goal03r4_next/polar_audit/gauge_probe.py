"""Pilot only. Existing first 128 static points of the old four-label run.
No random physical dynamics. Uses clipped true and comparison drifts.
"""
import os,sys
from pathlib import Path
root=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(root/'goal03r4_next/gauge'))
from pilot import fields,real,fourier,K,np,st
from gauge_triplets import labels,rep,vertices
from gauge_codes import xor_bits
import math
enc=[40,40,26,29,53,30,25,21,37,23,15,57,61,36,49,7,7,27,19,33,51,21,0,35,22,50,17,50,59,45,52,51,20,62,36,7,25,57,54,52,50,31,2,27,44,6,8,39,30,31]
def groups():
    T=(K!=45).astype(int)
    V=np.isin(K,[27,81]).astype(int)
    W=np.isin(K,[18,45]).astype(int)
    lookup=np.array([xor_bits(enc[vertices.index(k)] for k in labels(tuple(r))) for r in st.wave],int)
    for k in (T+2*V,T+2*V+4*W,lookup):
        g=1<<int(max(k)).bit_length()
        group=np.array([[1-2*((int(i)&int(a)).bit_count()%2) for i in k] for a in range(g)])
        assert len(set(tuple(row) for row in group))==g
        assert np.all(group==group[:,::-1])
        yield group
def field(x,actions):
    # Rows are static shifted calibration points, columns hidden orbit.
    p,q,D,N=map(np.stack,zip(*(fields(x*a) for a in actions)))
    D=math.sqrt(.00025)*real(D*actions[:,None])
    N=math.sqrt(.00025)*real(N*actions[:,None])
    M=D+N
    N/=np.maximum(1.,np.linalg.norm(N,axis=2)/math.sqrt(.025))[:,:,None]
    m=M.mean(0)
    m/=np.maximum(1.,np.linalg.norm(m,axis=1)/math.sqrt(.00025)/7.5)[:,None]
    return p.T,q.T,(M-N).transpose(1,0,2),N.transpose(1,0,2),m
def Kbound(R2,v):
    # Variance is positive in this pilot. Formula includes both limits.
    v=np.minimum(v,R2)
    t=np.ones_like(R2)
    np.divide(v,R2,out=t,where=R2>0)
    x=np.full_like(R2,2.)
    mask=(t<1-1e-12)&(v>0)
    x[mask]=(t[mask]**2-1)/np.log(t[mask])
    return np.where(v==0,0.,R2*x)
def pairnorm2(A):
    G=A@A.transpose(0,2,1)
    m=np.diagonal(G,axis1=1,axis2=2)
    return (m[:,:,None]+m[:,None,:]-2*G).max((1,2))
def boxes(A,B,C,D,E,p,q):
    # Sup A x²+B y²+2Cxy+2Dx+2Ey on [0,p] x [0,q].
    def z(u,v,R):
        out=np.full_like(v,R)
        np.divide(v,-u,out=out,where=u*R+v<0)
        return out
    def val(x,y):return A*x*x+B*y*y+2*C*x*y+2*D*x+2*E*y
    rows=[]
    for x in (0,p):rows.append(val(x,z(B,E+C*x,q)))
    for y in (0,q):rows.append(val(z(A,D+C*y,p),y))
    det=A*B-C*C
    mask=(A<0)&(det>0)
    den=np.where(mask,det,1.)
    x=(C*E-B*D)/den
    y=(C*D-A*E)/den
    rows.append(val(x.clip(0,p),y.clip(0,q)))
    return np.maximum.reduce(rows)
def assess(item):
    p,q,D,N,m=item
    n,g=p.shape
    r=p/p.sum(1,keepdims=True)
    t=q/q.sum(1,keepdims=True)
    avg=lambda r,v:(r*v).sum(1)
    amp=lambda x:np.sum(x*x,axis=-1)
    weight=p.mean(1)
    C=avg(r,np.log(r/t))
    J=avg(r,np.log(r*g))
    true0=avg(r,amp(D))
    true1=avg(r,amp(D+N-m[:,None]))
    vis=amp((r[:,:,None]*D+(r-t)[:,:,None]*N).sum(1))
    d=D.mean(1)
    d0=amp(d)
    X=D-d[:,None]
    X2=amp(X)
    R2=X2.max(1)
    v=np.linalg.eigvalsh(X@X.transpose(0,2,1)/g)[:,-1]
    K=Kbound(R2,v)
    L=pairnorm2(N)/2
    T=np.einsum('ijk,ik->ij',X,d)**2
    kd=Kbound(T.max(1),T.mean(1))
    ld=np.ptp(np.einsum('ijk,ik->ij',N,d),axis=1)**2/2
    G=N@X.transpose(0,2,1)
    cr=Kbound((np.ptp(G,axis=1)**2).max(1),pairnorm2(G)/g)/2
    sq=np.sqrt
    e=np.stack([d0,vis,true0,true1,C,J,K,L],axis=1)
    w=lambda v:np.average(v,axis=0,weights=weight)
    print('group',g,'weighted d0, visible, D, M, C, J, K, L')
    print(*w(e))
    results=[]
    for a in [.003,.005,.008,.012,.016,.024,.032,.05]:
        for b in [.0006,.001,.00175,.0024,.003,.0045,.006,.009]:
            A=K-b;B=L-a;cross=sq(np.minimum(cr,K*L))
            U=d0+boxes(A,B,cross,sq(kd),sq(ld),sq(np.log(g)),sq(2))
            assert np.all(U+a*C+b*J+1e-10>=vis)
            S=(1-(1-a)**16)/a
            init0=np.average(C*a*S+J*b*S,weights=weight)
            step=w(S*(U+(a*true0+b*true1)/2)+(16-S)*(true0+b/a*true1))
            linear=w(U)
            rel=w((A<0)&(B<0)&(A*B>cross**2))
            cost=init0+step
            results.append((cost,a,b,init0,step,linear,rel))
            if a==.008 and b==.00175:print('default',*results[-1])
    print('best, cost, a, b, init C J, local, U, interior fraction',*min(results))
def main():
    np.set_printoptions(precision=8)
    rng=np.random.default_rng(np.random.SeedSequence([12907383292151729344310818827,0]))
    x=fourier(rng.standard_normal((256,123)))/np.sqrt(K+1.6)
    assert np.all(np.array([sum(i*i for i in k)*9 for k in st.wave])==K)
    for actions in groups():
        items=[field(x[i:i+32],actions) for i in range(0,128,32)]
        assess(tuple(map(np.concatenate,zip(*items))))
if __name__=='__main__':
    assert __debug__
    main()
