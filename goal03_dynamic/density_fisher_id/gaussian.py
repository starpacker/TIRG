"""Analytic Gaussian test of the two-sided identity. No sample paths."""
from pathlib import Path
import json
from mpmath import mp
mp.dps=75
base=Path(__file__).resolve().parent
def tr(x):return sum(x[i,i]for i in range(x.rows))
def norm(x):return max(map(abs,x))
def ric(a,b,c,p,t):
    # X' = aX+bY, Y'=cX-a'Y, P=XY^-1.
    n=p.rows
    m=mp.zeros(2*n)
    m[:n,:n]=a;m[:n,n:]=b
    m[n:,:n]=c;m[n:,n:]=-a.T
    t0=mp.expm(m*t)
    return (t0[:n,:n]*p+t0[:n,n:])*(t0[n:,:n]*p+t0[n:,n:])**-1
def grid(S,B,t,n):
    # Conditional covariance of stacked observations from the exact stationary kernel.
    F=mp.expm(B*(t/n))
    T=[mp.eye(B.rows)]
    for i in range(n):T.append(F*T[-1])
    M=mp.zeros(2*n,3);V=mp.zeros(2*n)
    for i in range(1,n+1):
        M[2*i-2:2*i,:]=T[i][:2,2:]
        for j in range(1,i+1):
            z=(T[i-j]*S-T[i]*S*T[j].T)[:2,:2]
            V[2*i-2:2*i,2*j-2:2*j]=z
            V[2*j-2:2*j,2*i-2:2*i]=z.T
    return M.T*(V**-1)*M
def dec(x):return mp.nstr(x,24)
def test():
    Q=mp.matrix([[7,1,1,0,-1],[1,11,0,-1,1],[1,0,10,1,0],[0,-1,1,15,-1],[-1,1,0,-1,20]])
    S=Q**-1
    R=mp.matrix([[0,3,-5,2,1],[0,0,4,-1,-3],[0,0,0,3,-2],[0,0,0,0,5],[0,0,0,0,0]])/20
    J=R-R.T
    B=(-mp.eye(5)+J)*Q;Br=(-mp.eye(5)-J)*Q
    assert norm(B*S+S*B.T+2*mp.eye(5))<1e-68
    assert norm(B*S-S*B.T)>mp.mpf('.4')
    P0=Q[2:,2:]**-1
    A=B[2:,2:];C=B[:2,2:]
    Am=Br[2:,2:];Cm=Br[:2,2:]
    assert min(mp.eigsy(-(A+A.T)/2,eigvals_only=True))>1
    I=mp.eye(3);z=mp.zeros(3)
    v=tr(C*P0*C.T);vm=tr(Cm*P0*Cm.T)
    gamma=tr(C*C.T)
    rows=[]
    err=mp.mpf(0)
    for w in ['0','.000001','.001','.004','.008','.016','.1','.5']:
        t=mp.mpf(w)
        P=ric(A,2*I,C.T*C/2,P0,t)
        H=ric(A,2*I,C.T*C/2,z,t)
        R=ric(Am,2*I,Cm.T*Cm/2,P0,t)
        K=ric(A.T,C.T*C/2,2*I,z,t)
        KK=R**-1-P0**-1
        # K solves the information equation for the dependence on the hidden initial state.
        fisher=tr(K)
        deriv=tr(C*(P-H)*C.T)/4
        rateplus=tr(C*(P0-P)*C.T);rateminus=tr(Cm*(P0-R)*Cm.T)
        E=mp.log(mp.det(P0)/mp.det(R))/2
        G=tr(C*H*C.T)/4
        dR=Am*R+R*Am.T+2*I-R*(Cm.T*Cm/2)*R
        err=max(err,norm(K-KK),abs(fisher-G),abs(rateplus-rateminus),
                abs(fisher+deriv+rateminus/4-v/4),abs(deriv+tr(R**-1*dR)/2))
        assert 0<=fisher<=min(v/4,gamma*(1-mp.exp(-2*t))/4)+1e-60
        rows.append(dict(t=w,information=dec(E),derivative=dec(deriv),posterior_gain=dec(rateplus),
                         fisher=dec(fisher),drop_correction=dec(v/4-deriv),
                         terminal_mse_quarter=dec(G),reverse_gain=dec(rateminus)))
    assert err<mp.mpf('1e-60')
    t=mp.mpf('.016')
    lim=ric(A.T,C.T*C/2,2*I,z,t)
    prev=z;trace={}
    for n in (1,2,4,8,16,32):
        V=grid(S,B,t,n)
        assert min(mp.eigsy(V-prev,eigvals_only=True))>-1e-60
        assert min(mp.eigsy(lim-V,eigvals_only=True))>-1e-60
        trace[n]=dec(tr(V));prev=V
    assert 0<tr(lim)-tr(V)<(tr(lim)-tr(grid(S,B,t,4)))/20
    return dict(Q=Q.tolist(),J20=(20*J).tolist(),forward_variance=dec(v),reverse_variance=dec(vm),
                initial_slope=dec(gamma/2),rows=rows,grid16=trace,continuous16=dec(tr(lim)),residual_below='1e-60')
if __name__=='__main__':
    item=json.loads(json.dumps(test(),default=int))
    p=base/'gaussian.json'
    print(json.dumps(item,indent=1))
    if p.exists():assert item==json.loads(p.read_bytes())
    else:
        with p.open('x')as f:json.dump(item,f,indent=1);f.write('\n')
