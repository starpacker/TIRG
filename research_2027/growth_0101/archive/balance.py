"""Post-hoc stationarity audit. No evolution, no data outside the two development files."""
from fractions import Fraction as Q
from pathlib import Path
import argparse, hashlib, json
import numpy as np
from replay import SOURCES, a, features, predict


def separation(q,b,R,beta):
    # Exact rationals on stored binary64 values. The returned minima are rounded for display only.
    c = Q(4,3) if beta == .15625 else Q(17,10)
    cert = []
    for row, drift in zip(q,b):
        if R==4:
            h = sum(map(Q.from_float, map(float, drift))) / len(row)
            assert h > Q(3,10000)
        else:
            qb = sum((Q(float(x))-c)*Q(float(y)) for x,y in zip(row,drift))
            h = -(1+R**3*qb/len(row))
            assert h > Q(85,1000)
        cert.append(float(h))
    return cert


def tests(obs,R,beta,N):
    q,A,G,C,D4,B,E5,R2,Z,b,f,Lf=obs.transpose(2,0,1)
    D = R**-3
    c=a/9
    assert np.allclose(f,c*A/2+c**2*C/6,atol=1e-12,rtol=0)
    lap = (-a*G+c*beta*A+c**2*beta*C/2-c*(3*q*q*A+3*q*C+D4)/18
           -c**2*(3*q*q*C+3*q*B+E5)/36+a*c**2*R2/2+c*(N-1)*D)
    assert np.allclose(Lf,lap,atol=1e-12,rtol=0)
    g2=c*c*A+c**3*C+c**4*B/4
    assert np.min(g2)>0
    y = q-q.mean()
    z = f-f.mean()
    return np.stack([b,y*b+D,y**2*b+2*D*y,y**3*b+3*D*y**2,Lf,y*Lf+z*b,z*Lf+D*g2],axis=-1)


def project(H):
    # KL(weights || uniform) minimizer for E_w H=0, by Newton on log-partition.
    shape = H.shape[:-1]
    T=H.reshape(-1,H.shape[-1])
    T=T/np.sqrt((T*T).mean(axis=0))
    lam = np.zeros(T.shape[1])
    for _ in range(60):
        u=T@lam
        w=np.exp(u-u.max())
        w/=w.sum()
        g=w@T
        if abs(g).max()<1.e-11:
            assert w.min()>0
            kl=w@np.log(len(w)*w)
            assert abs(kl+np.log(np.mean(np.exp(u))))<1.e-10
            return w.reshape(shape),kl
        var=(T-g).T@(w[:,None]*(T-g))
        step=np.linalg.solve(var,g)
        for j in range(30):
            if np.log(np.mean(np.exp(T@(lam-step))))<=np.log(np.mean(np.exp(u)))+1.e-14:
                break
            step/=2
        lam-=step
    raise ArithmeticError("Projection failed")


def stress(obs,R,beta,N,low=None,keys=None):
    V=R**3
    q,A,G,C,D4,B,E5,R2,Z,b,f,Lf=obs.transpose(2,0,1)
    s=separation(q,b,R,beta)
    H=tests(obs,R,beta,N)
    if low is None:
        X=np.stack((np.ones_like(A),A,G,C,D4,B,E5,R2),axis=-1)
        x=q[...,None]
        pred=predict(X,q)[...,None]
        pred2=predict(X,q*q)
        mult=np.ones(1)
    else:
        F=features(low,keys,R)
        d={tuple(k): i for i,k in enumerate(keys)}
        x=low[...,[d[k] for k in [(0,0,0),(1,0,0),(0,1,0),(0,0,1)]]]
        assert np.allclose(x[...,0],q,atol=1e-10,rtol=0)
        pred=np.zeros_like(x)
        X=np.concatenate((np.ones_like(q)[...,None],F[...,0,:].real),axis=-1)
        pred[...,0]=predict(X,q)
        pred[...,1:]=predict(F[...,1:,:],x[...,1:])
        mult=np.array([1,2,2,2])
    out={}
    for cnt in [0,2,4,7]:
        w,kl=project(H[...,:cnt]) if cnt else (np.ones_like(q)/q.size,0.)
        def E(h):
            return (w*h).sum()
        mean=np.einsum('ij,ijk->k',w,x)
        chi=V*E(abs(x-mean)**2@mult)
        risk=V*E(abs(x-pred)**2@mult)
        r=E(Z)/6-beta
        J=E((Z/6-beta)**2+(B+4*q*C+4*q*q*A)/36)
        h=2/(r+np.sqrt(J))
        rec=dict(KL=kl,TV=.5*abs(w-1/w.size).sum(),chi=chi,gain=chi-risk)
        if low is None:
            u=q-pred[...,0]
            v=q*q-pred2
            k=-V*E(u*b)
            t=V*E(b*b)
            I=1/risk+(r-k/risk)**2/(t-k*k/risk)
            rec['Delta_plus']=V*E(B*u*u+2*C*u*v+A*v*v)/36+2*r-2*I
        else:
            r1=r+9/R**2
            J1=r1**2+(E(q**4+6*q*q*A+4*q*C+D4)-E(Z)**2)/36+4*a*a*E(G)/(3*R**2)
            h+=12/(r1+np.sqrt(J1))
        rec['P_plus']=chi-h
        out[str(cnt)]=rec
    return dict(witness=s,nested=out)


def main(folder):
    orig=json.loads(Path(__file__).with_name("result.json").read_text())["rows"]
    rows=[]
    for R,(name,digest) in SOURCES.items():
        path=folder/name
        if not path.exists():
            path=folder/str(R)/"STATIC_DEVELOPMENT.npz"
        if hashlib.sha256(path.read_bytes()).hexdigest()!=digest:
            raise ValueError("Wrong input")
        with np.load(path,allow_pickle=False) as z:
            keys=z['keys'][z['low_indices']]
            obs=z['physical_scalar']
            low=z['low_modes']/np.sqrt(R)
            for beta in (.15625,.234):
                j,=np.where(z['taus']==-beta)[0]
                for k,rate in enumerate(('coarse','fine')):
                    data=obs[:,k,j].transpose(1,0,2)
                    modes=low[:,k,j].transpose(1,0,2)
                    row=dict(R=R,beta=beta,rate=rate)
                    old,=[r for r in orig if all(r[key]==value for key,value in row.items())]
                    row['zero']=stress(data,R,beta,len(z['keys']))
                    row['seven']=stress(data[:,::4],R,beta,len(z['keys']),modes,keys)
                    for bk in ('zero','seven'):
                        r0=row[bk]['nested']['0']
                        for new,prev in [('chi','chi'),('gain','explained'),('P_plus','P_ceiling')]:
                            assert abs(r0[new]-old[bk][prev])<1.e-10
                    assert abs(row['zero']['nested']['0']['Delta_plus']-old['zero']['Delta_ceiling'])<1.e-10
                    rows.append(row)
    return dict(scope="Post-hoc stress test only. Tilted scores have no held-out interpretation.",rows=rows)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('folder',type=Path)
    if not __debug__:
        raise RuntimeError("Enable assertions")
    print(json.dumps(main(parser.parse_args().folder),indent=2,allow_nan=False))
