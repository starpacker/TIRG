"""Static moment feasibility, independent of the choice of regression coefficients."""
import argparse, hashlib, json
from pathlib import Path
import numpy as np
from balance import SOURCES,tests,project,a


def compute(obs, R, beta, N, rate):
    V=R**3
    q,A,G,C,D4,B,E5,R2,Z,b,f,Lf=obs.transpose(2,0,1)
    H=tests(obs,R,beta,N)
    out={}
    for n in (0,2,4,7):
        w=project(H[...,:n])[0] if n else np.ones(q.shape)/q.size
        def E(u):
            return np.sum(w*u)
        m=E(q)
        y=q-m
        lam=A/6-beta+(q*q+q*m+m*m)/18
        F=beta*m-m**3/18-m*A/6-C/18+a*G
        assert np.max(abs(F-lam*y-b))<1.e-11
        K=V*E(lam*y*y)
        T=V*E((F-E(F))**2)
        corr=V*E(y*F)
        chi=V*E(y*y)
        r=E(Z)/6-beta
        J=E((Z/6-beta)**2+(B+4*q*C+4*q*q*A)/36)
        upper=chi-2/(r+np.sqrt(J))
        lower=(K-1)**2/T
        assert T>0 and upper>0
        assert corr**2<=T*chi+1.e-10
        assert abs(corr-K-V*E(y*b))<1.e-10
        if n:
            assert abs(corr-K+1)<1.e-8
        if R==5 and n==0 and rate=='fine':
            assert lower-upper>1.45
            if beta==.15625:
                assert lower>chi
        out[str(n)]=dict(K=K,T=T,covariance=corr,chi=chi,P_required=lower,
                         P_projection=corr**2/T,P_ceiling=upper,
                         gap=lower-upper,excess_K=abs(K-1)-np.sqrt(T*upper))
    return out


def main(folder):
    rows=[]
    for R,(name,digest) in SOURCES.items():
        path=folder/name
        if not path.exists():
            path=folder/str(R)/"STATIC_DEVELOPMENT.npz"
        if hashlib.sha256(path.read_bytes()).hexdigest()!=digest:
            raise ValueError("Wrong input")
        with np.load(path,allow_pickle=False) as z:
            obs=z['physical_scalar']
            for beta in (.15625,.234):
                j,=np.where(z['taus']==-beta)[0]
                for k,rate in enumerate(('coarse','fine')):
                    data=obs[:,k,j].transpose(1,0,2)
                    scores=compute(data,R,beta,len(z['keys']),rate)
                    rows.append(dict(R=R,beta=beta,rate=rate,scores=scores))
    return dict(scope="Empirical moment compatibility only. No inference on exact stationary samples.", rows=rows)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('folder',type=Path)
    if not __debug__:
        raise RuntimeError("Enable assertions")
    print(json.dumps(main(parser.parse_args().folder),indent=2,allow_nan=False))
