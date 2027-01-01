"""Seven-coordinate risk envelope using the same archives as balance.py."""
import argparse, hashlib, json
from pathlib import Path
import numpy as np
from balance import tests, project
from replay import SOURCES, predict, features, a


def envelope(obs, e, R):
    q,A,G,C,D4=obs[...,:5].transpose(2,0,1)
    base=e[...,0].real
    d=np.abs(e[...,1:])
    m=2*(d*d).sum(axis=-1)
    l=2*d.sum(axis=-1)
    J2=2*m/(R*R)
    assert np.min(A)>0
    gamma=2*q+C/A
    T2=D4-A*A-C*C/A
    assert np.min(T2)>-1.e-9
    lo,hi=base-l,base+l
    z=np.clip(gamma/2,lo,hi)
    F=np.maximum.reduce([abs(t*(t-gamma)) for t in (lo,hi,z)])
    F1=np.maximum(abs(2*lo-gamma),abs(2*hi-gamma))
    square=(A*F**2/36+4*a*a*J2*G
            +a*A*(F1*J2+F*l/(R*R))/3)
    linear=np.minimum(np.sqrt(square), F*np.sqrt(A)/6+2*a*np.sqrt(J2*G))
    d4=3*m*m-6*(d**4).sum(axis=-1)
    rest=((abs(base)+l)*np.sqrt(np.maximum(T2,0))
          +abs(q-base)*np.sqrt(np.maximum(0,d4-m*m))+l*np.sqrt(d4)/3)/6
    return linear+rest+a*np.sqrt(J2*m)/R

def block(obs,z,keys,R,beta,N,ref):
    d={tuple(k):i for i,k in enumerate(keys)}
    x=z[...,[d[k] for k in [(0,0,0),(1,0,0),(0,1,0),(0,0,1)]]]
    f=features(z,keys,R)
    est=np.zeros_like(x)
    X=np.concatenate((np.ones_like(x[...,:1].real),f[...,0,:].real),axis=-1)
    est[...,0]=predict(X,x[...,0].real)
    est[...,1:]=predict(f[...,1:,:],x[...,1:])
    e=x-est
    V=R**3
    error=envelope(obs,e,R)
    data=tests(obs,R,beta,N)
    res={}
    for cnt in (0,2,4,7):
        w=project(data[...,:cnt])[0] if cnt else np.ones(error.shape)/error.size
        def E(t):
            return np.sum(w*t)
        risk0=V*E(abs(e[...,0])**2)
        risk1=2*V*E((abs(e[...,1:])**2).sum(axis=-1))
        drift=V*E(error**2)
        r=E(obs[...,8])/6-beta
        trace=7*r+54/R**2
        score=1/risk0+36/risk1
        plus=drift+2*(trace-score)
        rec=ref['nested'][str(cnt)]
        assert abs(risk0+risk1-rec['chi']+rec['gain'])<1.e-9
        res[str(cnt)]=dict(risk0=risk0,risk1=risk1,drift_envelope=drift,
                           trace=trace,score_floor=score,Delta7_plus=plus)
    return res


def main(folder):
    ref=json.loads(Path(__file__).with_name('balance.json').read_text())['rows']
    out=[]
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
                    row=dict(R=R,beta=beta,rate=rate)
                    old,=[r for r in ref if all(r[key]==value for key,value in row.items())]
                    data=obs[::4,k,j].transpose(1,0,2)
                    modes=low[:,k,j].transpose(1,0,2)
                    row['scores']=block(data,modes,keys,R,beta,len(z['keys']),old['seven'])
                    out.append(row)
    return dict(scope="Seven real modes. Development plug-ins only. No stationary coverage.",rows=out)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('folder',type=Path)
    if not __debug__:
        raise RuntimeError("Enable assertions")
    print(json.dumps(main(parser.parse_args().folder),indent=2,allow_nan=False))
