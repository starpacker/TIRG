"""Enclose the full physical action on four frozen binary trials through rank six."""
from pathlib import Path
import sys,runpy,gzip
here0=Path(__file__).resolve().parent
sys.path.insert(0,str(here0.parent/'density_phase_lowround'))
module=runpy.run_path(str(here0.parent/'density_phase_lowround'/'check.py'))
for name in ('graph','scale','view','F','V','np','bias','linear','Q','ct','activate','exact_low','json','sha256','isqrt','prod','fac','Counter'):
    globals()[name]=module[name]
L=10**16
def exact(w):
    assert graph.c.S.bias==bias and graph.c.S.lin==linear
    assert list(graph.c.q)==[int(500*q)for q in Q]
    assert list(graph.c.w)==[i+64*j+4096*k for i,j,k in V]
    assert all(graph.c.id0[k]==i for i,k in enumerate(V))
    trials=np.load(w/'low.npz',allow_pickle=False)
    coeffs={bytes.fromhex(h):round(z*10**12)for h,x,z in json.loads((here0.parent/'density_adjoint4/g.json').read_bytes())}
    out={}
    for name,X in trials.items():
        assert X.dtype==np.float64 and X.shape==(177558,) and sys.byteorder=='little'
        old=graph.project
        try:
            graph.project=module['base']
            with graph.library('integer')as api:
                H,sizes,B,C,nctx=activate(api,X)
        finally:graph.project=old
        exact_low(X,H,B)
        z,r0=view(B,len(H))
        center=F(z,scale);error=F(r0,scale)
        assert len(set(H))==len(H) and set(coeffs)-set(H)=={b''}
        rows=[]
        for j,h in enumerate(H):
            z,r=view(B,j)
            assert r>=0 and 48%sizes[j]==0
            numer=500**len(h)
            denom=prod(graph.c.q[t]for t in h)
            if h in coeffs:
                t=F(coeffs[h]*numer,scale*10**12*denom)
                center+=z*t
                error+=r*abs(t)
            m=prod(fac(i)for i in Counter(h).values())
            a=numer*m*L*L
            b=denom*sizes[j]*scale**2
            v=isqrt(z*z*a//b)
            e=2+isqrt(r*r*a//b)
            rows.append((v if z>=0 else -v,e))
        raw=np.array(rows,'<i8').tobytes()
        dest=w/(name+'.i8')
        if dest.is_file():assert dest.read_bytes()==raw
        else:
            with dest.open('xb')as f:f.write(raw)
        out[name]=dict(upper=str(F(-((-(center+error)*10**28)//1),10**28)),error=float(error),
               input=sha256(X.tobytes()).hexdigest(),output=sha256(raw).hexdigest(),grid=L,counts=C)
        print(name,float(center),float(error),flush=True)
    raw=b''.join(h.ljust(6,b'\xff')for h in H)
    out['keys']=sha256(raw).hexdigest()
    f=w/'keys.bin'
    if f.is_file():assert f.read_bytes()==raw
    else:
        with f.open('xb')as fp:fp.write(raw)
    p=w/'exact.json'
    if p.exists():assert out==json.loads(p.read_bytes())
    else:
        with p.open('x')as fp:json.dump(out,fp,indent=1)
if __name__=='__main__':exact(Path(sys.argv[2]))
