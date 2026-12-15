"""Uncoupled auxiliary Gaussian costs. No paths."""
import price,force,major,tensors,time
from price import np,di,hs,gsample,low,q
from pathlib import Path
root=Path(__file__).resolve().parent
def setup():
    maps=di.fast_noise()
    calc=force.setup(maps)
    high=tensors.prepare()
    f5,f4=tensors.rates()
    assert f5<.0000273
    def extract(x):
        N,R=maps(x)
        A,C=calc(x,N,R)
        J,g,H=hs.evaluate(x)
        G3,_=high(x)
        G4=f4(x)
        L=N@N
        M=di.mat(x)*hs.scale
        return np.r_[np.linalg.norm(g-.05*R/np.sqrt(q)),np.linalg.norm(g),-low(H)/2,low(-H),G3,G4,np.sqrt(-low(-L)),A,C,low(M),low(M+np.diag(.8/q)),di.center(x)]
    return extract
def pilot(n):
    ex=setup()
    rng=np.random.default_rng(751623)
    old=time.perf_counter()
    data=[]
    for i in range(n):
        data.append(ex(gsample(rng)))
        if i%500==499:print('progress',i+1,(time.perf_counter()-old)/(i+1),flush=True)
    return np.stack(data)
if __name__=='__main__':
    import sys
    file=root/'warm.npy'
    if not file.exists():np.save(file,pilot(int(sys.argv[1])))
    data=np.load(file)
    print('mean high max',np.stack([data.mean(0),np.quantile(data,.995,0),data.max(0)]).T,'minimum margin',data[:,-1].min())
