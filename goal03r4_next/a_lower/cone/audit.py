"""Independent FFT/adjoint on a 15^3 grid, exact source checks and tail comparison."""
import formal as f
from formal import np,here,sys
from hashlib import sha256
from itertools import product
from fractions import Fraction as F
import subprocess
def fft(x):
    p=np.array([p for p in product(range(-3,4),repeat=3) if sum(v*v for v in p)<=9])
    K=(9*p*p).sum(-1)
    u=x/np.linalg.norm(x)
    b=(u[:61]+1j*u[61:122])/np.sqrt(2.)
    unit=np.r_[b,u[-1],b[::-1].conj()]
    xi=tuple(p.T)
    M=15**3
    def forward(a):
        r=np.zeros((15,15,15),complex)
        r[xi]=a
        return (np.fft.ifftn(r)*M).real
    def inverse(r):return (np.fft.fftn(r)/M)[xi]
    weights=3j*p.T/np.sqrt(K+2.)
    grad=np.stack([forward(v*unit) for v in weights])
    power=(grad**2).sum(0)
    a=power.mean()
    g=np.linalg.norm(power-a)/np.sqrt(M)
    field=inverse(power)
    field[61]=0.
    h=np.linalg.norm(field)
    coeff=forward(field)
    adj=sum(w.conj()*inverse(z*coeff) for w,z in zip(weights,grad))
    l=np.linalg.norm(adj-h*h*unit)
    return np.array([a,h,l,g])
def check():
    root=here.parents[2]
    for script in (root/'research136/cert.py',root/'out/sharp.py'):
        subprocess.run([sys.executable,'-B','-X','utf8',str(script)],check=True,cwd=script.parent)
    owner,fn=f.build()
    pack=f.structure()
    ar=np.load(here/'sphere.npz')
    maximum=0.
    for j in (0,117,255):
        q=f.work(fn,pack,j)
        assert q[2]==ar['hashes'][j]
        assert np.array_equal(q[3],ar['mx'][j])
        x=np.random.Generator(np.random.PCG64DXSM(np.random.SeedSequence([f.seed,j]))).standard_normal((256,123))
        actual=f.evaluate(fn,pack,x)
        other=np.stack([fft(z) for z in x])
        maximum=max(maximum,float(np.max(abs(actual-other))))
    assert maximum<2e-12
    print('reconstructed blocks',0,117,255,'FFT max gap',maximum)
    from cap import verify,sphere
    from scipy.special import betainc,gammaincc
    for h in range(0,700000,13851):
        b=betainc(61,.5,1-(h/1.e6)**2)/2
        assert abs(float(sphere(h))-b)<1e-11
    import force
    at=verify()
    t=np.array(list(at))/1e4;p=np.array(list(map(float,at.values())))
    s=6.4e-6*t*t
    rp=[];re=[]
    for k in range(20,301):
        u=np.sqrt(k/100/s)/2
        P=3.467*(gammaincc(61.5,u)@p)
        E=3.467*((s*123*125*gammaincc(63.5,u)-k/100*gammaincc(61.5,u))@p)
        q,z=force.cell(F(k,100))
        rp.append(float(q)/P);re.append(float(z)/E)
    print('upper / SciPy, P and E',min(rp),max(rp),min(re),max(re))
    assert min(rp)>1-1e-11 and min(re)>1-1e-11
if __name__=='__main__':
    assert __debug__
    check()
