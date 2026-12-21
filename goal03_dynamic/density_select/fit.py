"""Float proposal only. Coefficients are certified separately by refit.py."""
import os
for name in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[name]='1'
from extend import *
import numpy as np
import zlib
def propose():
    coeff,control=load_control()
    n=len(control)
    d=np.zeros(n+1)
    d[n]=float(F(read('density_flow/threshold')['rows']['current']['partial']))
    rec=struct.Struct('=14sHd')
    bins=[bytearray() for _ in range(64)]
    def store(H,i,z):
        assert len(H)<=14
        if not H:d[i]+=z
        elif z:bins[zlib.crc32(H)%64].extend(rec.pack(H.ljust(14,b'\xff'),i,z))
    for H,(a,b) in coeff.items():store(H,n,float(a*10**6))
    for i,h in enumerate(control):
        for H,v in c.column(h).items():
            if v:store(H,i,v/c.B)
        if i%100==99:c.vertex.cache_clear()
    gram=np.zeros((n+1,n+1))
    while bins:
        t=defaultdict(list)
        for H,i,x in rec.iter_unpack(bins.pop()):t[H.rstrip(b'\xff')].append((i,x))
        for H,row in t.items():
            w=c.mul(H)*500**(len(H)+1)/(c.orbit(H)*prod(c.q[i] for i in H)*c.rate(H))
            for i,x in row:
                y=w*x
                for a,b in row:gram[i,a]+=y*b
        del t
    diag=np.sqrt(np.diag(gram))
    x=np.linalg.solve(gram/diag[:,None]/diag[None,:],d/diag)/diag
    x/=x[-1]
    print('Predicted cap %.9f'%((d@x)**2/(x@gram@x)),file=sys.stderr)
    return [[h.hex(),str(round(float(x[i])*U))] for i,h in enumerate(control)]
if __name__=='__main__':print(json.dumps(propose(),indent=1))
