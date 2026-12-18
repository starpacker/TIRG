"""Timing and shift selection alone. No pilot observation enters the confidence bound."""
from onefield import field,estimate,np
import time
def pilot():
    t=time.perf_counter()
    rng=np.random.Generator(np.random.PCG64DXSM(45875816))
    w,b,r,a,g,m=np.hstack([estimate(field(rng,256)) for _ in range(256)])
    Z=b*r
    print('samples, seconds',len(w),time.perf_counter()-t)
    for name,c in zip(['W','B2','rho','core','grad','trap','Z'],[w,b,r,a,g,m,Z]):
        print(name,c.mean(),np.quantile(c,[.95,.99,.999]),c.max())
    for shift in range(200,601,50):
        up=w*np.maximum(0,Z-shift)**2
        print(shift,'mean, max, sd',up.mean(),up.max(),up.std())
        for size in [20,21]:
            C=4.49*(1800-shift)**2
            hi=np.sqrt((up.mean()+C*8.1/2**size)/1.2929168)
            print(size,'rms, first price',hi,np.sqrt(.021594**2*shift+.103204**2*hi))
if __name__=='__main__':pilot()
