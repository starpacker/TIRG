"""The locked observer has no direction, size, physical parameters or key."""
import numpy as np
from pooled import estimate

SPLITS=(0,9600,13200,14400,78000,116400,120000)

def score(records):
    if records.shape!=(120000,4) or not np.isfinite(records).all():
        raise ValueError("expected rows [time, public group, smaller, larger]")
    t,d,y,z=records.T
    if np.any(y>z) or np.any(abs(d)!=1):
        raise ValueError("unordered channel error")
    strata={}
    for j,(lo,hi) in enumerate(zip(SPLITS,SPLITS[1:])):
        if d[lo:hi].sum()!=0:
            raise ValueError("unbalanced design")
        strata[j>=3,(j%3,)]=records[lo:hi][:,[0,2,3]]
    try:
        ans=estimate(strata,1,5,2.7,.4)
        s=ans["entropy_density_raw"]
        if not np.isfinite(s):
            raise ValueError("nonfinite output")
        flag=0 if ans['consistent_signs'] else 2
    except (ValueError,np.linalg.LinAlgError):
        s=0.
        flag=3
    j=slice(SPLITS[3],SPLITS[4])
    h=4*d[j]*y[j]*z[j]
    return s,flag,h[t[j]<=.75].mean(),h.mean()

if __name__=="__main__":
    import sys
    Y=np.empty((120000,4))
    while True:
        raw=sys.stdin.buffer.read(Y.nbytes)
        if not raw:
            break
        result=score(np.frombuffer(raw,dtype=np.float64).reshape(Y.shape))
        print(*(f"{v:.12g}" for v in result),flush=True)
