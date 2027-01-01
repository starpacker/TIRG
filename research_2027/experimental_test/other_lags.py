"""Adversarial benchmark using the same bit at other pairs of times. No new tests."""
from fractions import Fraction as F
from pathlib import Path
import numpy as np
import json
from motor_reader import load_motor
import sectors,frozen

def measure(s,k):
    # R(j) = E[Z(0)Z(j)] for Z=2S-1. No centering, no circular wrap.
    def R(j):
        return 1-F(2*int(np.count_nonzero(s[j:]!=s[:-j])),len(s)-j)
    r=[None]+[R(j) for j in range(1,2*k+1)]
    values=[((r[j]**2-r[2*j])/(2+4*abs(r[j])),j) for j in range(1,k+1)]
    delta,j=max(values)
    # Longer range stress over up to 100 ms, confirm minimum by direct count.
    z=2.*s-1
    m=1<<(len(z)+1000).bit_length()
    w=np.fft.rfft(z,m)
    rr=np.fft.irfft(w.real**2+w.imag**2,m)[1:1001]/(len(s)-np.arange(1,1001))
    h=int(rr.argmin())+1
    assert abs(float(R(h))-rr[h-1])<1e-9
    bound,peak=max(((len(s)-i)*min(F(0),R(i))**2/i,i) for i in range(1,1001))
    return dict(log_upper=float(bound),peak=peak,j=j,rj=float(r[j]),r2j=float(r[2*j]),short_tv_lower=float(max(0,delta)),
                long_lag=h,long_r=float(R(h)),long_tv_lower=float(max(0,-R(h)/2)))
def main():
    x,y,hz=load_motor(Path('data/file2000res.npy.7z'))[20]
    rows=[]
    for n,o,k,score in json.loads(Path('out/nord.json').read_text())['records'][0]['hits']:
        a,b=[np.ravel(z[o:o+n]).astype(float) for z in (x,y)]
        u,v=[round(100*z.mean()) for z in (a,b)]
        s=sectors.bits(a-u/100,b-v/100)
        assert abs(sectors.evaluate(s,k)['L']-score)<1e-9
        row=dict(start=o//10000,k=k,**measure(s,k))
        rows.append(row)
        print(row['start'],row['log_upper'],row['j'],round(100*row['short_tv_lower'],5),
              row['long_lag'],round(100*row['long_tv_lower'],5))
    frozen.save(rows,Path('out/other_lags.json'))
if __name__=='__main__':main()
