"""Bit-only angular estimate first. The voltage and torque model also receives current."""
import numpy as np
from scipy.signal import welch
import csv

def rpm4(x):
    f,p=welch(x-x.mean(),2000,window=np.hamming(26666),noverlap=13333,nfft=32768,detrend=False)
    return float(f[p.argmax()]*15)

def events(b):
    i=np.flatnonzero(b[1:]!=b[:-1])
    i=i[int(b[0]):]
    return (i[::2][:len(i)//2]+i[1::2]+1)/2

def read(b):
    centers=events(b)
    d=np.diff(centers)
    a,h,c=d[:-2],d[1:-1],d[2:]
    good=(a>1.5*h)&(a>1.5*c)
    return dict(N=len(centers),valid=int(sum(good)),direction=int(np.sign(c[good]-h[good]).sum()),welch=rpm4(b.astype(float)))

def current_fit(n,i):
    v=.07932081*n-4.95859415*i-.53132506
    t=.03282293+.729273957*i+.0000534270418*n
    return dict(Vhat=v,That=t,What=2*np.pi/60*n*t)

def choose(p,x):
    d=np.diff(events(np.unpackbits(x)))
    r=float(np.mean(d>1.5*np.median(d))) if d.size else 0.
    p.update(long_fraction=r,divisor=3 if .2<=r<=.45 else 4)

def main():
    x=np.load('input.npy')
    pred=[read(np.unpackbits(b)) for b in x]
    import sys
    if 'middle' in sys.argv or 'remaining' in sys.argv:
        for r,xrow in zip(pred,x):choose(r,xrow)
    current=np.load('amps.npy')
    with open('pred.csv','w') as f:
        for j,p in enumerate(pred):
            row=dict(id=j,**p,**current_fit(p['N']/p.get('divisor',3),current[j]))
            if j==0:
                w=csv.DictWriter(f,fieldnames=row,lineterminator='\n')
                w.writeheader()
            w.writerow(row)

if __name__=='__main__':main()
