"""14b, score all 64 assignments per fan level without source identifiers."""
import numpy as np
from scipy.signal import fftconvolve
from scipy.optimize import linear_sum_assignment
import json

def demod(x,f):
    t=np.arange(len(x))/2000
    w=(x-x.mean())*np.exp(-2j*np.pi*t*f)
    return w.reshape(-1,200).mean(1)

def coherence(a,h):
    def squash(z):
        den=abs(z)+.4*np.median(abs(z))
        return np.divide(z,den,out=np.zeros_like(z),where=den>0)
    a,h=map(squash,[a,h])
    n=np.linalg.norm(a)*np.linalg.norm(h)
    if n==0:return [0.,0.,0.]
    def peak(x):
        m=abs(fftconvolve(x,h[::-1].conj(),'full'))[399:800]
        i=int(m.argmax())
        return float(m[i]/n),i-200
    u,j=peak(a)
    v,k=peak(a[::-1].conj())
    return [u,v,j if u>=v else k]

def compare(a,r,f):
    x=demod(a,f)
    y=demod(r,2*f)
    return [coherence(x*x,y),max(coherence(x,demod(r,f)),coherence(demod(a,2*f),y),key=lambda z:max(z[:2]))]

def assignment(M):
    s=M[:,:,:2].max(axis=2)
    row,col=linear_sum_assignment(-s)
    assert row.tolist()==list(range(8))
    return dict(raw=s.argmax(axis=1).tolist(),match=col.tolist(),score=np.round(M,10).tolist())

def run():
    z=np.load('input.npz',allow_pickle=False)
    out=[]
    for a,r,v in zip(z['a'],z['r'],z['rpm']):
        mat=np.asarray([[compare(x,y,f/30) for y,f in zip(r,v)] for x in a])
        out.append([assignment(mat[:,:,i,:]) for i in [0,1]])
    with open('clock_pred.json','w') as f:json.dump(out,f,separators=(',',':'))
if __name__=='__main__':run()
