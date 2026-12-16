"""Diagnostic only. Price sign transfer with a fresh stopped comparison per time lag."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]))
import numpy as np
from goal03r18.clock import probability, F
from scipy.special import ndtri,ndtr
from functools import lru_cache
here=Path(__file__).resolve().parent
@lru_cache(None)
def layer(B):
    grid=np.r_[np.arange(260,400,4),np.arange(400,1000,10),np.arange(1000,B*1000,50),B*1000].astype(int)
    z=-ndtri(np.array([float(probability(F(int(f),1000)))/2 for f in grid]))
    return grid/1000,z
@lru_cache(None)
def rates(B=2.24,p=4.,mult=5.):
    grid,z=layer(B)
    A=np.arange(64)[:,None]/64
    b=A*grid[None,:]
    v=2*np.sqrt(2*b[:,1:])
    d=mult**2
    active=np.minimum(1,d*(ndtr(v-z[:-1])+ndtr(-v-z[:-1]))**(1-2/p))
    passive=np.minimum(1,d*(2*ndtr(-z[:-1]))**(1-2/p))
    start=b[:,0]
    # Start from a deterministic cap; to extend, use W^2 only for the excess.
    add=.5*(np.diff(np.exp(2*b))*active).sum(1)
    fee=-.5*(np.diff(np.exp(-2*b))*passive).sum(1)
    same=(np.cosh(2*start)+add)**.5
    flip=(np.sinh(2*start)+add+fee)**.5
    return same,flip
def cost(B=2.24,p=4.,mult=5.,rr=1.0,sh=0,adj=None):
    same,flip=rates(B,p,mult)
    if adj is None:
        adj=np.array([[1.,.5],[1.,.55],[1.15,.6],[1.5,.7],[2,.75],[2.6,.8],[3,.83],[3.7,.9],[4,.94],[4.5,1.05]])*1e-4
        adj=adj[np.minimum(9,np.arange(64)*10//64)]
        adj[:,1]=np.interp(np.arange(64),[0,4,8,16,24,32,48,63],[1.1,.8,.67,.5,.45,.45,.46,.54])*1e-3
        adj[:,0]=np.interp(np.arange(64),[0,4,8,16,24,32,48,63],[.05,.05,.05,.06,.08,.10,.125,.15])*1e-3
    even=np.convolve(same,adj[:,0])[:63]+np.convolve(flip,adj[:,1])[:63]
    odd=np.convolve(same,adj[:,1])[:63]+np.convolve(flip,adj[:,0])[:63]
    v=np.stack([np.r_[0,even],np.r_[0,odd]],0)
    with np.load(here/'calibrated.npz') as ar:
        r0=ar['r2'][:,:,sh]+rr*ar['se2'][:,:,sh]
        rhat=np.sqrt(np.maximum(r0,0))*1e6
        t=ar['t']
        w=ar['w']
        price=(v[:,t]*rhat)@w
        y=np.sum(ar['signal'][:,sh]*w)*1e6
        print(f'{p:.3g} {mult:5.2f} {B:.2f} | sup {same[-1]:.3f} {flip[-1]:.3f} | end {v[0,-1]:.4f} {v[1,-1]:.4f} | cost {price[0]:.3f} {price[1]:.3f} sum {sum(price):.4f} gap {-y-sum(price):.4f}')
if __name__=='__main__':
    print('excludes hit cost and inference, calibrated pilot proxies')
    for B in (2.24,3.,4.):
        for p,mult in [(4.,1.),(4.,2.),(4.,5.),(4.,10.),(4.,20.),(4.,100.),(2.2,1.5),(2.2,2.),(2.,1.)]:cost(B,p,mult)
