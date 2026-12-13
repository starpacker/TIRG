"""Development candidate. Use the original projected Fourier layout and diffusion units."""
from pathlib import Path
import os,sys
sys.path.insert(0,str(Path(__file__).resolve().parent/'f/src'))
os.environ['TIRG_PARITY_CONFIG']='CONFIG_PARITY_LONG_BURN_FOLLOWUP.json'
from parity_reference import mix_front,dot,ifft,fft,normal,gibbs,P
from posterior_smoothing import ix
import numpy as np
def scale(X,h):
    limit=12000*(.001/h)**.2
    t=np.clip(mix_front(X)[2]/limit-1,0,1)
    return (1-t)**2*(1+2*t)
def terms(X,h,active=True):
    b,f,H=mix_front(X)
    c=np.asarray(active).reshape(-1,1,1,1)
    return c*b,c*f,H
def evaluate(X,Y,h,active=True):
    b,f,H=terms(X,h,active);by,fy,Hy=terms(Y,h,active)
    r=Y-X-h*b;s=X-Y-h*by
    cx=scale(X,h);cy=scale(Y,h)
    px=np.where(active,cx,1-cx);py=np.where(active,cy,1-cy)
    with np.errstate(divide='ignore'):
        ratio=np.log(py)-np.log(np.where(px>0,px,1))
    a=H-Hy+(dot(r,r)-dot(s,s))/(4*h)+ratio
    return a,.5*dot(r,f),h*dot(f,f)/4,.5*dot(s,fy),h*dot(fy,fy)/4
def step(X,Z,U,h,g,return_branch=False):
    # U is log uniform. Recycle the residual uniform within each branch.
    c=scale(X,h)
    with np.errstate(divide='ignore',invalid='ignore'):
        active=U<np.log(c)
        local=np.where(active,U-np.log(c),np.log(np.maximum(np.exp(U)-c,0))-np.log1p(-c))
        local=np.where((c==0)|(c==1),U,local)
    b,f,_=terms(X,h,active)
    Y=X+h*b+np.sqrt(2*h)*(Z+np.sqrt(h/2)*np.asarray(g).reshape(-1,1,1,1)*f)
    a,s,v,t,w=evaluate(X,Y,h,active)
    take=local<np.minimum(a,0)
    res=(np.where(take[:,None,None,None],Y,X),take,Y,(s,v,np.where(take,t,s),np.where(take,w,v)))
    return res+(active,) if return_branch else res
