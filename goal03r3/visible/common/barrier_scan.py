"""No samples. Finite grid for screening the opposite-sign barrier."""
import numpy as np
from math import exp
from price_model import C
def tail():
    from pathlib import Path
    import csv
    root=Path(__file__).resolve().parents[3]
    for i,j in csv.reader((root/'research338/excess.csv').open()):
        k=int(i)
        if k<=1000 and k%20==0:
            print(k,round(k*.00048,4),round(exp(-.00096*k),4),float(j)*.75e-36)
def cone(L=1.29,b=.007,z=.034,plot=False):
    x=np.linspace(0,1.6,601)
    t=np.linspace(0,1,501)
    u=x[:,None]*(1+t);v=x[:,None]*(1-t)
    D=t*t/(1-.4*t*t)
    val=C(x,L)[:,None]+b*D+z*D*D
    G=((u-1)**2+(v-1)**2)*.5
    for k in [460,500,560,640]:
        r2=exp(-k*.00096)
        for t0 in [.3,.35,.4,.45,.5]:
            p=lambda s:np.maximum(t0-s,0)**2-np.maximum(t0-r2/np.maximum(s,1e-20),0)**2
            W=(p(u)+p(v))*.5
            req=lambda h:(val-h*W)/np.maximum(1e-10,G)
            def choose(h):
                M=req(h)
                i,j=np.unravel_index(np.argmax(M),M.shape)
                return (round(M[i,j],5),round(h,4),round(x[i],4),round(t[j],4))
            print(k,t0,min(choose(h/t0**2) for h in np.arange(.18,1.10,.04)))
if __name__=='__main__':tail();cone()
