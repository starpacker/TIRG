"""Choosing conservative static supports. No physical response estimates."""
from pathlib import Path
import sys
sys.path[:0]=[str(Path(__file__).resolve().parents[1]/'tangent')]
from wick import *
import math
def table():
    t=np.arange(.025,41,.025)
    u=np.linspace(.25,3,551)[:,None]
    y=u+np.sqrt(t)*(.16801+.0143*t)
    w=np.exp(.3*t-t*t/24)
    a=1.007+.5*y*y+y**4/24+.00436*t
    b=y+y**3/6
    p=np.array([a*a,b*b,a**4,(a*b)**2,b**4,
           ((a+b)**6+(a-b)**6)/2,((a+b)**4+(a-b)**4)/2])
    top=np.max(p*w,axis=-1)
    v=make(118)
    for i in range(7):
        s=u[:,0]
        n=24 if i==5 else 16
        M=float(v(n))*.004833**(n//2)
        charge=top[i]
        design=[]
        for cap in np.geomspace(1,1.e6,512):
            y=np.max(np.maximum(0,charge-cap)*s**(-n))*M
            design.append((cap*10/2**25+y,cap,y))
        print(i,'opt',min(design),'peak',np.round(charge[np.searchsorted(s,[.5,.75,1,1.25,1.5,2])],3))
if __name__=='__main__':table()
