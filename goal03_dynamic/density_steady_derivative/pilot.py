"""Analytical stress inputs only. No generation of random rows."""
import sys,json,time
import numpy as np
from pathlib import Path
from math import erfc,sqrt
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'density_zero_isoperimetry'))
import experiment as e
from experiment import ct,q
grid=16
def fixed():
    z=np.zeros((28,123))
    a=np.arange(1,123)
    cam=np.array(e.shift.cam())
    for j,h in enumerate([.35,.6,.9]):
        z[j+1,cam]=h/np.sqrt(6)
    for j in range(1,25):
        u=np.sin(2*np.pi*((a*a*j+5*j*j+a*j**2+7*a)%127)/127.)
        z[3+j,1:]=u/np.sqrt(q[1:])*sqrt(2.)
        if j>12:z[3+j,cam]+=.35
    return z
def getrow(d,z):
    u=np.empty((3,2,grid+1,4))
    b=np.empty((3,3,9))
    d.d.knots.argtypes=[ct.c_void_p]*5
    d.d.knots.restype=None
    d.d.knots(d.tab,d.shift,z.ctypes.data,u.ctypes.data,b.ctypes.data)
    return u,b
def run():
    d=e.Ex(here/'pilot.c')
    try:
        rows=fixed()
        vals=[getrow(d,z)for z in rows]
        curve=np.stack([u for u,b in vals]);digits=np.stack([b for u,b in vals])
        print('Gradients mean of 28 algebraic inputs, ordered +, -, corrected -')
        for side in [0,1]:
            for i in (0,2,4,6,8,12,16):
                x=(1-2*side)*i*8/grid
                old=(digits[...,6]*np.array([1,abs(x-.824),(x-.824)**2])).sum(-1)
                a=curve[:,:,side,i,2]
                print('%5.1f'%x,'old',old.mean(0).round(3),'new',a.mean(0).round(3))
        steps=[0,.125,.25,.5,.75,1,1.25,1.5,2,2.5,3,3.5,4,5,6,8]
        f=[[160.,np.log(16.)-1e-12,.03125,x]for x in steps]
        out=[]
        for key in ('cost','debit'):
            lib=getattr(d.d,key)
            lib.argtypes=d.d.cost.argtypes;lib.restype=None
            d.d.cost=lib
            start=time.process_time()
            z=d.run(np.tile(rows,(8,1)),f)
            print(key,'time per row us',1e6*(time.process_time()-start)/len(z))
            out.append(z[:len(rows)])
        old,new=out
        assert np.all(new<=old)
        print('Radii and maximal pilot debit, all entries diagnostics')
        for i,k in enumerate(steps):
            print(k,*(np.max(x[:,i],axis=0).round(6) for x in (old,new)))
        mass=np.array([.5*erfc((5.+s)/sqrt(2))for s in steps[:-1]])
        print('formal budget (no probability statement)',*(mass@np.max(x[:,1:],axis=0)for x in out))
    finally:d.clean()
if __name__=='__main__':run()
