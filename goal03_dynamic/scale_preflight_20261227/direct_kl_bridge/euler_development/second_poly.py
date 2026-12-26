"""Gaussian-source second-order likelihood polynomial with first Picard drift lift.
Exact adjoint up to floating arithmetic; development surrogate, not physical KL.
"""
import sys,ctypes as ct
import numpy as np
from pathlib import Path
import pilot_forward as p
from pilot_forward import a,rows,lin,base,q,K,N,fields,modes,dot,vel,obs,hidden
from ou_cubic_lift import U,adj as Uadj
a.Vjvp.argtypes=[ct.c_int,ct.c_int]+[ct.c_void_p]*5
a.Vadj.argtypes=[ct.c_int,ct.c_int]+[ct.c_void_p]*5
def vm(y):
 x=y.copy();x[:,61]+=.824
 return vel(x,'U-Plo-Slo')
def jvp(y,h):
 y=np.ascontiguousarray(y);h=np.ascontiguousarray(h);out=np.empty_like(y)
 a.Vjvp(len(y),len(rows),rows.ctypes.data,lin.ctypes.data,y.ctypes.data,h.ctypes.data,out.ctypes.data)
 return out
def adj(y,x):
 y=np.ascontiguousarray(y);x=np.ascontiguousarray(x);out=np.empty_like(y)
 a.Vadj(len(y),len(rows),rows.ctypes.data,lin.ctypes.data,y.ctypes.data,x.ctypes.data,out.ctypes.data)
 return out
def drift_D(y):
 x=y.copy();x[:,61]+=.824;xf=fields(x);kxf=fields(x*K)
 B=-(1+K)*x+.02*(modes(xf*kxf)-.5*K*modes(xf*xf))-modes(xf**3)/6
 return B+q*y,xf,kxf
def D_adj(xf,kxf,p0):
 pf=fields(p0);kpf=fields(p0*K)
 return (q-1-K)*p0+.02*(modes(pf*kxf)+K*modes(xf*pf)-modes(xf*kpf))-.5*modes(xf**2*pf)
def polynomial(seed,xi,dt,gradient=True):
 n=len(xi);b=len(seed);aO=np.exp(-q*dt);bO=np.sqrt(-np.expm1(-2*q*dt)/q);aE=1-q*dt;bE=np.sqrt(2*dt);c=-bE
 y=seed/np.sqrt(q);d=np.zeros_like(y);s0=np.zeros(b);s1=np.zeros(b);sU=np.zeros(b);A0=np.zeros(b)
 states=[]
 for j in range(n):
  V=vm(y);U0=U(y);L=V+jvp(y,d);D,xf,kxf=drift_D(y)
  s0+=c*dot(V,xi[j]);s1+=c*dot(L,xi[j]);sU+=c*dot(U0,xi[j]);A0+=dt*dot(V,V)
  if gradient:states.append((y,d,V,U0,L,xf,kxf))
  d=aE*d+dt*D+(aE-aO)*y+(bE-bO)*xi[j]
  y=aO*y+bO*xi[j]
 F=s1+.5*s0*s0-A0-sU # additional control beyond old cubic U score
 if not gradient:return F
 ly=np.zeros_like(y);ld=np.zeros_like(y);out=np.empty_like(xi)
 for j in range(n-1,-1,-1):
  y,d,V,U0,L,xf,kxf=states[j]
  av=adj(y,xi[j]);gY=c*adj(y+d,xi[j])+c*s0[:,None]*av-2*dt*adj(y,V)-c*Uadj(y,xi[j])
  gD=c*av
  out[j]=c*(L+s0[:,None]*V-U0)+bO*ly+(bE-bO)*ld
  ly=gY+aO*ly+dt*D_adj(xf,kxf,ld)+(aE-aO)*ld
  ld=gD+aE*ld
 return F,ly/np.sqrt(q),out
if __name__=='__main__':
 import json
 from pilot_forward import realnoise
 rng=np.random.default_rng(202612270326);n=32;b=3;dt=.0005
 x=realnoise(rng,b);z=np.array([realnoise(rng,b)for _ in range(n)])
 h=realnoise(rng,b);g=np.array([realnoise(rng,b)for _ in range(n)])
 f,p0,p1=polynomial(x,z,dt);d=dot(p0,h)+sum(dot(p1[j],g[j])for j in range(n))
 e=.0001
 # 7-point rule exact through degree6: derivative weights (-1,9,-45,0,45,-9,1)/60h? sign orientation check.
 vals=[polynomial(x+k*e*h,z+k*e*g,dt,False)for k in [-3,-2,-1,1,2,3]]
 ref=(-vals[0]+9*vals[1]-45*vals[2]+45*vals[3]-9*vals[4]+vals[5])/(60*e)
 err=float(np.max(abs(d-ref)));assert err<1e-7,(err,d,ref)
 out=dict(scope='finite polynomial directional adjoint check, numeric',max_error=err,values=f.tolist(),status='PASS')
 (Path(__file__).resolve().parent/'audit_second_poly.json').write_text(json.dumps(out,indent=2));print(out)
