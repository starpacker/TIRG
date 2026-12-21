"""Deterministic proposals for humped directional polynomials."""
from cubic_cost import *
from goal03_dynamic.six_static2.anchors import dual
import numpy as np
def shellarr(rows,r,slot):
 u=np.r_[0,np.geomspace(.002,.1,8),np.linspace(.12,1,23)]
 v=np.linspace(0,1,11)
 if slot==1:
  u,v,w=(x.flatten() for x in np.meshgrid(u,v,v))
  rho=np.column_stack((1-u,u*(1-v),u*v*(1-w),u*v*w))
 else:
  u,v=(x.flatten() for x in np.meshgrid(u,v))
  rho=np.column_stack((1-u,np.zeros(len(u)),u*(1-v),u*v)) if slot==0 else np.column_stack((1-u,u*(1-v),u*v,np.zeros(len(u))))
 expo=np.array([x for x,_,_ in rows]); a=expo.sum(1)/float(r)
 c=np.array([float(y) for x,y,_ in rows]);x=expo/(2*a[:,None])
 mat=np.prod(rho[:,None,:]**x,axis=2)
 S,B,e=map(float,costs(r))
 den=(rho@np.array([0,9,18,45])+e)/B
 return a,c,mat,den,S,rho

def key(name):
 return ','.join(map(str,name))
def report():
 results={}
 for slot in (0,1,2):
  for z in (6,8):
   _,groups=table(slot,z)
   ans={}
   for r,rows in groups.items():
    if all(not sum(x[1:]) for x,_,_ in rows):continue
    arr=shellarr(rows,r,slot)
    lam=.2 if r==4 else .01
    value,_,theta,_=dual(arr,lam,it=250)
    alpha,c,*_=arr
    intercept=np.sum(c*(1-alpha)*theta**alpha)
    cap=(value-intercept)*1.11
    ans[str(r)]=dict(lam=str(lam),cap=format(cap,'.12e'),theta={
      key(name):format(v,'.12e') for (name,_,_),v in zip(rows,theta)})
   results['adc'[slot]+str(z)]=ans
 return results


if __name__=='__main__':
 print(json.dumps(report(),indent=2))
