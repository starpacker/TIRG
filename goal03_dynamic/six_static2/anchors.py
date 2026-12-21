"""Deterministic proposals only. No model draws. The certificate rechecks all proposals."""
from pathlib import Path
import os,sys
for var in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[var]='1'
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parents[1]))
from goal03_dynamic.six_static.check import F,comb,gn,costs,json
import numpy as np
def table():
 d=json.loads((here.parent/'six_static'/'checked.json').read_text()); blocks={}
 for name,row in d['terms'].items():
  r=F(row['r']); i,a,b,c=map(int,name)
  m=i+a+b+c
  C=comb(6,i)*comb(2,b)*gn(name[1:],i,1-F(m)/r)
  blocks.setdefault(r,[]).append((name,C))
 return blocks
def matrix(data,r):
 u,v,w=np.meshgrid(np.r_[0,np.geomspace(.001,.1,15),np.linspace(.125,1,36)],np.linspace(0,1,14),np.linspace(0,1,14))
 rho=np.column_stack([x.flatten() for x in (1-u,u*(1-v),u*v*(1-w),u*v*w)])
 return prepare(data,r,rho)
def prepare(data,r,rho):
 expo=np.array([[int(y) for y in row] for row,_ in data])
 a=expo.sum(1)/float(r)
 x=expo/(2*a[:,None])
 c=np.array([float(y) for _,y in data])
 mat=np.prod(rho[:,None,:]**x,axis=2)
 S,B,e=map(float,costs(r))
 den=(rho@np.array([0,9,18,45])+e)/B
 return a,c,mat,den,S,rho
def dual(arr,lam,it=150):
 a,c,mat,den,S,rho=arr
 w=lam/S+(1-lam)*den
 K=mat/w[:,None]
 norm=K.max(0); M=K/norm; z=c*norm**a
 v=M.mean(0)
 for j in range(it):
  d=z*a*v**(a-1)
  im=(M@d).argmax()
  v=v*(1-2/(j+3))+M[im]*(2/(j+3))
 d=z*a*v**(a-1)
 return (np.sum((1-a)*z*v**a)+(M@d).max(),lam,v*norm, rho[(M@d).argmax()])

def propose():
    result={}
    for r,rows in table().items():
        if r in (2,6):
            continue
        arr=matrix(rows,r)
        lam=.2 if r==4 else .002
        score,_,theta,_=dual(arr,lam)
        alpha,c,*_=arr
        intercept=np.sum(c*(1-alpha)*theta**alpha)
        cap=(score-intercept)*1.052
        result[str(r)]=dict(lam=str(lam),cap=format(cap,'.13f'),theta={
            name:format(v,'.11e') for (name,_),v in zip(rows,theta)})
    return result


if __name__=='__main__':
    print(json.dumps(propose(),indent=2))
