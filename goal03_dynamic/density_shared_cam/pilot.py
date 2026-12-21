import json,math,os
os.environ["OPENBLAS_NUM_THREADS"]="1"
import numpy as np
from fractions import Fraction as F
from scipy.optimize import minimize_scalar
from pathlib import Path
root=Path(__file__).resolve().parent
def read(s):return json.loads((root.parent/(s+'.json')).read_bytes())
orig=read('density_full_drift/enclosed')
b0=43.27802432937124;k0=b0/144;ell0=1-.632310375-k0
b1=106.019363906016475/2;k1=b1/144;ell1=1-.6075-k1
v,l,t,s=(x*1e-10 for x in orig['dual']['params'])
cm=read('density_mark_center/camera')
C0=(float(orig['dual']['direct'])+float(orig['dual']['inverse']))/4/k0/ell0
B=float(read('density_mark_center/camera_checked')['N_camera'])
p=1.35/2/ell1
C1=p*B
N=np.array([float(x)for x in orig['dual']['inputs']])
cs=[]
for n in range(6,11):
    x=[]
    for block in [read('density_adjoint4/fixed'),cm]:
        x.append({i:math.sqrt(u/1e24)for i,_,u in block['hist'].get(str(n),[])})
    u=[]
    for j in sorted(set(x[0])|set(x[1])):
        lam=2.974*n+9*j
        if lam>144:
            a=(1+t)*x[0].get(j,0)*math.sqrt(lam)/(2*k0*(lam*(1+ell0/k0)-144))
            b=x[1].get(j,0)*math.sqrt(lam)/(2*k1*(lam*(1+ell1/k1)-144))
        else:
            a=abs(l)*x[0].get(j,0)/(2*ell0*math.sqrt(lam))
            b=0
        u.append([a,b])
    cs.append(np.asarray(u).reshape(-1,2))
def value(a,q):
    cost=(1-a)*C0+a*C1-a*(1-a)*sum(np.sum((c[:,0]-c[:,1])**2)for c in cs)
    offset=sum(w*np.linalg.norm(c@np.array([1-a,a]))for w,c in zip(N,cs))
    m=min(B,q*cost/(a*p*(q+a*p*(N@N))))if a else B
    return offset+math.sqrt(max(0,cost-a*p*m)*(N@N))+math.sqrt(q*m),m,offset,cost
print('C0',C0,'C1',C1,'p',p,'N',N,'centers',[np.linalg.norm(c,axis=0)for c in cs])
print(N@np.array([np.linalg.norm(c[:,0])for c in cs]))
for q in (30,50,100,200):
    opt=minimize_scalar(lambda z:value(z,q)[0],bounds=(0,1),method='bounded')
    print(q,opt.x,value(opt.x,q),value(0,q))
