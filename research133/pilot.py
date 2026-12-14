import zipfile
from pathlib import Path
root=Path(__file__).resolve().parents[1]
with zipfile.ZipFile(root/'archive/TIRG_D_ITER_014.zip') as z:exec(z.read('iter014/psd.py').decode().split('def blocks')[0])
P=[]
for d in sorted(orbits):
 x=np.array([x for x in K if sub(d,x) in K])
 y=d-x
 a=np.sum(x*x,1);b=np.sum(y*y,1);c=t(d)
 r=a[:,None]+b-2*x@y.T
 P.append((a,b,c,r))
def coeff(a,b,c):
 return 2*(a*b-((a+b-c)/2)**2)/(a+b+c)
def build(beta,mix):
 out=[];var=0
 for (a,b,c,r),mul in zip(P,[orbits[d] for d in sorted(orbits)]):
  f=(a+b-c)/2*(c<=81)
  h=coeff(a,b,c)*(c<=81)*(c>0)*beta
  u=(a[:,None]+b-r)/2*(r<=81)
  v=coeff(a[:,None],b,r)*(r<=81)*(r>0)*beta
  M=mix*np.outer(f,f)+(1-mix)*np.outer(f-h,f-h)
  R=mix*u*u.T+(1-mix)*(u-v)*(u-v).T
  var+=mul/len(a)*np.sum(2*M.diagonal()/(1+a)/(1+b))
  out.append((M,R,a,b))
 return out,var
def cost(data,s=15,e=1.1):
 c=[]
 for M,R,a,b in data:
  w=np.sqrt((2*s*(a+1)-s*s)*b)
  c.append(np.linalg.eigvalsh((e*R+(1-e)*M)/np.outer(w,w))[-1])
 return max(c)
if __name__=='__main__':
 for beta in [0,.5,1,1.5]:
  for mix in [.5,.7,1]:
   data,var=build(beta,mix)
   k,s,e=min((cost(data,s,e),s,e) for s in [12,14,15,16] for e in [1,1.1,1.2,1.3,1.4])
   print(beta,mix,round(var),k,s,e,.016*var/(2500-k*1350/mix))
