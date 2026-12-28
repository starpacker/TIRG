"""Mixed-degree Gaussian fourth moment graph contraction bound, floating preflight.
Uses actual sym tensor contraction norms and exact combinatorial diagram inequalities."""
import json,numpy as np,math,itertools,time
from gaussian_chaos_nominal import *
def moments(beta,w):
 c=coeff_matrix(beta);negix=np.array([modes[tuple(-k)]for k in keys]);T0=np.sum(var*c[np.arange(n),negix]);cs=c@var
 trace4=(T0+2*(cs+cs[negix])+S0*c[np.arange(n),negix])/6.
 h2=np.zeros((n,6));h2[:,1]=r*g*K-u*w[0]/2+3*u*trace4;h2[:,3]=u*g*K/6-u*w[1]/2;h2[:,5]=-u*w[2]/2
 i,j=np.nonzero(np.all(abs(qsum)<=R,axis=-1));k=np.array([modes.get(tuple(-qsum[a,b]),-1)for a,b in zip(i,j)]);ok=k>=0;i=i[ok];j=j[ok];k=k[ok]
 cip=c[i,j];cjq=c[j,k];ckp=c[k,i];sm=cip+cjq+ckp
 trace5=(T0+2*(cs[i]+cs[j]+cs[k])+S0*sm)/10.
 h3=np.zeros((len(i),5));h3[:,0]=(cip*(K[k]+r)+cjq*(K[i]+r)+ckp*(K[j]+r))/3-u*w[0]/6+(5*u/3)*trace5
 h3[:,2]=u/6*sm-u*w[1]/6;h3[:,4]=-u*w[2]/6
 v2=gram_poly(h2,var**2);ww=var[i]*var[j]*var[k];v3=gram_poly(h3,ww)
 block=np.zeros((n,9))
 for q in range(n):
  mask=i==q;block[q]=gram_poly(h3[mask],ww[mask])
 c2=moment(fourth_poly(h2,var**4));c3=sum(moment(square(x))for x in block)
 return v2,v3,c2,c3
def diagrams(ds):
 a,b,c,d=ds
 for e12 in range(min(a,b)+1):
  for e13 in range(min(a-e12,c)+1):
   e14=a-e12-e13
   if e14>d:continue
   # e23+e24=b-e12, e23+e34=c-e13, e24+e34=d-e14
   z=b-e12+c-e13-d+e14
   if z%2:continue
   e23=z//2;e24=b-e12-e23;e34=c-e13-e23
   if min(e23,e24,e34)<0:continue
   es=(e12,e13,e14,e23,e24,e34)
   # no singleton vertices, disconnected iff matching of two nonempty edges
   if sum(k>0 for k in es)==2:continue
   count=math.prod(math.factorial(x)for x in ds)//math.prod(math.factorial(x)for x in es)
   yield es,count
def full_bound(v,A):
 E=np.zeros(max(len(c)for c in v.values()))
 for n,p in v.items():E[:len(p)]+=math.factorial(n)*p
 disc=3*moment(square(E));cc=0.;audit={}
 for ds in itertools.product(range(2,6),repeat=4):
  z=0.
  for es,count in diagrams(ds):
   a,b,c,d=ds;rs=(es[0],es[5]);rt=(es[1],es[4]);ru=(es[2],es[3])
   e1=(A[a,a-rs[0]]*A[b,b-rs[0]]*A[c,c-rs[1]]*A[d,d-rs[1]])**.25
   e2=(A[a,a-rt[0]]*A[c,c-rt[0]]*A[b,b-rt[1]]*A[d,d-rt[1]])**.25
   e3=(A[a,a-ru[0]]*A[d,d-ru[0]]*A[b,b-ru[1]]*A[c,c-ru[1]])**.25
   z+=count*min(e1,e2,e3)
  cc+=z;audit[str(tuple(sorted(ds)))]=audit.get(str(tuple(sorted(ds))),0.)+z
 return dict(disconnected=disc,connected_upper=cc,L4_upper=(disc+cc)**.25,ratio=(disc+cc)/(moment(E)**2),Gaussian_variance=moment(E),connected_by_degree=audit)
if __name__=='__main__':
 old=json.load(open(BASE/'R5_PASSIVE_CONDITIONAL_DUAL_SHELL.json'))['roots'];wc=json.load(open(BASE/'R5_PASSIVE_CONDITIONAL_BBAR_CONTROL.json'))['roots'];actual=json.load(open(OUT/'R5_AW_ACTUAL_CONTRACTION_PREFLIGHT.json'))['rows'];rows=[]
 for i,a in enumerate(old):
  w=next(q['w_coeff']for q in wc if q['held']==i and q['config']=='energy'and q['reg']==.0001);v2,v3,c2,c3=moments(np.asarray(a['beta']),np.asarray(w))
  f4=actual[i]['f4'];f5=actual[i]['f5']
  v4=np.array([0.,0.,(u/2)**2*f4['norm']]);v5=np.array([(u/6)**2*f5['norm']])
  v={2:v2,3:v3,4:v4,5:v5}
  A={}
  for d in range(2,6):A[d,0]=A[d,d]=moment(square(v[d]))
  A[2,1]=c2;A[3,1]=A[3,2]=c3
  for d,f in [(4,f4),(5,f5)]:
   for k,ratio in enumerate(f['contraction_ratios'],1):A[d,k]=A[d,0]*ratio
  z=full_bound(v,A);z.update(held=i,transfer_a_w_RMS=z['L4_upper']*np.sqrt(1.743719147264641));rows.append(z);print(i,z,flush=True)
 (OUT/'R5_AW_CONNECTED_GRAPH_PREFLIGHT.json').write_text(json.dumps(dict(scope='mixed-degree connected Wick graph upper bound, floating preflight',rows=rows),indent=2)+'\n')
