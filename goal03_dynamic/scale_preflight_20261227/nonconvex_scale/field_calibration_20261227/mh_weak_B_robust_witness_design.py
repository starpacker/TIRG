"""Deterministic analytic alternative B witness design, no physical or mathematical draw.
Gaussian Wick covariance, actual accepted-source envelope; select only from formulas."""
from mh_weak_B_short_time_refine import *
from itertools import combinations
from math import nextafter
def covmat(c,finite):
 basis=[tuple(F(int(i==j))for i in range(3))for j in range(3)]
 vals=[wick_mom(c,e,finite) for e in basis];m=[z[0] for z in vals];V=[[F(0)]*3 for _ in range(3)]
 for i in range(3):V[i][i]=vals[i][1]
 for i,j in combinations(range(3),2):
  v=wick_mom(c,tuple(basis[i][k]+basis[j][k]for k in range(3)),finite)[1]
  V[i][j]=V[j][i]=(v-V[i][i]-V[j][j])/2
 return m,V
def score(c,m,V,cv,acc):
 mm=sum(q*a for q,a in zip(c,m));vv=sum(c[i]*V[i][j]*c[j]for i in range(3)for j in range(3))
 val=acc*fi(mm)-iv.sqrt(fi(vv))*iv.sqrt(1+cv*cv-acc*acc)
 return nextafter(float(val.a),-inf),float(mm),float(vv)**.5
def main():
 target=F(18,10);m,V=covmat(target,True);r=json.loads((Path(__file__).parent/'MH_WEAK_B_SHORT_TIME_REFINE.json').read_text())
 cv=I(str(next(z['CV_upper']for z in r['rows']if z['target']==1.8)));acc=1-I('.0664526566644')
 ks=[9,18,45];D=[1-F(1,1000)*(k+F(17,10))for k in ks];pre=[D[l]**4-(D[(l+1)%3]*D[(l+2)%3])**4 for l in range(3)]
 # simple rational spanning vectors in exact reference prep null; normalize by fixed decimal rational.
 u=[pre[1],-pre[0],F(0)];v=[pre[2],F(0),-pre[0]]
 def unit(t):
  n=F(str(math.sqrt(sum(float(x*x)for x in t))));return tuple(x/n for x in t)
 uf=unit(u);vf=unit(v)
 Qm=np.array(V,float);mu=np.array(m,float);fac=math.sqrt(float((1+cv*cv-acc*acc).b));ma=float(acc.a)
 # choose deterministic rational angle grid, report only candidate (freeze before any independent physical/math validation)
 cand=[]
 for ai in range(4096):
  theta=2*np.pi*ai/4096
  x=np.array(uf,float)*np.cos(theta)+np.array(vf,float)*np.sin(theta);x/=np.linalg.norm(x)
  cand.append(ma*mu@x-fac*np.sqrt(x@Qm@x))
 i=int(np.argmax(cand));theta=2*np.pi*i/4096
 c=unit(tuple(F(str(np.cos(theta)))*a+F(str(np.sin(theta)))*b for a,b in zip(uf,vf)))
 assert sum(a*b for a,b in zip(c,pre))==0
 # unconstrained mean/variance metric optimal direction can be found by grid plane; other exact candidate with sum c=0.
 z=unit((pre[1]-pre[2],pre[2]-pre[0],pre[0]-pre[1]));z=max((z,tuple(-x for x in z)),key=lambda t:score(t,m,V,cv,acc)[0])
 out=dict(scope='formula-only frozen witness suggestion, true static accepted-source lower but no actual finite-step or gate coefficient',target=float(target),mean=list(map(float,m)),cov=[[float(k)for k in a]for a in V],prior=dict(c=list(map(float,C)),bound=score(C,m,V,cv,acc)[0]),alternative=dict(c=list(map(float,c)),exact_rational=[str(x)for x in c],prep=0,bound=score(c,m,V,cv,acc)[0]),sum_zero=dict(c=list(map(float,z)),bound=score(z,m,V,cv,acc)[0]))
 (Path(__file__).parent/'MH_WEAK_B_ROBUST_WITNESS_DESIGN.json').write_text(json.dumps(out,indent=2)+'\n');print(out)
if __name__=='__main__':
 import math
 main()
