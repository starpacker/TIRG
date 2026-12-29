"""Actual passive R3 sign feasibility, exact connected second coefficient and Gaussian W_i L4 moment upper via integer Wick graphs."""
from itertools import product
from collections import defaultdict
from fractions import Fraction as F
from math import factorial,isqrt
import numpy as np,json,sys,hashlib,runpy,contextlib,io
from pathlib import Path
W=[p for p in product(range(-3,4),repeat=3) if sum(x*x for x in p)<=9]; WS=set(W)
m=F(sys.argv[1]) if len(sys.argv)>1 else F(5,2);s=lambda p:1/(9*sum(x*x for x in p)+m)
sr=lambda p:F(1,9*sum(x*x for x in p)+1)
add=lambda a,b:tuple(x+y for x,y in zip(a,b));neg=lambda a:tuple(-x for x in a);sub=lambda a,b:add(a,neg(b))
sig=sum(map(s,W));sigr=sum(map(sr,W));d=1-m+sig/2
C1={p:s(p) for p in W}; C2=defaultdict(F)
for p in W:
 for q in W:C2[add(p,q)]+=s(p)*s(q)
C3=defaultdict(F)
for q,v in C2.items():
 for p in W:C3[add(p,q)]+=v*s(p)
convs={1:C1,2:C2,3:C3}
SCALE=2**32
dense={}; supp={}
for n,D in convs.items():
 N=3*n; arr=np.zeros((2*N+1,)*3,dtype=np.int64)
 for k,v in D.items():arr[tuple(x+N for x in k)]=-(-(v*SCALE).numerator//(v*SCALE).denominator)
 dense[n]=arr;supp[n]=np.array(list(D),dtype=np.int16)
edges=[(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)]
graphs=[]
for nn in product(range(4),repeat=6):
 deg=[sum(nn[k] for k,e in enumerate(edges) if i in e) for i in range(4)]
 if all(x in (1,3) for x in deg):
  w=F(1)
  for di in deg:w*=factorial(di)*(d if di==1 else F(1,6))
  for n in nn:w/=factorial(n)
  graphs.append((nn,w))
def graphval(nn,charges):
 ee=[(i,j,n)for (i,j),n in zip(edges,nn)if n]
 # union find spanning forest first edges.
 roots=list(range(4))
 def find(x):
  while roots[x]!=x:x=roots[x]
  return x
 tree=[];free=[]
 for e in ee:
  i,j,n=e;a,b=find(i),find(j)
  if a!=b:roots[a]=b;tree.append(e)
  else:free.append(e)
 # leaf elimination order
 left=tree[:]; steps=[]
 while left:
  leaf=next(i for i in range(4) if sum(i in e[:2] for e in left)==1)
  edge=next(e for e in left if leaf in e[:2]); left.remove(edge); steps.append((leaf,edge))
 # iterate all free combos in vector chunks
 sizes=[len(supp[n]) for i,j,n in free]; count=int(np.prod(sizes,dtype=np.int64)) if sizes else 1
 total=0
 for offset in range(0,count,50000):
  L=min(50000,count-offset);idx=np.arange(offset,offset+L,dtype=np.int64)
  rs=np.array([np.repeat(np.array(q,dtype=np.int16)[None,:],L,axis=0) for q in charges])
  weight=np.ones(L,dtype=object)
  for i,j,n in free:
   ps=supp[n][idx%len(supp[n])];idx//=len(supp[n])
   rs[i]-=ps;rs[j]+=ps
   a=dense[n];N=3*n
   weight*=a[ps[:,0]+N,ps[:,1]+N,ps[:,2]+N]
  for leaf,(i,j,n) in steps:
   other=j if leaf==i else i;ps=rs[leaf] if leaf==i else -rs[leaf]
   N=3*n;inside=(np.abs(ps)<=N).all(axis=1)
   cl=np.clip(ps,-N,N)
   wt=dense[n][cl[:,0]+N,cl[:,1]+N,cl[:,2]+N]*inside
   weight*=wt
   rs[other]+=rs[leaf];rs[leaf]=0
  weight*= (rs==0).all(axis=(0,2))
  total+=sum(weight)
 return F(int(total),SCALE**len(ee))
def moment4(q):
 charges=[q,neg(q),q,neg(q)]
 return sum(w*graphval(nn,charges) for nn,w in graphs)
def sqrtup(x,n=10**8):return F(isqrt((x.numerator*n*n)//x.denominator)+1,n)
def expupper(x,n=40):
 t=F(1);z=t
 for k in range(1,n+1):t*=x/k;z+=t
 return z+t*x/(n+1)/(1-x/(n+2))
def toy_exact_check():
    # Independent ordinary-polynomial Wick integration on three modes,
    # exact dyadic covariances: checks graph multiplicity and momentum.
    global dense,supp
    from functools import lru_cache
    q=(1,0,0);z=(0,0,0);Wt=[neg(q),z,q]
    st={neg(q):F(1,4),z:F(1,2),q:F(1,4)}
    def poly(k):
        out=defaultdict(F);out[(k,)]+=d
        for word in product(Wt,repeat=3):
            if add(add(word[0],word[1]),word[2])!=k:continue
            out[tuple(sorted(word))]+=F(1,6)
            for i,j in [(0,1),(0,2),(1,2)]:
                if word[i]==neg(word[j]):out[(word[3-i-j],)]-=st[word[i]]/6
        return {a:v for a,v in out.items() if v}
    def mul(p,q):
        out=defaultdict(F)
        for w,c in p.items():
            for v,k in q.items():out[tuple(sorted(w+v))]+=c*k
        return out
    @lru_cache(None)
    def mom(w):
        if not w:return F(1)
        if len(w)%2:return F(0)
        x=w[0]
        return sum(st[x]*mom(w[1:j]+w[j+1:]) for j in range(1,len(w)) if w[j]==neg(x))
    p0=mul(poly(q),poly(neg(q)));direct=sum(v*mom(w) for w,v in mul(p0,p0).items())
    d0,s0=dense,supp;dense={};supp={}
    for n in [1,2,3]:
        conv=defaultdict(F)
        for w in product(Wt,repeat=n):
            k=tuple(sum(p[j] for p in w)for j in range(3));v=F(1)
            for p in w:v*=st[p]
            conv[k]+=v
        N=3*n;arr=np.zeros((2*N+1,)*3,dtype=np.int64)
        for k,v in conv.items():
            assert (v*SCALE).denominator==1
            arr[tuple(x+N for x in k)]=int(v*SCALE)
        dense[n]=arr;supp[n]=np.array(list(conv),dtype=np.int16)
    via_graph=moment4(q)
    dense,supp=d0,s0
    assert direct==via_graph
    return True
a=(1,0,0);b=(1,1,0);c=(1,2,0);e=(0,1,0);q2=(2,2,0)
sprod=s(a)*s(c)*s(b)**2
second=C2[q2]+2*C2[e]+2*d*(s(a)+2*s(b)+s(c))
C=F(3,2)*(m-1)**2+sig**2/8+(1-m)*sig/2
Dupper=expupper(C)
f4={q:moment4(q) for q in [a,b,c]}
f2={q:d*d*s(q)+C3[q]/6 for q in [a,b,c]}
# true moment upper via density bound D<10. L4 values square root twice.
w4={q:sqrtup(sqrtup(Dupper*f4[q])) for q in f4}
# First derivative triple terms via exact real Gibbs inverse Fisher lower.
rfirst=sum(1-(9*sum(x*x for x in p)+m)/(9*sum(x*x for x in p)+1+sigr/2) for p in [a,c,b,b])
C2r=lambda q:sum(sr(p)*sr(sub(q,p)) for p in W if sub(q,p) in WS)
# W_ij norm<=sqrt(2 C2r)/2. charges2b and e.
we=sqrtup(C2r(e)/2); wq=sqrtup(C2r(q2)/2)
rpair=C2r(q2)/2+2*C2r(e)/2
# six pair assignments, absolute remaining triple products.
rtriple=wq*(w4[b]**2+w4[a]*w4[c])+2*we*w4[b]*(w4[a]+w4[c])
rquartic=w4[a]*w4[c]*w4[b]**2
out={'toy_exact_ordinary_vs_graph':toy_exact_check(),'gauss_m':str(m),'graphs':len(graphs),'density_upper':float(Dupper),'leading':float(-sprod),'second_taylor':float(sprod*second/2),'first_two':float(sprod*(-1+second/2)),'second_over_lead':float(second/2),'Gaussian_derivative_moments':{str(q):{'L2':float(sqrtup(f2[q])),'L4_upper':float(sqrtup(sqrtup(f4[q]))),'true_L4_upper_density':float(w4[q])}for q in f4},'true_fourth_IBP_upper':{'first':float(rfirst),'pair':float(rpair),'triple_abs':float(rtriple),'quartic_abs':float(rquartic),'total_R_upper':float(rfirst+rpair+rtriple+rquartic)},'scope':'source-only exact rational and integer Wick graph upper; true sign needs total_R<1'}
if m==F(5,2):
    source=Path(__file__).resolve().parent.parent/'tirg_actual_passive_charge_schur_moments'/'LEDGER.json'
    sourcebytes=source.read_bytes(); src=json.loads(sourcebytes)
    exactfirst=F(src['sum_closure_first_upper'])
    assert exactfirst==F('0.040140162865524')
    total=exactfirst+rpair+rtriple+rquartic
    assert total<F(1)
    fee=sprod*(1-total)
    assert fee > F(1,10**8)
    # outward display, exact Fraction used for all guards
    out['Schur_dependency_SHA256']=hashlib.sha256(sourcebytes).hexdigest()
    out['true_Schur_IBP_upper']={'first_exact_upper':str(exactfirst),'total_remainder_upper':float(total),'strict_negative_Q_upper':float(-fee),'exact_negative_guard':'E_mu Q < -1e-8','PASS':True}
    # Independent refinement: replay root exact rational iteration, not
    # rounded float printouts, and use actual anisotropic even BL pair norms
    # in both pair and triple derivative contributions.
    refined=source.parent/'refine.py'
    with contextlib.redirect_stdout(io.StringIO()): rr=runpy.run_path(str(refined))
    Aref=rr['s'];Qref=rr['cov2'][q2];Eref=rr['cov2'][e]
    assert Aref==F(757728514466301,20000000000000000)
    pairref=(Qref+2*Eref)/4
    wqref=sqrtup(Qref/4);weref=sqrtup(Eref/4)
    tripleref=wqref*(w4[b]**2+w4[a]*w4[c])+2*weref*w4[b]*(w4[a]+w4[c])
    totalref=Aref+pairref+tripleref+rquartic
    feeref=sprod*(1-totalref)
    Alo=sum((1-(9*sum(x*x for x in p)+m)*rr['PU'][p]) for p in [a,c,b,b])
    lower=sprod*(-1+Alo-tripleref-rquartic)
    assert feeref>F(7,10**7)
    assert lower>F(-68,10**7)
    out['refined_Schur_dependency_SHA256']=hashlib.sha256(refined.read_bytes()).hexdigest()
    out['true_refined_IBP_interval']={'first_upper':float(Aref),'pair_upper':float(pairref),'triple_abs':float(tripleref),'quartic_abs':float(rquartic),'total_upper':float(totalref),'Q_lower':float(lower),'Q_upper':float(-feeref),'exact_interval_guard':'-6.8e-6 < E_mu Q < -7e-7','PASS':True}
print(json.dumps(out,indent=2))
