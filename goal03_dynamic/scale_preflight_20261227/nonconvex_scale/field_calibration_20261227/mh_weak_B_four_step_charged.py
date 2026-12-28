"""Actual four-step passive MH Galerkin on charged sectors for B triad derivative.
Static mathematical pair quadrature, Gaussian Wick controls; no physical trajectories or population certificate.
"""
from mh_weak_B_galerkin_control import *
from itertools import permutations,product
from collections import Counter
from math import factorial
from scipy.linalg import solve
# Hermitian expectation of normalized complex Wick monomials.
def key(t):return tuple(sorted(t))
def norm(t):return math.prod(factorial(n)for n in Counter(t).values())
def wickprod(A,B):
 # all partial cross-contractions, multiplicities retained
 out=defaultdict(float)
 def rec(j,left,remain):
  if j==len(A):
   out[key(tuple(remain)+tuple(left))]+=1.;return
  p=A[j];rec(j+1,left,remain+[p])
  for n,q in enumerate(left):
   if p+q==122:rec(j+1,left[:n]+left[n+1:],remain)
 rec(0,list(B),[]);return out
fc=defaultdict(list);fm=np.zeros(123)
for i,p in enumerate(W):
 for j,q in enumerate(W):
  k=ix.get(tuple(p+q))
  if k is None:continue
  cc=-.18*float(p@q)*np.sqrt(v[i]*v[j])
  if cc:
   fc[k].append((i,j,cc))
   if i+j==122:fm[k]+=cc
def Bpoly(t,target):
 # B reference derivative of E[W_t(y)|x], projected on target Wick degree.
 out=defaultdict(float)
 for n,p in enumerate(t):
  rem=t[:n]+t[n+1:];factor=h/np.sqrt(v[p])*np.prod(D0[list(rem)])
  if len(rem)==target:out[key(rem)]+=factor*fm[p]
  for i,j,c in fc[p]:
   for k,mul in wickprod((i,j),rem).items():
    if len(k)==target:out[k]+=factor*c*mul
 return out
def neg(t):return key(tuple(122-i for i in t))
Cams=[(1,0,0),(1,1,0),(-2,-1,0)]
# Use fixed reference Gaussian circuit combination from prior stage.
cw=np.array([-.32214523903207487,.055769820959041455,-.9450461216465383])
rots=[]
for per in permutations(range(3)):
 for sig in product((-1,1),repeat=3):
  mat=np.eye(3,dtype=int)[list(per)]*np.array(sig)[:,None]
  rr=tuple(tuple(mat@np.array(p))for p in Cams)
  if rr not in [r[0] for r in rots]:rots.append((rr,np.array([ix[tuple(mat@w)]for w in W])))
# deterministic evenly spaced cubic orientations; no selection from estimated means
rotids=[r[1] for r in rots[::6]]
if len(rotids)<4:rotids=[r[1] for r in rots[::3]]
def setup_sector(l):
 r=np.array(Cams[l]);rid=ix[tuple(r)];p=ix[tuple(-np.array(Cams[(l+1)%3]))];q=ix[tuple(-np.array(Cams[(l+2)%3]))]
 pairs=sorted(set((i,j)for i,x in enumerate(W)for j,y in enumerate(W)if i<=j and np.array_equal(x+y,r)))
 gr=defaultdict(list)
 for i,x in enumerate(W):
  for j,y in enumerate(W):
   k=ix.get(tuple(r-x-y))
   if k is not None:gr[tuple(sorted((int(K[i]),int(K[j]),int(K[k]))))].append((i,j,k))
 gs=sorted(gr);ts=np.array([t for k in gs for t in gr[k]]);cs=np.array([len(gr[k])for k in gs]);st=np.cumsum(np.r_[0,cs[:-1]])
 nw=np.array([sum(int(i+j==122)+int(i+k==122)+int(j+k==122)for i,j,k in gr[k0])/len(gr[k0])for k0 in gs])
 em=np.array([norm(t)for t in pairs],float);om=np.r_[1,6/cs];ed=np.array([1-np.prod(D0[list(t)]) for t in pairs]);od=np.r_[1-D0[rid],[1-np.prod(D0[list(gr[k0][0])]) for k0 in gs]]
 # wick covariance exact sparse coefficients for each group.
 o_maps=[{(rid,):1.}]+[{t:n/len(gr[k0])for t,n in Counter(map(key,gr[k0])).items()}for k0 in gs]
 J=np.zeros((len(pairs),len(o_maps)))
 pi={t:j for j,t in enumerate(pairs)}
 for j,m in enumerate(o_maps):
  for t,c in m.items():
   for p0,z in Bpoly(t,2).items():
    if p0 in pi:J[pi[p0],j]+=c*z*norm(p0)
 for i,t in enumerate(pairs):
  v1=Bpoly(t,1);v3=Bpoly(t,3)
  for j,m in enumerate(o_maps):
   v0=v1 if j==0 else v3
   J[i,j]-=sum(c*v0.get(o,0.)*norm(o)for o,c in m.items())
 return dict(rid=rid,pairs=np.array(pairs),ia=pi[key((p,q))],triples=ts,counts=cs,starts=st,nwick=nw,o_maps=o_maps,em=em,om=om,ed=ed,od=od,J0=J,
             a_scale=1/np.sqrt(v[p]*v[q]),b_scale=1/np.sqrt(v[rid]))
sectors=[setup_sector(l)for l in range(3)]
def feat_sector(z,S):
 p,q=S['pairs'].T;i,j,k=S['triples'].T
 e=z[:,p]*z[:,q];o=np.add.reduceat(z[:,i]*z[:,j]*z[:,k],S['starts'],axis=1)/S['counts']
 return e,np.column_stack((z[:,S['rid']],o-z[:,S['rid'],None]*S['nwick'][None]))
def cov(f,fy,w,wa):
 d=fy-f;return f.conj().T@((w-wa)[:,None]*f)+fy.conj().T@(wa[:,None]*fy),d.conj().T@(wa[:,None]*d)
def accum_sector(x,y,w,alpha,tspan,S):
 # average of symmetry-related exact quadratic/cubic matrix elements, not a different camera
 M1=D1=M2=D2=J=None
 for rid in rotids:
  e,o=feat_sector(x[:,rid],S);ey,oy=feat_sector(y[:,rid],S);wa=w*alpha/2
  m1,d1=cov(e,ey,w,wa);m2,d2=cov(o,oy,w,wa)
  j=e.conj().T@((wa*tspan)[:,None]*oy)-ey.conj().T@((wa*tspan)[:,None]*o)
  M1=m1 if M1 is None else M1+m1;D1=d1 if D1 is None else D1+d1;M2=m2 if M2 is None else M2+m2;D2=d2 if D2 is None else D2+d2;J=j if J is None else J+j
 return [z.real/len(rotids)for z in (M1,D1,M2,D2,J)]
def sums(a,b):return [x+y for x,y in zip(a,b)]if a is not None else b
def matrix(S):return [np.diag(S['em']),np.diag(S['em']*S['ed']),np.diag(S['om']),np.diag(S['om']*S['od']),S['J0']]
def invpow(M,D,e):
 M=(M+M.T)/2;D=(D+D.T)/2;ss,U=eigh(M);keep=ss>max(ss)*1e-9
 if min(ss)<-1e-8:raise ValueError(('mass',min(ss),max(ss)))
 V=U[:,keep]/np.sqrt(ss[keep]);lam,Qq=eigh(V.T@D@V)
 if min(lam)<-1e-6 or max(lam)>2+1e-6:raise ValueError(('Dirichlet',min(lam),max(lam)))
 # coefficient update K=M^{-1}(M-D); projected initial vector.
 c=Qq.T@V.T@M@e;return [V@Qq@((1-lam)**j*c) for j in range(5)],(float(min(lam)),float(max(lam)))
def prepare(M,D,b,n):
 ss,U=eigh((M+M.T)/2);assert min(ss)>0
 V=U/np.sqrt(ss);lam,E=eigh(V.T@D@V);assert min(lam)>-1e-6 and max(lam)<2+1e-6
 return V@E@(np.array([sum((1-x)**j for j in range(n))for x in lam])*(E.T@V.T@b))
def sample(zz):
 x=realvec(zz[:,:123])*np.sqrt(v)[None];eta=realvec(zz[:,123:]);G,f,U,quart=model(x);y=x-h*G+math.sqrt(2*h)*eta;Gy,fy,Uy,_=model(y)
 alpha=np.exp(np.minimum(0.,U-Uy-np.sum(abs(x-y+h*Gy)**2,axis=1)/(4*h)+np.sum(abs(y-x+h*G)**2,axis=1)/(4*h)))
 tf=.5*np.sum((f.conj()*(y-x+h*G)).real,axis=1);tr=.5*np.sum((fy.conj()*(x-y+h*Gy)).real,axis=1)
 w=np.exp(a*np.sum(abs(x)**2,axis=1)/2-quart/24)
 yg=D0[None]*x+np.sqrt(sig2)[None]*eta;_,fyg,_,_=model(yg)
 tfg=h*np.sum((f.conj()*(yg-D0[None]*x)).real/sig2[None],axis=1);trg=h*np.sum((fyg.conj()*(x-D0[None]*yg)).real/sig2[None],axis=1)
 return x,y,w,alpha,tf,tr,yg,tfg,trg
def cp_exact(S,A,O):
 # invariant cubic/linear Wick covariance of the real preparation difference
 poly=defaultdict(float);t=tuple(S['pairs'][S['ia']]);r=S['rid']
 for j,c in enumerate(O):
  for v0,vv in S['o_maps'][j].items():
   for k,mul in wickprod(neg(t),v0).items():
    if len(k)in (1,3):poly[k]+=c*vv*mul
 for j,c in enumerate(A):
  for k,mul in wickprod(neg(tuple(S['pairs'][j])),(r,)).items():
   if len(k)in (1,3):poly[k]-=c*mul
 q=np.r_[poly.get((61,),0.),[sum(poly.get(key(t),0.)*norm(t)for t in groups[ke])/len(groups[ke]) for ke in keys]]
 return q
def cp_arr(x,S,A,O):
 z=x/np.sqrt(v)[None];val=np.zeros(len(x))
 for rid in rotids:
  e,o=feat_sector(z[:,rid],S)
  val+=(e[:,S['ia']].conj()*(o@O)-(e@A).conj()*o[:,0]).real/len(rotids)
 return val
def run(root,lg):
 Z=ndtri(qmc.Sobol(246,scramble=True,seed=root).random_base2(lg));R=[None]*3;Gg=[None]*3;H=Hg=None;sw=0.
 for st in range(0,len(Z),32):
  x,y,w,al,tf,tr,yg,tfg,trg=sample(Z[st:st+32]);z=x/np.sqrt(v)[None];zy=y/np.sqrt(v)[None];zg=yg/np.sqrt(v)[None]
  ff=feat(x);H=sums(H,list(stat(len(x),ff,feat(y),w,al,tf,tr)));Hg=sums(Hg,list(stat(len(x),ff,feat(yg),np.ones(len(x)),np.ones(len(x)),tfg,trg)))
  for l,S in enumerate(sectors):
   R[l]=sums(R[l],accum_sector(z,zy,w,al,tf-tr,S));Gg[l]=sums(Gg[l],accum_sector(z,zg,np.ones(len(x)),np.ones(len(x)),tfg-trg,S))
  sw+=sum(w)
 N=len(Z);hr=[z/sw for z in H];hc=[z/sw-g/N+k for z,g,k in zip(H,Hg,[M0,Dg,b0])]
 hb=[np.array([prepare(*h0,n) for n in (48,52,56,60)]).mean(0)for h0 in (hr,hc)]
 states=[]
 for l,S in enumerate(sectors):
  raw=[z/sw for z in R[l]];ctrl=[z/sw-g/N+k for z,g,k in zip(R[l],Gg[l],matrix(S))]
  modes=[]
  for vs in (raw,ctrl,matrix(S)):
   ee=np.eye(len(S['em']))[S['ia']];oo=np.eye(len(S['om']))[0]
   Pe,s1=invpow(vs[0],vs[1],ee);Po,s2=invpow(vs[2],vs[3],oo)
   pp=sum(Pe[j]@vs[4]@Po[3-j] for j in range(4));q=cp_exact(S,Pe[4],Po[4])
   modes.append(dict(A=Pe[4],O=Po[4],P=pp,Cg=q,sp=(s1,s2),AA=np.array(Pe),OO=np.array(Po),M1=vs[0],D1=vs[1],M2=vs[2],D2=vs[3],J=vs[4]))
  states.append(modes)
 # prep expectation C_h using independent fixed mathematical source panel (zero additional physical draws).
 # no pair kernel evaluations needed; compute actual Gibbs x, covariance with fixed S_l.
 est=np.zeros((3,2,len(b0)));estg=est.copy();sw2=0.
 Y=ndtri(qmc.Sobol(123,scramble=True,seed=root+190000).random_base2(lg))
 for st in range(0,len(Y),64):
  x=realvec(Y[st:st+64])*np.sqrt(v)[None];y=field(x);w=np.exp(a*np.sum(abs(x)**2,axis=1)/2-np.mean(y**4,axis=(1,2,3))/24);f=feat(x)
  for l,S in enumerate(sectors):
   for j in range(2):
    md=states[l][j];p=cp_arr(x,S,md['A'],md['O']);est[l,j]+=f.T@(w*p);estg[l,j]+=f.T@p
  sw2+=sum(w)
 np.savez_compressed(HERE/f'MH_WEAK_B_CHARGED_TRIAL_{root}_{lg}.npz', **{f'{l}_{j}_{k}':states[l][j][k] for l in range(3)for j in range(3)for k in ('AA','OO','M1','D1','M2','D2','J')},hraw=hb[0],hcontrolled=hb[1],hraw_all=np.array([prepare(*hr,n) for n in (48,52,56,60)]),hcontrolled_all=np.array([prepare(*hc,n) for n in (48,52,56,60)]),h_M=hc[0],h_D=hc[1],h_b=hc[2])
 rows=[]
 for j in range(3):
  pr=[];prop=[]
  for l,S in enumerate(sectors):
   md=states[l][j];scale=S['a_scale']*S['b_scale']
   if j==2:pe=md['Cg']@np.array([prepare(M0,Dg,b0,n)for n in (48,52,56,60)]).mean(0)
   else:
    cg=est[l,j]/sw2
    if j==1:cg=cg-estg[l,j]/len(Y)+md['Cg']
    pe=cg@hb[j]
   pr.append(pe/scale);prop.append(md['P']/scale)
  rows.append(dict(method=('actual_raw','actual_Gaussian_control','Gaussian_exact')[j],prep=pr,propagation=prop,prep_combined=float(cw@pr),prop_combined=float(cw@prop),total=float(cw@(np.array(pr)+np.array(prop))),sector_eigen_ranges=[md[j]['sp']for md in states]))
 return dict(root=root,nodes=len(Z),mathematical_source_nodes=len(Y),rotation_count=len(rotids),sectors=[(len(S['em']),len(S['om']))for S in sectors],rows=rows)
if __name__=='__main__':
 out=[]
 for root,lg in ((8351,11),(8352,11),(8353,12)):
  r=run(root,lg);out.append(r);print(json.dumps(r),flush=True);(HERE/'MH_WEAK_B_FOUR_STEP_CHARGED.json').write_text(json.dumps(dict(scope='actual static pair Galerkin approximation of four-step original passive kernel; exact Gaussian control; not a population response certificate',runs=out),indent=2)+'\n')
