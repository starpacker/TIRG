"""Independent exact verification of parent's stored rational support vectors.
No floating proposals; no physical acquisition."""
import json,gzip,hashlib
from fractions import Fraction as F
from math import isqrt,factorial
from pathlib import Path
P=Path('../fn_history_original_band/SOURCE_AWARE_FORMS.json')
import sys
R=Path(sys.argv[1] if len(sys.argv)>1 else 'SIGNED_SUPPORT_GRID_R50.json')
S=Path('SIGNED_SOURCE_ROWS.json.gz')
form=json.load(open(P));res=json.load(open(R));src=json.load(gzip.open(S))
assert res['forms_sha256']==hashlib.sha256(P.read_bytes()).hexdigest()
assert res['source_sha256']==hashlib.sha256(S.read_bytes()).hexdigest()==form['source_sha256']
assert form['source_center']==src['source_center'] and form['source_gram']==src['gram']
assert form['matrix_sha256']=='bbedee846ab87e34bbe8193697d76069101bdce318b42fd3cdae3d01f4ed54ec'
def rt(v):
 assert v>=0
 q=10**70;n=isqrt(v*q*q//1)
 return F(n+int(n*n<v*q*q),q)
def dot(u,v):return sum(a*b for a,b in zip(u,v))
def qform(z,A):return sum(z[i]*z[j]*A[i][j]for i in range(len(z))for j in range(len(z)))
A=[list(map(F,r))for r in form['matrix']];IG=[list(map(F,r))for r in form['inverse_gram']]
raw=list(map(F,form['residual_l2_upper']));vv=[list(map(F,r))for r in src['gram']];center=list(map(F,src['source_center']))
# Verify all actions/Gram/residual accounting against stored exact integer receipts.
p=1<<40;T=10**12;X=10**18
assert (form['rhs_denominator'],form['trial_denominator'],form['action_denominator'])==(p*T,X,p*X)
for i in range(9):
 for j in range(9):
  assert IG[i][j]==F(dot(form['matrix_action'][i],form['trial_inverse'][j]),p*X*X)
 er=F(sum((abs(a*10**6-z)+w*10**6)**2 for a,z,w in zip(form['rhs'][i],form['matrix_action'][i],form['width'][i])),(p*X)**2)
 assert raw[i]**2>=er
floor=F(form['floor']);assert floor==F(1,4096)-F(226711011871348,1180591620717411303424)>F(1,8192)
k=F('.357');dmass=144*k-F('43.27802432937124');assert k==F(form['k']) and dmass==F(form['d'])
# Independently rederive original affine transport with outward rationals.
h=F('.004');alpha=F('47.974');beta=F('32.948');cap=F('.440748263061116');C=F('565.493');S0u=F('.106333973769486')
def en(z):
 assert 0<=z<=1
 return tuple(sum((-z)**j/factorial(j)for j in range(n))for n in (32,33))
def K(t):
 a0,a1=en(alpha*t);b0,b1=en(beta*t)
 return (b0-a1)/(alpha-beta),(b1-a0)/(alpha-beta)
assert 1/en((alpha-beta)*h)[0]<alpha/beta
t0=F('.00075')
def J(rate,t):a,b=en(rate*t);return (1-b)/rate,(1-a)/rate
ha,hb=J(alpha,h),J(beta,h);Hhi=(hb[1]-ha[0])/(alpha-beta)
Dlo=((en(beta*(h-t0))[0]-en(beta*h)[1])/beta-(en(alpha*(h-t0))[1]-en(alpha*h)[0])/alpha)/(alpha-beta)
Dhi=((en(beta*(h-t0))[1]-en(beta*h)[0])/beta-(en(alpha*(h-t0))[0]-en(alpha*h)[1])/alpha)/(alpha-beta)
Ehi=sum(t0/128*(i+1)*t0/128*K(h-t0*i/128)[1]for i in range(128))
a=K(h)[0]/h;b=Dlo/(2*h);c=(C*Ehi+cap*(Hhi-Dlo)+(Dhi-Dlo)*S0u)/(2*h)
eps=F('.345526233362120686')
xl=-center[0]-eps*rt(vv[0][0]);xu=-center[0]+eps*rt(vv[0][0])
erv=[F(0),a,F(0),b];yc=-(dot(erv,center)+c);yr=eps*rt(qform(erv,vv));yl=yc-yr;yu=yc+yr
assert xl>0 and yl>0 and F(4)**2<=yl/xu and F(22)**2>=yu/xl
assert center[1]+eps*rt(vv[1][1])<0
TU=F('.000000060485487861462305')/h;ratio=F(res['result']['target_ratio']);step=F(res['result']['step'])
# Reconstruct parent's grid tangent at G0=.004. More precise upper sqrt may differ ≤1e-60.
def rt60(v):
 N=10**60;n=isqrt(v*N*N//1);return F(n+int(n*n<v*N*N),N)
sc=2*ratio*TU;G0=F('.004');slope=rt60(sc/G0)/2;offset=rt60(sc*G0)/2
cost=[e*rt(1/floor)for e in raw]
lowers=[]
rows=res['result']['rows'];assert len(rows)==int((22-4)/step)+1
for i,row in enumerate(rows):
 t=F(row['t']);assert t==4+i*step
 w=[t,a/t,slope,b/t];v=qform(w,vv);assert v>0
 if row['beta'] is None: sup=eps*rt(v)
 else:
  z=list(map(F,row['beta']));assert len(z)==9 and z[0]==1
  lam=z[5]/t;assert z[5:]==[lam*x for x in w]
  qd=qform(z,A);qi=qform(z,IG);assert qi>=0
  Q=qd+(rt(qi)+dot(list(map(abs,z)),cost))**2
  c2=dmass/v;disc=lam*lam+c2*Q/k;assert disc>=0
  sup=(-lam+rt(disc))/(2*c2)
 margin=-dot(w,center)-c/t-offset-sup
 guard=step/2*(xu+yu/max(F(4),t-step/2)**2)
 lower=margin-guard
 # With 70-digit directed arithmetic independent lower >= parent's 60-digit directed lower.
 assert lower>=F(row['lower_exact'])-F('1e-55')
 assert lower>0
 lowers.append(lower)
worst=min(range(len(lowers)),key=lambda i:lowers[i])
print(json.dumps(dict(scope='independently reverified stored support vectors, zero floating optimization',ratio=str(ratio),points=len(rows),strict_min=float(lowers[worst]),worst_t=rows[worst]['t'],raw_moment_bounds={'x':[float(xl),float(xu)],'y_proxy':[float(yl),float(yu)]},t_opt_range_protected=True,original_forms_hash_verified=True,all_9x9_inverse_gram_and_residual_width_reverified=True,all_grid_nodes_valid=True),indent=2))
