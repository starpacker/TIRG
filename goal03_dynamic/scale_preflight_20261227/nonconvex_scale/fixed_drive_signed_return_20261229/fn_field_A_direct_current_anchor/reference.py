from pathlib import Path
import json
src=Path(__file__).with_name('raw.py');env={'__file__':str(src)}
exec(src.read_text().split('# actual gamma projection divergence')[0],env)
globals().update({k:v for k,v in env.items()if not k.startswith('__')})
def negword(w):return tuple(sorted(neg(k)for k in w))
S=defaultdict(F)
sh=json.load(open(root/'tirg_actual_score_weighted_residual/LEDGER_SHIFT.json'))
shift=F(sh['shift_exact'])
for rr,vv in json.load(open(root/'tirg_actual_score_weighted_residual/SHIFTED_PHYSICAL_SCORE_TRIAL.json'))['terms']:
 w=tuple(map(tuple,rr));v=F(vv);S[w]+=v
 if len(w)==3:
  for i,j in combinations(range(3),2):
   if w[i]==neg(w[j]):S[(w[3-i-j],)]+=v*s(w[i])
S[((0,0,0),)]+=shift # exact gamma physical score, undo actual-trial alpha
s_v=sum(v*S.get(negword(w),0)*norm(w)for w,v in VB.items())
# Jγ=−δγM, c coefficients explicit.
K=lambda k:9*sum(i*i for i in k)
def c(k,l):
 q=neg(add(k,l))
 return F(2*(K(l)-K(k)))/(a(k)+a(l)+a(q))
@lru_cache(None)
def Jk(p):
 z=defaultdict(F)
 for k in W:
  l=sub(p,k)
  if l in WS:z[tuple(sorted((k,l)))]+=-a(k)*c(k,neg(p))
 return tuple((w,v)for w,v in z.items()if v)
@lru_cache(None)
def Jword(w):
 z=defaultdict(F)
 for i,k in enumerate(w):
  for r,v in Jk(k):
   for rr,cc in wigprod(r,w[:i]+w[i+1:]):z[rr]+=v*cc
 return z
def ivsub(a,b):return a[0]-b[1],a[1]-b[0]
def ivscale(a,x):return tuple(sorted((a[0]*x,a[1]*x)))
def ivadd(a,b):return a[0]+b[0],a[1]+b[1]
@lru_cache(None)
def ed(x,y,t):
 if x==y:return ivscale(expiv(-x*t),-t)
 return ivscale(ivsub(expiv(-y*t),expiv(-x*t)),1/(y-x))
@lru_cache(None)
def ed2(x,y,z,t):
 x,y,z=sorted((x,y,z))
 if x==z:return ivscale(expiv(-t*x),t*t/2)
 return ivscale(ivsub(ed(y,z,t),ed(x,y,t)),1/(z-x))
def current_pair(U,V):return Jword(V).get(negword(U),F(0))*norm(U)
result=[]
for n in range(1,5):
 t=n*h
 ch=ivscale(ivsub(expiv(-lam(G)*t),expiv(-lam(Fa)*t)),1/(lam(Fa)-lam(G)))
 S2=ivscale(ch,s_v);S1=(F(0),F(0))
 for w,b in Bword(Fa).items():
  p=current_pair(w,G)
  if p:S1=ivadd(S1,ivscale(ed2(lam(w),lam(Fa),lam(G),t),b*p))
 for w,b in Bword(G).items():
  p=current_pair(Fa,w)
  if p:S1=ivadd(S1,ivscale(ed2(lam(w),lam(Fa),lam(G),t),b*p))
 f2=ivscale(ivadd(S2,S1),2)
 result.append({'n':n,'f2_gamma_iv':[str(z)for z in f2],'f2_gamma_display':[float(z)for z in f2],'stationary':[float(z)for z in S2],'single_insertion':[float(z)for z in S1]})
out={'scope':'direct unamplified gamma comparator current coefficient, not true interacting dynamics or stationary law', 'sV_projected_W0_gamma_exact':str(s_v),'sV_projected_W0_gamma':float(s_v),'results':result}
print(json.dumps(out,indent=2));Path(__file__).with_name('REFERENCE_LEDGER.json').write_text(json.dumps(out,indent=2)+'\n')
