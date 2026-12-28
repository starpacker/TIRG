"""Disjoint actual quadratic wedge fees, signed common-orbit and generic residual pieces.
No claim that total fits scientific budget."""
from fractions import Fraction as F
from mpmath import iv
from pathlib import Path
from math import nextafter,inf
from itertools import product
import json
iv.dps=50
def I(x):
 x=F(x);return iv.mpf(x.numerator)/x.denominator
def up(x):return nextafter(float(x.b),inf)
def read(p):return json.loads(Path(p).read_text(),parse_float=F)
P='MH_WEAK_B_FOURSTEP_'
r=read(P+'QUADRATIC_REMAINING_BOUND.json');g=read(P+'OU_GRAD_REMAINDER.json');scores=read(P+'QUADRATIC_SCORE_MOMENT_GRID.json')
cs=list(map(F,('-.32214523903207487','.055769820959041455','-.9450461216465383')))
D=[1-F(1,1000)*(F(k)+F(17,10))for k in (9,18,45)]
def interp(p,z):
 a=4*z-1
 return I(p['L2'])**I(a)*I(p['L4'])**I(1-a)
rows=r['rows']
for l,R in enumerate(rows):
 for n in ('a','b'):
  rr=g['rows'][l]
  R[n]['Gr']={k:rr['nonharm_'+n][k]+rr['inner_shift_'+n][k] for k in ('L2','L4')}
  R[n]['G']={k:min(R[n]['G'][k],R[n]['Gr'][k]+rr['harm_ref_'+n][k])for k in ('L2','L4')}
nn0=read(P+'QUADRATIC_GATE_NN_BOUND.json')['rows'];w3=read(P+'QUADRATIC_GATE_NN_WICK_SPLIT.json')['rows']
quarter=Path(P+'QUADRATIC_OUQ_HARM_ACTUAL.json').exists()
for l,R in enumerate(rows):
 for n in ('a','b'):
  rr=g['rows'][l]
  R[n]['Gh']=rr['harm_ref_'+n]
  R[n]['Gqrem']={k:rr['after_quartic_ref_'+n][k]+rr['inner_shift_'+n][k] for k in ('L2','L4')}
  # P_N coefficientwise norm upper, P0 from exact fixed harmonic U ratio.
  N=nn0[l][n+'_N'];H=nn0[l][n+'_H']
  R[n]['Pn']={k:F(955,1000)*N['U_'+k]for k in ('L2','L4')}
  if n=='a':
   p,q=(l+1)%3,(l+2)%3;d0=[1-F(1,1000)*(k+1)for k in (9,18,45)]
   A=1-d0[p]*d0[q];ratio=(F(7,10000)*(D[p]+D[q])+F(45,1000)*A)/A
  else:
   Ql=(10,19,46)[l];A=F(Ql,1000);ratio=F(1,1000)*(F(7,10)+F(45,1000)*Ql)/A
  R[n]['P0']={k:ratio*H['U_'+k]for k in ('L2','L4')}
  R[n]['Nw']={k:w3[l][n+'_N']['rhoU_'+k]for k in ('L2','L4')}
def generic(u,v,name):
 score='T'if name=='J' else 'TH';cost=I(0)
 for l,R in enumerate(rows):
  A,B=R['a'][u],R['b'][v];fac=I(abs(cs[l])*(2+D[(l+1)%3]*D[(l+2)%3]+D[l]));best=iv.mpf('+inf')
  for t in scores:
   p=t['p'];span=1-F(1,p);lo=max(F(1,4),span-F(1,2));hi=min(F(1,2),span-F(1,4))
   for j in range(101):
    z=lo+(hi-lo)*F(j,100);w=span-z;v0=I(t[score])*interp(A,z)*interp(B,w)
    if v0.b<best.b:best=v0
  cost+=fac*best
 return up(cost)
out={}
for name in ('J','combined'):
 d={}
 d['P_P']=read(P+'QUADRATIC_MIXED_BOUND.json')['prices'][name]['bulk_bulk']
 d['H_H']=read(P+'QUADRATIC_HARMONIC_ACTUAL.json')['prices'][name]['sum']
 d['H_N+N_H']=read(P+'QUADRATIC_GATE_MIXED_ACTUAL.json')['prices'][name]['sum']
 d['P_H+H_P']=read(P+'QUADRATIC_BULK_HARM_ACTUAL.json')['prices'][name]['sum']
 d['N_N']=up(I(read(P+'QUADRATIC_GATE_NN_WICK_SPLIT.json')['prices'][name]['a_N_b_N'])+I(read(P+'QUADRATIC_NN_LINEAR_MIXED_ACTUAL.json')['prices'][name]['sum'])+3*I(read(P+'QUADRATIC_NN_LINEAR_ACTUAL.json')['prices'][name]['sum']))
 d['U_H']=read(P+'QUADRATIC_GATE_NN_BOUND.json')['prices'][name]['a_tail_b_H']
 d['U_N']=read(P+'QUADRATIC_GATE_NN_BOUND.json')['prices'][name]['a_tail_b_N']
 d['H_Gh+Gh_H']=read(P+'QUADRATIC_OUH_HARM_ACTUAL.json')['prices'][name]['sum']
 if quarter:
  d['H_Gq+Gq_H']=read(P+'QUADRATIC_OUQ_HARM_ACTUAL.json')['prices'][name]['sum']
  d['H_Gr']=generic('H','Gqrem',name);d['Gr_H']=generic('Gqrem','H',name)
 else:
  d['H_Gr']=generic('H','Gr',name);d['Gr_H']=generic('Gr','H',name)
 paid={('P','P'),('H','H'),('H','N'),('N','H'),('P','H'),('H','P'),('N','N'),('U','H'),('U','N'),('H','G'),('G','H')}
 for u,v in product(('P','H','N','G','T','U'),('P','H','N','G')):
  if (u,v) in paid:continue
  d[u+'_'+v]=generic(u,v,name)
 # disjoint pairwise refinements; replace only entire grouped pair.
 def replace(keys,v,newkey):
  old=sum(map(I,[d[k]for k in keys]),I(0));new=I(v)
  if new.b<old.b:
   for k in keys:del d[k]
   d[newkey]=up(new)
 replace(('P_N','N_P'),read(P+'QUADRATIC_BULKN_N_ACTUAL.json')['prices'][name]['sum'],'P_N+N_P')
 p=I(read(P+'QUADRATIC_OUH_BULK0_ACTUAL.json')['prices'][name]['sum'])
 p+=sum((I(generic(a,b,name))for a,b in [('Gh','Pn'),('Pn','Gh'),('Gr','P'),('P','Gr')]),I(0))
 replace(('P_G','G_P'),up(p),'P_G+G_P')
 p=I(read(P+'QUADRATIC_OUH_NLINEAR_ACTUAL.json')['prices'][name]['sum'])
 p+=sum((I(generic(a,b,name))for a,b in [('Gh','Nw'),('Nw','Gh'),('Gr','N'),('N','Gr')]),I(0))
 replace(('N_G','G_N'),up(p),'N_G+G_N')
 p=I(read(P+'QUADRATIC_OUH_OUH_ACTUAL.json')['prices'][name]['sum'])
 p+=sum((I(generic(a,b,name))for a,b in [('Gh','Gr'),('Gr','Gh'),('Gr','Gr')]),I(0))
 replace(('G_G',),up(p),'G_G_refined')
 out[name]=dict(prices={k:up(I(v))for k,v in d.items()},total=up(sum(map(I,d.values()),I(0))))
res=dict(scope='full actual quadratic Q envelope: all 6x4 disjoint components of residuals, centered bulk/h² tails/conditional rho harmonic/nonlinear/OU grad. Exact signed orbit common-gate where proved, generic Holder remaining. Not full fourstep or prep certificate.',results=out)
Path(P+'QUADRATIC_FULL_PRICE_V3.json').write_text(json.dumps(res,indent=2)+'\n');print(json.dumps(res,indent=2))
