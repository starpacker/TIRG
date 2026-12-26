"""Parity-projected density mass on original verified Galerkin band."""
from pathlib import Path
import sys,json,time
from fractions import Fraction as F
here=Path(__file__).resolve().parent
ROOT=Path('/tmp/tirg-active/goal03_dynamic')
sys.path.insert(0,str(ROOT/'density_adjoint4'))
import certificate as ce
from certificate import read,up,root,T
k=F('.357');alpha=(1-ce.eta)/k-1;d=144*k-ce.b
space=here.parent/'band144'
assert 0<alpha<F(1,4) and d>0
def main():
 old_cert=read('density_adjoint4/fixed');h,g,l,a,w=ce.low();print('low ready',flush=True)
 old=(ce.k,ce.metric);ce.k=k;ce.metric=lambda lam,x=alpha:old[1](lam,x)
 out={}
 try:
  # same constraint offset 2 k g in ce.small for every projected norm;
  # high source unchanged. Constant free, fix the previous value.
  for mode in ('odd','even','zero','total'):
   if mode=='total':
    z=read('density_mark_center/mass');out[mode]=z;continue
   mask=[bool(len(H)%2)if mode=='odd'else bool(len(H)>0 and len(H)%2==0)if mode=='even'else False for H in h]
   pa=[v if b else F()for v,b in zip(a,mask)]
   source=[x+2*d*y for x,y in zip(l,pa)];source[0]=F('-.55')
   vals,row=ce.small(h,source,a,w)
   assert up(root(row['mass2']-1))==old_cert['sigma']
   with ce.native('integer.c')as api:
    raw=ce.setup(api,h,g,vals)
    for degree in(6,7,8):
     for i,r,s in old_cert['hist'][str(degree)]:
      dd=ce.metric(F(degree*1487,500)+9*i)
      row[degree,'shifted']+=F(r if dd<0 else s,T*T)/dd
    signed=ce.cross(api,space)
   direct=sum(row[j,'shifted']for j in range(9))
   trial=sum(v*v/t for v,t in zip(pa,w))
   out[mode]=dict(k=str(k),alpha=str(alpha),d=str(d),constant=str(source[0]),sigma_g2=up(trial),direct=up(direct),**signed)
   print(mode,'trial²',up(trial),'direct',up(direct),flush=True)
   (here/f'{mode}_source.json').write_text(json.dumps(out[mode],separators=(',',':'))+'\n')
  # exact low quadratic coefficients for arbitrary (wo,we) and fixed high source:
  sources=[]
  for H,x,v,t in zip(h,l,a,w):
   if not H:x=F('-.55')
   L=ce.metric(F(ce.c.rate(H),500))
   sources.append((x,2*d*v if len(H)%2 else F(),2*d*v if len(H)>0 and len(H)%2==0 else F(),1/(L*t)))
  q=[[sum(z[i]*z[j]*z[3]for z in sources)for j in range(3)]for i in range(3)]
  hi=F()
  for degree in(6,7,8):
   for i,r,s in old_cert['hist'][str(degree)]:
    dd=ce.metric(F(degree*1487,500)+9*i);hi+=F(r if dd<0 else s,T*T)/dd
  q[0][0]+=hi
  poly=[[str(z)for z in row]for row in q]
  for mode,u,v in [('zero',0,0),('odd',1,0),('even',0,1),('total',1,1)]:
   x=[1,u,v];z=sum(x[i]*x[j]*q[i][j]for i in range(3)for j in range(3))
   assert F(out[mode]['direct'])>=z and F(out[mode]['direct'])-z<F(1,10**17)
  (here/'direct_poly.json').write_text(json.dumps(poly)+'\n')
 finally:ce.k,ce.metric=old
if __name__=='__main__':main()
