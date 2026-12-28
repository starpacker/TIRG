from pathlib import Path
import sys
Q=Path(__file__).parent
sys.path.insert(0,str(Q.parent/'fn_field_R5_density'))
from nested_BL import *
# Actual binary64 parameters; Z lower is outward decimal below independent exact audit.
r=F(-4462154872427011,2251799813685248)
u=F(7505999378950827,4503599627370496)
a=F(6547816333015511,2251799813685248)
def run(a,c,p,step=F(1,200),cuts=(81,45,27,18,9,0)):
 A=(c+(p-1)*a-p*r)/2;U=p*u/24;G=A*A/(4*U);groups=[]
 lev=sorted(set(K)-{0},reverse=True);old=F(0);total=F(0)
 for k in lev:
  v=1/(F(k)+c);inc=v-old;old=v;n=sum(1 for q in K if 0<q<=k);assert inc>0
  groups.append((inc*n,F(1,n),k,n));total+=inc*n
 assert total==sum(F(1)/(F(q)+c)for q in K if q)
 # Every Fourier mode sees its correct variance by telescoping; zero remains independent.
 for q in lev:assert sum(g[0]/g[3]for g in groups if q<=g[2])==1/(F(q)+c)
 # Merge consecutive covariance increments, not disjoint physical mode groups.
 # Group spectral max is sum increments, attained at the lowest modes.
 loc=[(0,1),(1,8),(8,15),(15,18),(18,22)];oldg=groups;groups=[]
 assert len(oldg)==22
 for l,h in loc:
  z=oldg[l:h];mass=sum(t[0]for t in z);peak=sum(t[0]*t[1]for t in z)
  groups.append((mass,peak/mass,z[-1][2],z[0][3]))
 # Output half-widths: final z≤8; move outward 7 sd for each low shell,
 # exact rational margin in units of step, chosen by upward interval sqrt.
 Lout=[F(24)]
 for m,lam,cut,n in groups[:0:-1]:
  # ceil(7 sqrt(m)/step), guaranteed upper.
  gap=F(ceil(hi(15*iv.sqrt(I(m))/I(step))))*step
  Lout.append(Lout[-1]+gap)
 Lout.reverse();Lt=F(24);assert Lt*Lt>=2*A/U
 # Initial normalized g=exp(λ*(g-G)); compute cell max exactly.
 values=None;stats=[];t0=time.perf_counter()
 for j,((m,lam,cut,n),Lz)in enumerate(zip(groups,Lout)):
  start=time.perf_counter();nt=int(2*Lt/step);nz=int(2*Lz/step);tmin=-nt//2;zmin=-nz//2
  assert nt*step==2*Lt and nz*step==2*Lz
  if j==0:
   f=[]
   for k in range(tmin,tmin+nt):
    a0=step*k;b0=a0+step;l=F(0)if a0<=0<=b0 else min(a0*a0,b0*b0);hi0=max(a0*a0,b0*b0)
    q=min(hi0,max(l,A/(2*U)));g=A*q-U*q*q
    f.append(quant(iv.exp(I(lam*(g-G)))))
   # true quartic tail; normalized at G; Gaussian density max.
   tail=iv.exp(-I(lam*(U*Lt**4/2+G)))/I(lam*U*Lt**3)/iv.sqrt(2*iv.pi*I(m))
  else:
   assert len(values)==nt and Lt>Lz
   f=[quant(iv.exp(I(lam)*iv.mpf(x)))for x in values]
   gap=Lt-Lz
   # previous normalized function ≤1 even outside grid.
   tail=2*iv.sqrt(I(m)/(2*iv.pi))/I(gap)*iv.exp(-I(gap*gap/(2*m)))
  # kernel = upper probability mass in tcell for any z in its cell.
  # Gaussian cell probability max at nearest center; midpoint integral
  # upper remainder Δ³ sup|φ''|/24 with sup≤φ(0)/m.
  norm=1/iv.sqrt(2*iv.pi*I(m));err=I(step**3/(24*m))*norm
  hmin=zmin-(tmin+nt-1);hmax=(zmin+nz-1)-tmin
  mx=max(abs(hmin),abs(hmax));g=[]
  for k in range(mx+1):
   d=F(0) if not k else (F(k)-F(1,2))*step
   g.append(quant(I(step)*norm*iv.exp(-I(d*d/(2*m)))+err))
  ker=[g[abs(k)]for k in range(hmin,hmax+1)]
  con,meta=conv(f,ker,zmin-(tmin+hmin),nz)
  values=[]
  for v in con:
   upper=I(F(v,SCALE*SCALE))+tail
   # normalized value ≤1 exact; use min upper.
   z=min(iv.mpf(1),upper.b)
   values.append(min(0.,hi(iv.ln(z)/I(lam))))
  stats.append(dict(cut=cut,modes=n,variance=float(m),lambda_BL=float(lam),input_limit=str(Lt),output_limit=str(Lz),tail_normalized_upper=hi(tail),seconds=time.perf_counter()-start,**meta))
  print('layer',j,stats[-1],flush=True);Lt=Lz
 # final outer zero mode exact directed normalized integral and tail.
 nz=len(values);zmin=-nz//2;norm=iv.sqrt(I(c)/(2*iv.pi));out=iv.mpf(0)
 for j,v in enumerate(values):
  k=zmin+j;l=step*k;q=l+step;d=F(0)if l<=0<=q else min(abs(l),abs(q))
  out+=iv.exp(iv.mpf(v)-I(c*d*d/2))*I(step)*norm
 tail=2*norm/I(c*Lt)*iv.exp(-I(c*Lt*Lt/2))
 second=iv.sqrt(det(a)/det(c))*iv.exp(I(G))*(out+tail)
 Zlo=I(F(1414740410065675,10**12));ratio=second/Zlo**p
 row=dict(target=str(a),ref=str(c),cuts=[g[2]for g in groups],step=str(step),layers=stats,Z_lower=lo(Zlo),second_upper=hi(second),p=p,Lp_density_upper=hi(iv.exp(iv.ln(ratio)/p)),outer_tail_normalized_upper=hi(tail),seconds=time.perf_counter()-t0)
 print('FINAL',row,flush=True);return row

if __name__=='__main__':
 p=int(sys.argv[1]);c=F(sys.argv[2]);step=F(sys.argv[3])
 row=run(a,c,p,step)
 (Q/f'DENSITY_P{p}_STAIR5_WIDE_{step.denominator}.json').write_text(json.dumps(dict(scope='strict R5 binary Gaussian density Lp via nested BL and exact fixed-point convolution',row=row),indent=2)+'\n')
