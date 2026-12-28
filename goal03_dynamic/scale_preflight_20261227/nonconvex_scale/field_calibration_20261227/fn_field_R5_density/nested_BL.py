"""Strict sequential-shell Gaussian Brascamp-Lieb density comparator.
Normalized scalar convolutions use upward fixed-point kernels and exact NTT/CRT.
All mathematical integration, no physical sampling.
"""
from pathlib import Path
from fractions import Fraction as F
from math import nextafter,inf,ceil
from collections import Counter
import json,subprocess,math,time,sys
from mpmath import iv
import sympy as sy
from r5_moments import W,K,N,r,u,I,lo,hi,cached,moments,lower
iv.dps=45;P=Path(__file__).parent
SCALE=2**45
def quant(z):
 # z∈[0,1] or certified positive upper, upward binary64 then power2 exact.
 x=nextafter(float(z.b),inf)
 return min(SCALE,max(0,ceil(x*SCALE)))
def primes(n,bound):
 p=(1<<61)-1;p-=((p-1)%n);out=[];mul=1
 while mul<=bound:
  while not sy.isprime(p):p-=n
  for a in range(2,1000):
   w=pow(a,(p-1)//n,p)
   if pow(w,n//2,p)!=1:break
  assert pow(w,n,p)==1 and pow(w,n//2,p)==p-1 and n*pow(n,p-2,p)%p==1 and w*pow(w,p-2,p)%p==1
  out.append((p,w));mul*=p;p-=n
 return out,mul
def conv(A,B,start,length):
 n=1
 while n<len(A)+len(B)-1:n*=2
 bound=min(len(A),len(B))*SCALE*SCALE;ps,M=primes(n,bound);assert M>bound
 inp=f'{len(A)} {len(B)} {n} {start} {length} {len(ps)}\n'+' '.join(map(str,A))+'\n'+' '.join(map(str,B))+'\n'+'\n'.join(f'{p} {w}'for p,w in ps)+'\n'
 out=subprocess.run([str(P/'positive_conv')],input=inp,text=True,capture_output=True,check=True)
 vals=[list(map(int,l.split()))for l in out.stdout.splitlines()];U=[0]*length;M0=1
 for (p,w),row in zip(ps,vals):
  assert row[0]==p and len(row)==length+1
  inv=pow(M0,-1,p)
  for j,z in enumerate(row[1:]):U[j]+=M0*((z-U[j])*inv%p)
  M0*=p
 assert M0==M and max(U)<=bound and min(U)>=0
 # Independently direct exact dot at five output positions including endpoints.
 for j in set([0,length//4,length//2,3*length//4,length-1]):
  k=start+j;assert U[j]==sum(A[i]*B[k-i]for i in range(max(0,k-len(B)+1),min(len(A),k+1)))
 return U,dict(ntt_size=n,CRT_moduli=[p for p,w in ps],integer_upper_bits=bound.bit_length(),direct_integer_checks=5)
def det(c):
 v=I(F(1))
 for k,n in Counter(K).items():v*=I(F(k)+c)**n
 return v
def run(a,c,step=F(1,200),cuts=(81,45,27,18,9,0)):
 A=(c+a-2*r)/2;U=u/12;G=A*A/(4*U);groups=[];prev=10**9
 for cut in cuts:
  s=[F(1)/(F(k)+c)for k in K if cut<k<=prev];prev=cut
  if s:groups.append((sum(s),max(s)/sum(s),cut,len(s)))
 assert sum(g[3]for g in groups)==N-1
 # Output half-widths: final z≤8; move outward 7 sd for each low shell,
 # exact rational margin in units of step, chosen by upward interval sqrt.
 Lout=[F(8)]
 for m,lam,cut,n in groups[:0:-1]:
  # ceil(7 sqrt(m)/step), guaranteed upper.
  gap=F(ceil(hi(7*iv.sqrt(I(m))/I(step))))*step
  Lout.append(Lout[-1]+gap)
 Lout.reverse();Lt=F(20);assert Lt*Lt>=2*A/U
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
 tab={F(3):cached(F(3)),a:(None,None,None,None,None,None,det(a))}
 Zlo=lower(moments(F(3),a,1,tab));ratio=second/Zlo**2
 row=dict(target=str(a),ref=str(c),cuts=list(cuts),step=str(step),layers=stats,Z_lower=lo(Zlo),second_upper=hi(second),L2_density_upper=hi(iv.sqrt(ratio)),CV_upper=hi(iv.sqrt(ratio-1)),outer_tail_normalized_upper=hi(tail),seconds=time.perf_counter()-t0)
 print('FINAL',row,flush=True);return row
if __name__=='__main__':
 step=F(sys.argv[1])if len(sys.argv)>1 else F(1,200)
 a=F('2.9078145815721927');row=run(a,F(9,5),step)
 (P/f'R5_NESTED_BL_{step.denominator}.json').write_text(json.dumps(dict(scope='rigorous R5 global density L2 through sequential-shell Gaussian BL exact fixed-point positive convolution',row=row),indent=2)+'\n')
