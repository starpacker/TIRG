"""Exact momentum-block bound on Gaussian fourth moments of conditional controls.
All integer Fourier convolutions and rational Wick block masses; true density
transfer remains a separate certificate.
"""
from passive_conditional_bbar_gaussian_exact import *
from math import comb
def charge4(R,c,s,n):
 W=keys(R);L=4*R+1;sh=2*R;ix=lambda k:((k[0]+sh)*L+(k[1]+sh))*L+k[2]+sh
 PW=[[ix(tuple(a[i]+b[i]for i in range(3)))for b in W]for a in W]
 vals=[s,tuple(a*b for a,b in zip(s,c)),tuple(a*b*b for a,b in zip(s,c))]
 D=lcm(*(v.denominator for Z in vals for v in Z))
 a,b,d=[[int(v*D)for v in Z]for Z in vals]
 def con(a,b):
  z=[0]*L**3
  for u,ii in zip(a,PW):
   if u:
    for v,i in zip(b,ii):
     if v:z[i]+=u*v
  return z
 P0=con(a,a);P1=[2*z for z in con(a,b)];P2=[2*(x+y)for x,y in zip(con(a,d),con(b,b))]
 M=[]
 for j,k in enumerate(W):
  if n==3:
   q=ix(tuple(-x for x in k));T0,T1,T2=P0[q],P1[q],P2[q]
  else:
   T0=T1=T2=0
   for l,v in enumerate(W):
    q0=tuple(-k[i]-v[i]for i in range(3));q=ix(q0)
    T0+=a[l]*P0[q];T1+=b[l]*P0[q]+a[l]*P1[q]
    T2+=d[l]*P0[q]+2*b[l]*P1[q]+a[l]*P2[q]
  z=d[j]*T0+2*b[j]*T1+a[j]*T2
  assert z>=0;M.append(z)
 total=sum(M);assert total>0
 M1=F(max(M),total)
 if n==4:
  M2=[x*z+2*y*t+w*v for x,y,w,v,t,z in zip(P2,P1,P0,P2[::-1],P1[::-1],P0[::-1])]
  assert min(M2)>=0 and sum(M2)==total
  ratios=[M1,F(max(M2),total),M1]
 else:ratios=[M1,M1]
 norm=F(total,n*n*D**n);var=factorial(n)*norm
 # Full sym-product r=0 exact combinatorics; other symmetrizations contraction bound.
 factor=F(3)
 for r,ratio in enumerate(ratios,1):
  factor+=ratio*(comb(n,r)**2+F((factorial(r)*comb(n,r)**2)**2*factorial(2*n-2*r),factorial(n)**2))
 bound=iv.sqrt(iv.sqrt(ivf(factor*var*var)))
 return bound,dict(degree=n,variance=up(ivf(var)),max_block_fractions=[up(ivf(x))for x in ratios],fourth_over_variance2=up(ivf(factor)))
def normal_moment(n,v):
 if n%2:return F(0)
 return F(factorial(n),2**(n//2)*factorial(n//2))*v**(n//2)
def scalar4(poly,v,mult):
 q={0:F(1)}
 for j in range(4):
  p=defaultdict(F)
  for k,a in q.items():
   for l,b in poly.items():p[k+l]+=a*b
  q=p
 return iv.sqrt(iv.sqrt(ivf(sum(a*normal_moment(k+4*mult,v)for k,a in q.items()))))
def do(R,m,row):
 from passive_conditional_bbar_control import FieldStrang,PARAM,H
 M=FieldStrang(R,PARAM[R][0],0,H).model;g=F(float(M.g));r=F(str(PARAM[R][0]));u=F(R,3)
 W=keys(R);K=[9*sum(x*x for x in k)for k in W];s=tuple(1/(F(k)+m)for k in K)
 ks=sorted(set(K));ix={k:i for i,k in enumerate(ks)};co=[F(float(z))for z in row['control_coeff']];w=[F(float(z))for z in row['w_coeff']]
 c=tuple(co[ix[k]]for k in K);d=tuple(co[len(ks)+ix[k]]for k in K);S=sum(s);C0=sum(a*b for a,b in zip(c,s));C1=sum(a*b for a,b in zip(d,s))
 scalar={0:-w[0]+g*sum(k*v for k,v in zip(K,s))+2*sum(c)-2*sum(a*(k+r)*v for a,k,v in zip(c,K,s))-u*C0*S,2:-w[1]+2*sum(d)-2*sum(a*(k+r)*v for a,k,v in zip(d,K,s))-u*C0-u*C1*S,4:-w[2]-u*C1}
 q2={0:tuple(g*k-2*a*(k+r)-u*S*a-u*C0 for a,k in zip(c,K)),2:tuple(-2*b*(k+r)-u*a-u*S*b-u*C1 for a,b,k in zip(c,d,K)),4:tuple(-u*b for b in d)}
 q3={1:tuple(-u*a for a in c),3:tuple(-u*a for a in d)}
 q4={0:tuple(-u*a/3 for a in c),2:tuple(-u*a/3 for a in d)}
 b={};audit=[]
 for k,z in q2.items():
  a=[x*y for x,y in zip(z,s)];v=2*sum(x*x for x in a);f=3*v*v+48*sum(x**4 for x in a)
  b[2,k]=iv.sqrt(iv.sqrt(ivf(f)))
 for n,q in ((3,q3),(4,q4)):
  for k,z in q.items():
   b[n,k],rr=charge4(R,z,s,n);audit.append(dict(xpower=k,**rr))
 ex=json.loads((P/f'R{R}_PASSIVE_TWO_SCALE_GAP_CERTIFICATE.json').read_text())['exact'];B0=F(ex['cross_B0']);B1=F(ex['cross_B1'])
 vals=[]
 for mult in (0,1):
  first=scalar4(scalar,1/m,mult)
  each=[sum(z*iv.sqrt(iv.sqrt(ivf(normal_moment(4*(k+mult),1/m))))for (i,k),z in b.items()if i==n)for n in (2,3,4)]
  vals.append(first+sum(each))
 return dict(held=row['held'],reference_mass=str(m),polynomial_L4_upper=up(vals[0]),x_polynomial_L4_upper=up(vals[1]),weighted_L4_envelope=up(iv.sqrt(ivf(B0)*vals[0]**2+ivf(B1)*vals[1]**2)),block_audit=audit)
def block_toy():
 import itertools
 R=2;W=keys(R);K=[sum(x*x for x in k)for k in W];s=tuple(F(1,k+3)for k in K);c=tuple(F((-1)**k,k+2)for k in K);ix={k:i for i,k in enumerate(W)}
 for n in (3,4):
  blocks=[defaultdict(F)for _ in range(1,n)];total=F(0)
  for ids in itertools.product(range(len(W)),repeat=n-1):
   q=tuple(-sum(W[i][j]for i in ids)for j in range(3))
   if q not in ix:continue
   t=ids+(ix[q],);a=(sum(c[i]for i in t)/n)**2*prod(s[i]for i in t);total+=a
   for r,d in enumerate(blocks,1):d[tuple(sum(W[i][j]for i in t[:r])for j in range(3))]+=a
  _,res=charge4(R,c,s,n)
  assert abs(res['variance']-float(factorial(n)*total))<1e-12
  assert max(abs(x-float(max(d.values())/total))for x,d in zip(res['max_block_fractions'],blocks))<1e-12
  assert gram_setup(R,s)(c,c,n)==factorial(n)*total
 return True
if __name__=='__main__':
 assert block_toy()
 R=5;m=F(29,10)
 j=json.loads((P/f'R{R}_PASSIVE_CONDITIONAL_BBAR_CONTROL.json').read_text());out=[]
 for row in j['roots']:
  if row['config']=='energy' and row['reg']==.0001:
   z=do(R,m,row);out.append(z);print(z,flush=True)
 (P/f'R{R}_PASSIVE_CONDITIONAL_BBAR_CHARGE_L4.json').write_text(json.dumps(dict(scope='directed Gaussian L4 via exact Wick momentum-block contractions; no true Gibbs density transfer claimed',R=R,rows=out),indent=2)+'\n')
