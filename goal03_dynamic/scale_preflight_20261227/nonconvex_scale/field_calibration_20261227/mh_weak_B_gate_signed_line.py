"""Exact signed cubic gate derivative line for frozen B triad witness.
Directed arithmetic on deterministic rational source and perpendicular candidate line."""
from mh_weak_B_gate_hermite_line import *
def signed_poly(x,y0,f,kap):
 # Exact fixed rational witness and finite damping coefficients (not re-fit).
 ks=[9,18,45];D=[1-F(1,1000)*(F(k)+F(17,10))for k in ks]
 c0=[q*sum((D[(l+1)%3]*D[(l+2)%3])**j * D[l]**(3-j) for j in range(4))/4 for l,q in enumerate(C0)]
 W0=W1=W2=F(0)
 for t in tri:
  for l,r0 in enumerate(t):
   p=tuple(W[t[(l+1)%3]]);q=tuple(W[t[(l+2)%3]]);r=tuple(W[r0]);val=c0[l]/len(tri)
   a=x.get(p,F(0))*x.get(q,F(0));b=x.get(r,F(0))
   xp,yp,zp=[y0.get(d,F(0))for d in (p,q,r)];fp,fq,fr=[f.get(d,F(0))for d in (p,q,r)]
   W0+=val*(a*zp-b*xp*yp);W1+=val*(a*fr-b*(fp*yp+xp*fq));W2-=val*b*fp*fq
 # P=-(w0 He1+w1 He2+w2 He3)/kap; w0=W0+kap²W2; w1=kap W1,w2=kap²W2
 cs=[ivrat(W0)/kap+kap*ivrat(W2),ivrat(W1),kap*ivrat(W2)]
 p=[cs[1],-cs[0]+3*cs[2],-cs[1],-cs[2]]
 return p,cs
def integrate_signed(c,p,N,L=10):
 dd=deriv(deriv(c));dc=deriv(c);pd=deriv(p);pdd=deriv(pd);step=ivrat(F(2*L,N));Z=I(0);nk=0
 for j in range(N):
  a=ivrat(F(-L)+F(2*L*j,N));b=a+step;z=rng(a,b);m=(a+b)/2;v=pv(c,z)
  if v.a>=0:continue
  if v.b<0:
   E=iv.exp(v);beta=1-E;dp=-E*pv(dc,z);ddp=-E*(pv(dd,z)+pv(dc,z)**2)
   D=dens(z);f=D*beta;fp=D*(dp-z*beta);fpp=D*((z*z-1)*beta-2*z*dp+ddp)
   second=pv(p,z)*fpp+2*pv(pd,z)*fp+pv(pdd,z)*f
   rad=abs(second).b*step**3/24
   Z+=step*pv(p,m)*dens(m)*(1-iv.exp(pv(c,m)))+rng(-rad,rad)
  else:
   nk+=1;Z+=step*pv(p,z)*dens(z)*rng(I(0),1-iv.exp(v.a))
 rad=2*sum(abs(c0)*tail(k,L) for k,c0 in enumerate(p))
 return Z+rng(-rad,rad),nk
def main():
 x={(0,0,0):F(1,7)}
 for p,z in [((1,0,0),F(3,10)),((0,1,0),F(1,5)),((2,1,0),F(1,9)),((1,1,1),F(1,11))]:
  x[p]=z;x[tuple(-t for t in p)]=z
 # additional B direct visible legs to avoid all-zero witness in rational fixture
 for p,z in [((1,1,0),F(1,9))]:
  x[p]=z;x[tuple(-t for t in p)]=z
 f=force(x);fn=rdot(f,f);Gx=G(x);d={p:F(1 if (sum(abs(v)for v in p)+abs(p[0]))%2 else -1,21)for p in S}
 d=sm((d,1),(f,-rdot(d,f)/fn));assert rdot(d,f)==0
 from mh_hold_score_interval_line import h as hr
 rows=[]
 for scale in (F(1),F(0)):
  y0=sm((x,1),(Gx,-hr),(d,scale));co=coeffs(x,y0,f,Gx);kap=iv.sqrt(ivrat(2*hr/fn));c=[ivrat(q)*kap**i for i,q in enumerate(co)]
  P,cs=signed_poly(x,y0,f,kap);a,nk=integrate_signed(c,P,8192);m,_=integrate_interval(c,8192);separate=-sum(cs[j]*m[j+1]for j in range(3))
  # intervals should overlap; direct signed polynomial avoids separate interval amplification.
  assert a.a<=separate.b and separate.a<=a.b
  row=dict(scale=float(scale),kink_cells=nk,direct_signed_interval=bounds(a),separate_moments_interval=bounds(separate),moment_intervals=list(map(bounds,m)),signed_polynomial=list(map(bounds,P)))
  rows.append(row);print(row,flush=True)
 (HERE/'MH_WEAK_B_GATE_SIGNED_LINE.json').write_text(json.dumps(dict(scope='original MH deterministic exact rational source and transverse line, signed gate derivative only; not source/transverse population',rows=rows),indent=2)+'\n')
if __name__=='__main__':main()
