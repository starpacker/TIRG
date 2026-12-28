"""Second-order directed Gaussian nested BL via positive hat interpolation."""
from pathlib import Path
import sys
Q=Path(__file__).parent
sys.path.insert(0,str(Q.parent/'fn_field_R5_density'))
from nested_BL import *
r=F(-4462154872427011,2251799813685248);u=F(7505999378950827,4503599627370496);a=F(6547816333015511,2251799813685248)
def groups_for(c):
 lev=sorted(set(K)-{0},reverse=True);old=F(0);g=[]
 for k in lev:
  v=1/(F(k)+c);inc=v-old;old=v;n=sum(1 for q in K if 0<q<=k);assert inc>0
  g.append((inc*n,F(1,n),k,n))
 for q in lev:assert sum(t[0]/t[3]for t in g if q<=t[2])==1/(F(q)+c)
 loc=[(0,1),(1,8),(8,15),(15,18),(18,22)];assert len(g)==22;out=[]
 for l,h in loc:
  z=g[l:h];mass=sum(t[0]for t in z);peak=sum(t[0]*t[1]for t in z)
  out.append((mass,peak/mass,z[-1][2],z[0][3]))
 return out
def hat_kernel(k,m,step):
 # Full hat area Δ, second moment Δ³/6; odd Taylor term integrates to0.
 # Local Gaussian |φ''| bound plus old global φ(0)/m.
 norm=1/iv.sqrt(2*iv.pi*I(m));d=F(abs(k))*step;near=max(F(0),d-step);far=d+step
 err0=norm/I(m)
 err1=norm*iv.exp(-I(near*near/(2*m)))*(1/I(m)+I(far*far/(m*m)))
 err=min(err0.b,err1.b)
 return I(step)*norm*iv.exp(-I(d*d/(2*m)))+I(step**3/12)*err
def initial_eps(A,U,lam,step):
 # f=A z²-U z⁴-G=−U(z²−A/(2U))².
 t0=A/(2*U);v=I(lam*U)
 def maxim(n):return iv.exp(I(F(n,2))*(iv.ln(I(F(n,2))/v)-1))
 M=I(lam)* (I(2*A+12*U*t0)+I(12*U)*maxim(1)) + I(16*lam*lam*U*U)*(I(t0)*maxim(2)+maxim(3))
 return M*I(step*step/8)
def run(p,c,step,wide=False):
 A=(c+(p-1)*a-p*r)/2;U=p*u/24;G=A*A/(4*U);groups=groups_for(c)
 Lout=[F(24 if wide else 8)];margin=15 if wide else 7
 for m,lam,cut,n in groups[:0:-1]:
  gap=F(ceil(hi(margin*iv.sqrt(I(m))/I(step))))*step;Lout.append(Lout[-1]+gap)
 Lout.reverse();Lt=F(24 if wide else 20);assert Lt*Lt>=2*A/U
 stats=[];values=None;prev_lam=None;prev_m=None
 for j,((m,lam,cut,n),Lz) in enumerate(zip(groups,Lout)):
  t0=time.perf_counter();nt=int(Lt/step);nz=int(Lz/step);assert nt*step==Lt and nz*step==Lz
  if j==0:
   eps=initial_eps(A,U,lam,step)
   f=[quant(min(iv.mpf(1),(iv.exp(I(lam*(A*(k*step)**2-U*(k*step)**4-G)))+eps).b))for k in range(-nt,nt+1)]
   tail=iv.exp(-I(lam*(U*Lt**4/2+G)))/I(lam*U*Lt**3)/iv.sqrt(2*iv.pi*I(m))
  else:
   assert len(values)==2*nt+1 and lam>=prev_lam and Lt>Lz
   # True h'' = derivative of Gaussian kernel; |h''|≤2/m.
   # h≤ linear interpolation of two node uppers + M Δ²/8.
   # Convex power q≥1: apply node correction BEFORE powering, then linear interpolate.
   eps=I(step*step/(4*prev_m));q=I(lam/prev_lam)
   f=[quant(iv.exp(q*iv.ln(min(iv.mpf(1),(iv.mpf(v)+eps).b))))for v in values]
   gap=Lt-Lz;tail=2*iv.sqrt(I(m)/(2*iv.pi))/I(gap)*iv.exp(-I(gap*gap/(2*m)))
  mx=nt+nz;g=[quant(hat_kernel(k,m,step))for k in range(mx+1)];ker=g[:0:-1]+g
  con,meta=conv(f,ker,2*nt,2*nz+1)
  values=[min(1.,hi(I(F(v,SCALE*SCALE))+tail))for v in con]
  stats.append(dict(cut=cut,largest_support=n,variance=float(m),lambda_BL=float(lam),input_limit=str(Lt),output_limit=str(Lz),interpolation_node_epsilon_upper=hi(eps),tail_normalized_upper=hi(tail),seconds=time.perf_counter()-t0,**meta))
  print('layer',j,stats[-1],flush=True);Lt=Lz;prev_lam=lam;prev_m=m
 nt=int(Lt/step);assert len(values)==2*nt+1
 eps=I(step*step/(4*prev_m));q=I(1/prev_lam);out=iv.mpf(0)
 for k,v in zip(range(-nt,nt+1),values):
  h=min(iv.mpf(1),(iv.mpf(v)+eps).b);out+=iv.exp(q*iv.ln(h))*hat_kernel(k,1/c,step)
 tail=2*iv.sqrt(I(c)/(2*iv.pi))/I(c*Lt)*iv.exp(-I(c*Lt*Lt/2))
 Zlo=I(F(1414740410065675,10**12));raw=iv.sqrt(det(a)/det(c))*iv.exp(I(G))*(out+tail);ratio=raw/Zlo**p
 result=dict(scope='second-order positive hat BL covariance staircase; exact binary R5 density',target=str(a),ref=str(c),p=p,step=str(step),wide=wide,layers=stats,outer_node_epsilon_upper=hi(eps),outer_tail_normalized_upper=hi(tail),raw_moment_upper=hi(raw),Z_lower=lo(Zlo),Lp_density_upper=hi(iv.exp(iv.ln(ratio)/p)))
 if p==2:result['CV_upper']=hi(iv.sqrt(ratio-1))
 print('FINAL',result,flush=True);return result
if __name__=='__main__':
 p=int(sys.argv[1]);step=F(sys.argv[3]);wide=p>=4
 j=run(p,F(sys.argv[2]),step,wide)
 (Q/f'DENSITY_P{p}_HAT_{step.denominator}.json').write_text(json.dumps(j,indent=2)+'\n')
