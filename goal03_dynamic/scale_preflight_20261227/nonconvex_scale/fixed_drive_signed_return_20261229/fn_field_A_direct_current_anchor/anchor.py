from pathlib import Path
import json
root=Path(__file__).resolve().parent.parent
src=root/'fn_field_R3_A_r1_peano/check.py';env={'__file__':str(src)}
exec(src.read_text().split('# Exact r1_gamma')[0],env)
globals().update({k:v for k,v in env.items()if not k.startswith('__')})
# Bi-linear neutral W=F∇G; gamma projection W0= W-alpha∇(FG).
fg=tuple(sorted(Fa+G)); alpha=lam(G)/lam(fg)
def scalar_left(left,row):
 out=defaultdict(F)
 for w,v in row:
  for z,t in wigprod(left,w):out[orb(z)[0]]+=v*t
 return out
R=plus((scalar_left(Fa,Dk(G[0])),F(1)),(act_orbit({orb(fg)[0]:F(1)},Dword),-alpha))
VB=plus((scalar_left(Fa,Bk(G[0])),F(1)),(act_orbit({orb(fg)[0]:F(1)},Bword),-alpha))
# actual gamma projection divergence residual. Partial sparse correction psi1 (choose top 8 rank weighted incl all lower ranks).
high=sorted(((v*v*norm(w)/orb(w)[1],w,v)for w,v in R.items() if len(w)==6),reverse=True)
selected={w:v for _,w,v in high[:8]}; selected.update({w:v for w,v in R.items() if 0<len(w)<6})
psi1=gap_poly(selected)
Rnew=plus((R,F(1)),(Au(psi1),-F(1)))
# time anchor coefficient exact rational midpoint
xf,yf=lam(Fa),lam(G)
e1=expiv(-xf*h);e2=expiv(-yf*h)
civ=((e2[0]-e1[1])/(xf-yf),(e2[1]-e1[0])/(xf-yf)); cm=midpoint(civ)
def led(poly):return {'sd':float(sqn(poly))**.5,'mean':float(poly.get((),0)),'variance_exact':str(sqn(poly)),'orbits':dict(Counter(map(len,poly)))}
out={'scope':'actual divergence and physical source projection of fixed h Gaussian propagation anchor; actual propagation debt unpaid',
 'alpha':str(alpha),'time_factor':[str(v)for v in civ],'Rdiv':led(R),'V_dot_W0':led(VB),'time_scaled_Rdiv':led({w:v*cm for w,v in R.items()}),'time_scaled_V_dot_W0':led({w:v*cm for w,v in VB.items()}),
 'corrected_Rdiv':led(Rnew),'time_scaled_corrected_Rdiv':led({w:v*cm for w,v in Rnew.items()}),'selected_rank6':len(high[:8]),'rank6_all':len(high),
 'psi1_rows':[(w,str(v))for w,v in psi1.items()]}
print(json.dumps(out,indent=2));Path(__file__).with_name('LEDGER.json').write_text(json.dumps(out,indent=2)+'\n')
