from pathlib import Path
import json
root=Path(__file__).resolve().parent.parent
src=root/'fn_field_A_direct_current_anchor/raw.py';env={'__file__':str(src)}
exec(src.read_text().split('# actual gamma projection divergence')[0],env)
globals().update({k:v for k,v in env.items()if not k.startswith('__')})
# C=dF wedge dG, P=A2γ^-1 C=C/(λF+λG); shifted physical V dot δμP
# = V·Wγ + [(DF)(BG)−(DG)(BF)]/(λF+λG).
delta=defaultdict(F)
for L,R,sg in [(Fa,G,1),(G,Fa,-1)]:
 for w,v in Dword(L).items():
  for z,t in Bword(R).items():
   for k,c in wigprod(w,z):delta[orb(k)[0]]+=sg*v*t*c/lam(fg)
delta={w:v for w,v in delta.items()if v}
VWT=plus((VB,F(1)),(delta,F(1)))
S=defaultdict(F)
for rr,vv in json.load(open(root/'tirg_actual_score_weighted_residual/SHIFTED_PHYSICAL_SCORE_TRIAL.json'))['terms']:
 w=tuple(map(tuple,rr));v=F(vv);S[w]+=v
 if len(w)==3:
  for i,j in combinations(range(3),2):
   if w[i]==neg(w[j]):S[(w[3-i-j],)]+=v*s(w[i])
def expectation_s(poly):
 return sum(v*S.get(tuple(sorted(neg(k)for k in w)),0)*norm(w)for w,v in poly.items())
def led(poly):
 return {'sd':float(sqn(poly))**.5,'mean':float(poly.get((),0)),'variance_exact':str(sqn(poly)),'orbits':dict(Counter(map(len,poly)))}
ch=((expiv(-lam(G)*h)[0]-expiv(-lam(Fa)*h)[1])/(lam(Fa)-lam(G)),(expiv(-lam(G)*h)[1]-expiv(-lam(Fa)*h)[0])/(lam(Fa)-lam(G)))
out={'scope':'exact actual two-form test δ_mu P, reference Wick norms and mean; actual residual projection unequal, no propagation certificate',
 'P_gap':str(lam(fg)),'V_Wgamma':led(VB),'V_delta_adjustment':led(delta),'V_WT':led(VWT),'gamma_sT_V_WT_exact':str(expectation_s(VWT)),'gamma_sT_V_WT':float(expectation_s(VWT)),
 'gamma_sT_V_W_gamma':float(expectation_s(VB)),'gamma_sT_V_delta':float(expectation_s(delta)),'ch':[str(z)for z in ch],
 'half_stationary_reference':[float(z*expectation_s(VWT))for z in ch]}
print(json.dumps(out,indent=2));Path(__file__).with_name('SOURCE_LEDGER.json').write_text(json.dumps(out,indent=2)+'\n')
