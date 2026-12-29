from pathlib import Path
import json
root=Path(__file__).resolve().parent.parent
src=root/'fn_field_R3_A_r1_peano/tensor.py';env={'__file__':str(src)}
exec(src.read_text().split('N=defaultdict(F);')[0],env)
globals().update({k:v for k,v in env.items()if not k.startswith('__')})
S=defaultdict(F)
for rr,vv in json.load(open(root/'tirg_actual_score_weighted_residual/SHIFTED_PHYSICAL_SCORE_TRIAL.json'))['terms']:
 w=tuple(tuple(k)for k in rr);v=F(vv);S[w]+=v
 if len(w)==3:
  for i,j in combinations(range(3),2):
   if w[i]==neg(w[j]):S[(w[3-i-j],)]+=v*s(w[i])
S={w:v for w,v in S.items()if v}
def readrows(name,field):
 return {tuple(tuple(k)for k in w):F(v) for w,v in json.load(open(root/'fn_field_R3_A_r1_peano'/name))[field]}
N1=readrows('TENSOR_LEDGER.json','N1_rows');N2=readrows('TENSOR2_LEDGER.json','rows')
vc={tuple(tuple(k)for k in z['word']):F(z['v_c']) for z in json.load(open(root/'fn_history_R3_A_r0_peano/TENSOR_N1_ROWS.json'))}
Bvc=act_orbit(vc,Bword);joint=plus((N1,F(1)),(Bvc,F(1)))
def led(p):return {'mean':float(p.get((),0)),'sd':float(sqn(p))**.5,'variance_exact':str(sqn(p)),'orbits':dict(Counter(map(len,p)))}
print(json.dumps({'Bvc':led(Bvc),'joint_N1_plus_Bvc':led(joint)},indent=2),flush=True)
C=defaultdict(F,N2)
for w,v in joint.items():
 for z,t in S.items():
  for zz,u in wigprod(w,z):C[orb(zz)[0]]+=v*t*u
C={w:v for w,v in C.items()if v}
print(json.dumps({'scope':'exact selected Gaussian K=N2+sT(N1+Bvc); B physical shifted driver, vc=Agamma^-1 N0_first', 'mean':float(C.get((),0)),'mean_exact':str(C.get((),0)),'sd':float(sqn(C))**.5,'variance_exact':str(sqn(C)),'orbits':dict(Counter(map(len,C)))},indent=2),flush=True)
