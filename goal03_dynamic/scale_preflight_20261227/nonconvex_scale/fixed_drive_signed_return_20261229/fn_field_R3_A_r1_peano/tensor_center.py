from pathlib import Path
import json
src=Path(__file__).with_name('tensor.py');env={'__file__':str(src)}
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
 return {tuple(tuple(k)for k in w):F(v) for w,v in json.load(open(Path(__file__).with_name(name)))[field]}
N1=readrows('TENSOR_LEDGER.json','N1_rows');N2=readrows('TENSOR2_LEDGER.json','rows')
C=defaultdict(F,N2)
for w,v in N1.items():
 for z,t in S.items():
  for zz,u in wigprod(w,z):C[orb(zz)[0]]+=v*t*u
C={w:v for w,v in C.items()if v}
q={'scope':'γ reference corrected center Jc=N2γ+sT N1γ; N0γ=0. Not actual dynamic residual.',
 'mean':float(C.get((),0)),'mean_exact':str(C.get((),0)),'sd':float(sqn(C))**.5,'variance_exact':str(sqn(C)),'orbits':dict(Counter(map(len,C)))}
print(json.dumps(q,indent=2));Path(__file__).with_name('CENTER_LEDGER.json').write_text(json.dumps(q,indent=2)+'\n')
