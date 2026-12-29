from pathlib import Path
p=Path(__file__).resolve().parent/'hidden_gamma_third_floor.py'
exec(p.read_text())
vv={1:[],2:[]}
for i in vis:
 sums={1:zero,2:zero}
 for p in H:
  for q in H:
   r=tuple(i[k]-p[k]-q[k] for k in range(3))
   if r in H:
    wt=S[p]*S[q]*S[r]/6; lam=1/S[p]+1/S[q]+1/S[r]
    for k in sums:sums[k]+=wt/lam**k
 for k in sums:vv[k].append(sums[k])
for k,vals in vv.items():
 upper=sum(v*n[1] for v,n in zip(vals,qnorm)); print('weighted inverse power',k,'mode weights',[float(v) for v in vals],'total upper',float(upper),'norm upper',float(interval_sqrt(upper)[1]))
 if k==1:assert upper<F('.000043')
 else:assert upper<F('.00000061')
