from pathlib import Path
from fractions import Fraction as F
import json
from math import isqrt
root=Path(__file__).resolve().parent.parent;src=root/'tirg_fixed_movie_multilag_rank/LEDGER.json'
r=json.loads(src.read_text())
def ivadd(a,b):return a[0]+b[0],a[1]+b[1]
def mul(a,b):
 z=[i*j for i in a for j in b];return min(z),max(z)
def ivsub(a,b):return ivadd(a,(-b[1],-b[0]))
def absmin(a):return 0 if a[0]<=0<=a[1]else min(map(abs,a))
def absmax(a):return max(map(abs,a))
out={}
for mass,blocks in r.items():
 rows=[[list(map(F,L[k]['exact']))for k in ['JJ','Jlambda']]for L in blocks['3']['lags']]
 j=max(range(4),key=lambda k:absmin(rows[k][1]))
 candidates=[]
 for i in range(4):
  if i==j:continue
  ratio=(sum(rows[i][1])/sum(rows[j][1]))
  # freeze rational from exact reference center, round nearest denominator1e9, no physical outcome.
  ratio=F(round(ratio*10**9),10**9)
  w=[ivsub(rows[i][t],mul([ratio,ratio],rows[j][t]))for t in range(2)]
  candidates.append((absmin(w[0]),i,ratio,w))
 _,i,ratio,w=max(candidates,key=lambda v:v[0]);z=rows[j]
 # If actual signed filtered entries differ from comparator by eps_w for both
 # and eps_z for both, exact determinant guard:
 # |wA|_L |zB|_L - |wB|_U |zA|_U > fee
 # choose equal eps in same row, eps_w = 1/4 main filtered A, eps_z = 1/10 main zB.
 ew=F(absmin(w[0]))/4;ez=F(absmin(z[1]))/10
 detmargin=(absmin(w[0])-ew)*(absmin(z[1])-ez)-(absmax(w[1])+ew)*(absmax(z[0])+ez)
 assert detmargin>0
 out[mass]={'lag_filter':[i+1,j+1],'rational_ratio':str(ratio),'Gaussian_filtered_A_B':[[float(x)for x in v]for v in w],'Gaussian_anchor_A_B':[[float(x)for x in v]for v in z],
 'sufficient_actual_signed_filter_error_each':float(ew),'sufficient_actual_anchor_error_each':float(ez),'strict_det_margin_if_fees_paid':float(detmargin),'exact_targets':[str(ew),str(ez)]}
print(json.dumps({'scope':'fixed source-only design; actual signed error NOT paid; raw physical power witness original detector lags only','targets':out},indent=2))
