"""Directed combination of independent certified high/low flux budgets and
signed cross intervals, with C_new candidate pending parent formal fixture.
No physical data, no Gate D."""
import json,math,hashlib
from pathlib import Path
from fractions import Fraction as F
from mpmath import iv
iv.dps=50;OUT=Path(__file__).resolve().parent;BASE=OUT.parent.parent;PEER=BASE/'fn_field_R5_primal'
def I(x):
 f=F(float(x));return iv.mpf(f.numerator)/f.denominator
def upper(x):return math.nextafter(float(x.b),math.inf)
def lower(x):return math.nextafter(float(x.a),-math.inf)
def IU(x):return I(math.nextafter(float(x),math.inf))
def IL(x):return I(math.nextafter(float(x),-math.inf))
D={2:'1.205727436382',4:'1.532160859907',6:'1.995267486160',8:'2.778613830253'}
def main():
 high=json.load(open(PEER/'A_FULL_MERGED_BOUND.json'))['rows'];low=json.load(open(OUT/'R5_A_LOW_FLUX_BINARY_NORM.json'))['rows'];l4=json.load(open(OUT/'R5_A_LOW_FLUX_BINARY_L4.json'))['rows'];bs=json.load(open(PEER/'HODGE_FOURTH_BOUND.json'))['rows'];cross=json.load(open(PEER/'HODGE_CROSS_BOUND.json'))['rows'];pathC=BASE/'R5_PASSIVE_C_GAUSSIAN_HODGE_TRIAL.json';C=json.load(open(pathC))
 out=[]
 for held in (0,1):
  L2=IU(low[held]['Gaussian_L2_upper']);L4=IU(l4[held]['Gaussian_unweighted_L4_upper'])
  bounds={p:upper(iv.sqrt(iv.mpf(v))*iv.exp((1-iv.mpf(2)/p)*iv.ln(L2)+(iv.mpf(2)/p)*iv.ln(L4)))for p,v in D.items()}
  l=min(min(bounds.values()),low[held]['true_Gibbs_L2_upper']);h=IU(high[held]['best_upper']);a=iv.sqrt(h*h+IU(l)**2);A=upper(a);print('held',held,'low',l,'total',A,flush=True)
  rec=[]
  for i,b in enumerate(bs):
   pair=b['pair'];B=IU(b['best_Hminus1_upper']);q=next(z for z in cross if z['root']==held and z['pair']==pair)['actual_Gibbs_cross_interval'];cl,cu=next(z['actual_C_interval_candidate']for z in C['rows']if z['pair']==pair)
   radius=IU(A)*B/2;low1=lower(IL(q[0])/2-radius);high1=upper(IU(q[1])/2+radius)
   lo=lower(IL(cl)+IL(low1));hi=upper(IU(cu)+IU(high1));raw=upper(IU(A)*B)
   rec.append(dict(pair=pair,B_upper=upper(B),cross_interval=q,signed_inverse_interval=[low1,high1],unsigned_inverse_abs=raw,C_new_candidate=[cl,cu],complete_K_candidate_interval=[lo,hi],candidate_sign_exclusion=bool(lo*hi>0)))
   print(rec[-1],flush=True)
  out.append(dict(held=held,low_Hminus1_flux_upper=l,low_Gaussian_L2_upper=upper(L2),low_Gaussian_L4_upper=upper(L4),source_upper_by_interpolation_p=bounds,high_Hminus1_flux_upper=upper(h),full_Y_upper=A,records=rec))
 names=[PEER/'A_FULL_MERGED_BOUND.json',OUT/'R5_A_LOW_FLUX_BINARY_NORM.json',OUT/'R5_A_LOW_FLUX_BINARY_L4.json',PEER/'HODGE_FOURTH_BOUND.json',PEER/'HODGE_CROSS_BOUND.json',pathC]
 report=dict(scope='directed combination, common δ=-div; C_new parent candidate formal input pending, no final strict certificate until C confirmed; no active KL or theta',C_scope=C['scope'],rows=out,source_sha={str(p.relative_to(BASE)):hashlib.sha256(p.read_bytes()).hexdigest()for p in names})
 (OUT/'R5_A_HODGE_SIGNED_ASSEMBLY.json').write_text(json.dumps(report,indent=2)+'\n')
if __name__=='__main__':main()
