"""Strict degree13 local path-chaos transfer for the actual passive active-score remainder."""
from passive_chaos_transfer_screen import *
from certify_passive_chaos_transfer import cert
from fractions import Fraction as F
from pathlib import Path
def run():
 p=Path(__file__).resolve().parent
 old=json.loads((p/'certify_passive_local_transfer_grid.json').read_text())
 rows=[]
 for r in old['rows']:
    if r['degree']!=9:continue
    T=float(F(r['T']));m=float(F(r['m']));h=float(F(r['sH']));w=float(F(r['sW']))
    H,A=hsA(m,h,w,T);rho=1/(1-A);D=rho*H
    for d in [11,13]:
       no=np.linalg.svd(chmat(d,rho,D),compute_uv=False)[0];z=cert(m,T,d,h,w,no);rows.append(z);print(T,d,z['L2_transfer_upper_display'],flush=True)
 (p/'certify_passive_score_product_transfer.json').write_text(json.dumps(dict(scope='strict degree11/13 path polynomial norm transfer, not active score product norm',rows=rows),indent=2)+'\n')
if __name__=='__main__':run()
