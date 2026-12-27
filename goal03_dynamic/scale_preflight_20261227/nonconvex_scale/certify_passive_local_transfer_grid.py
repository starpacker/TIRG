"""Strict path polynomial transfer at eight local upper time endpoints."""
from passive_chaos_transfer_screen import *
from certify_passive_chaos_transfer import cert
from pathlib import Path
def run36():
    rows=[]
    for T in [.002,.004,.006,.008,.010,.012,.014,.016]:
       for d in [8,9]:
          m=1.5
          def f(z,detail=False):
              H,A=hsA(m,*z,T)
              if A>=.999:return 1e5
              rho=1/(1-A);D=rho*H;lf=eval_bound(m,1,*z,T);no=np.linalg.svd(chmat(d,rho,D),compute_uv=False)[0];score=np.exp(lf/2)*no
              return (score,no)if detail else np.log(score)
          opt=differential_evolution(f,[(0,14),(0,22)],seed=270670,popsize=6,maxiter=45,tol=1e-7);h,w=np.round(opt.x,3);s,no=f([h,w],True);row=cert(m,T,d,h,w,no);rows.append(row);print(T,d,row['L2_transfer_upper_display'],flush=True)
    Path(__file__).with_suffix('.json').write_text(json.dumps(dict(scope='strict local endpoint path degree8/9 polynomial moment transfer grid',rows=rows),indent=2)+'\n')
if __name__=='__main__':run36()
