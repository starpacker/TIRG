"""Deterministic floating lattice check of exact normal cubic formula.
No trajectories. Analytic limit in UV_FORCE_HOMOGENIZATION_AND_RG_COUNTERTERMS_ZH.md.
"""
import numpy as np, math,json
from pathlib import Path
m=6547816333015511/2251799813685248
target=(3/2500)**2*(8*math.pi**2*(math.pi**2/12+3/4))/162
def calc(R,k):
    a=np.arange(-R,R+1); W=np.stack(np.meshgrid(a,a,a,indexing='ij'),axis=-1).reshape(-1,3); W=W[(W*W).sum(1)<=R*R]
    k=np.array(k);g2=3/(2500*R);K=lambda x:9*(x*x).sum(-1)
    def b(q):
        p=k-q;return np.where(K(p)<=9*R*R,-9*(p*q).sum(-1)/(K(p)+K(q)+2*m),0.)
    tot=0.;count=0
    for q in W:
        s=k-q-W;mask=K(s)<=9*R*R;r=W[mask];s=s[mask];count+=len(s)
        coef=2*g2/3*(-9*(r*s).sum(-1)*b(q)-9*(q*s).sum(-1)*b(r)-9*(q*r).sum(-1)*b(s))
        qa=K(q)+m;ra=K(r)+m;sa=K(s)+m
        tot+=float((6*coef**2/(qa*ra*sa*(qa+ra+sa))).sum())
    return dict(R=R,k=k.tolist(),ordered=count,Hminus1_sq=tot,analytic_limit=target,ratio=tot/target)
def main():
    rows=[]
    for R in (3,4,5,8,12):
      for k in ((0,0,0),(1,0,0),(1,2,0)):
        v=calc(R,k);rows.append(v);print(v,flush=True)
      Path('GAUSSIAN_UV_FORCE_NORMAL_CUBIC.json').write_text(json.dumps(dict(scope='deterministic floating Gaussian normal cubic Hminus1 quadrature, no simulated physical paths',rows=rows),indent=2)+'\n')
if __name__=='__main__':main()
