"""Exact rational coordinatewise observed energy-box denominator bounds for camera A.
Independent per-mode Gamma(5) masses permit angular/radial exact polynomial integration."""
from certify_passive_camera_energy import *
from itertools import product
def run():
    Vlo=sum(v for k,v in vhi.items()if k not in vs);Vhi=sum(vhi.values());Qlo=F(N-6);Qhi=F(N)
    amin=alpha-Vhi/2;amax=alpha-Vlo/2;pair=defaultdict(F)
    for i,v in vhi.items():
        for j,w in vhi.items():pair[plus(i,j)]+=v*w
    rank3=sum(vhi[i]*pair.get(minus(k,i),F(0))for k in keys for i in keys)/6
    W0=-alpha*N/2+N*Vlo/4+min(a*b for a in [amin,amax]for b in [Qlo,Qhi])/2-(max(amin**2,amax**2)*Vhi+rank3)/4
    H0=min(alpha*V/2-V*V/8 for V in [Vlo,Vhi])
    scoeff=N/F(4)-Qhi/4-max(amin**2,amax**2)/4+min(a*V for a in [amin,amax]for V in [Vlo,Vhi])/4-Vhi**2/8
    qcoeff=amin/2;quart=-(F(1,12)+5*Vhi/48)
    s0=F(371,100);ch=alpha/2-s0/12;cH=s0*s0/24;Zhi=ex(cH)[1]
    for k in keys:Zhi*=sqrtup(1/(1-2*ch/q[k]),10**18)
    edges=[0,3,6,9,12,16,20,25,30];rows=[];minlower=F(1);unweighted=0.
    for idx in product(range(1,len(edges)),repeat=3):
        E=[edges[i]for i in idx];a=[sqrtup(F(e)/q[k])for e,k in zip(E,vis)];s=2*sum(x*x for x in a);qs=2*sum(x*x*q[k]for x,k in zip(a,vis));A4,D4=normpoly(a,2);A6,_=normpoly(a,3)
        H=H0+min(amin/2,0)*s-A4/24;W=W0+min(scoeff,0)*s+min(qcoeff,0)*qs+quart*A4-D4/16-A6/144
        low=floor_grid(H+T*W);ratio=ex(low)[0]/Zhi
        # rational denominator floor with 30 places to ensure positive value on every box
        ratio=floor_grid(ratio,10**30);assert ratio>0
        rows.append(dict(idx=idx,upper=E,ratio_lower=str(ratio)))
    result=dict(scope='uniform actual passive observed density lower over independent mode energy boxes, rational arithmetic; actual camera score and tail not certified',bins=edges,n_boxes=len(rows),rows=rows)
    Path(__file__).with_suffix('.json').write_text(json.dumps(result,separators=(',',':'))+'\n');print(len(rows),min(float(F(x['ratio_lower']))for x in rows))
if __name__=='__main__':run()
