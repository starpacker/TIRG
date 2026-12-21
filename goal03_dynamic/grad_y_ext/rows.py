"""Cross-mode Hessian row with the dissipative diagonal removed."""
from sharp import *

def offdiag(tag):
    j=reps[tag]
    outputs={add(j,neg(l)):F(36,100)*sum(u*(u-v) for u,v in zip(j,l))-b for l in N if l!=j}
    assert len(outputs)==121 and o not in outputs
    vals=gaussian(outputs)
    slope=max(abs(v)*up(F(1,K(k))) for k,v in outputs.items() if k in S)
    result={}
    for p in (6,8,10,12):
        z=[vals[p],slope*sqrtT[p],cov(p,lambda r:W[r],normal),cov(p,lambda r:S0[r],volume),mixed_du(0,p),cov(p,lambda r:W[r],mul),F(11,2)*W[2*p]**2]
        result[p]=dict(terms=list(map(show,z)),norm=show(sum(z)))
    return result

def run():return {k:offdiag(k) for k in ks}
if __name__=='__main__':print(json.dumps(run(),indent=1))
