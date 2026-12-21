"""M inverse and all directional mixed products, with errors in the inverse metric."""
import sys
from pathlib import Path
localdir=Path(__file__).resolve().parent
sys.path.insert(0,str(localdir.parent/'density_spectrum'))
from weight import *
def solveall(space,proposal=False):
    src=s.read('density_union/join')
    if proposal:return s.propose(space,[src['dot']])[0]
    cols=s.read('density_spectrum/columns')
    gram=s.read('density_spectrum/answer')
    rhs=s.read('density_adjoint4/fixed')
    tested=[s.read('density_adjoint4/answer'),s.read('density_union/answer'),*gram]
    M=s.exact_mv(space,tested)
    labels=['R','A','9','10']
    vec=[[z*10**10 for z in rhs['rhs']],src['dot'],*cols['vectors']]
    errs=[[z*10**10 for z in rhs['radii']]]+[[0]*s.ncol]*3
    X=s.X
    floor=F(1,4096)-F(s.exact['row_max'],s.exact['denominator'])
    assert floor>F(1,8192)
    tab={}
    for i,(x,y,z,u) in enumerate(zip(tested,M,vec,errs,strict=True)):
        for a in x:assert type(a)==int and abs(a)<9*X
        q=F(sum(a*b for a,b in zip(x,y)),X**2*Q)
        rem=root(F(sum((abs(a*X-b*P)+c*X)**2 for a,b,c in zip(z,y,u)),(P*Q*X)**2))
        tab[labels[i]]=dict(quad=fmt(q),residual=fmt(rem))
    patch={}
    for i in range(4):
        for j in range(i,4):
            v=sum(a*b for a,b in zip(tested[i],M[j]))
            assert v==sum(a*b for a,b in zip(tested[j],M[i]))
            patch[labels[i]+labels[j]]=v
    return dict(table=tab,scale=Q*X**2,patch=patch)
if __name__=='__main__':print(json.dumps(solveall(Path(sys.argv[1]),'--solve'in sys.argv),separators=(',',':')))
