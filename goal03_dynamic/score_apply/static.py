"""Keep the score-force cross term using the physical integration-by-parts identity."""
import sys
from pathlib import Path
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'collapse'))
import moments as mm
from estimate import *
from math import comb
from static_mom import delta
s=load('u_project/checked')['order']
for r,p in s.items():
    mm.norms[int(r)]=min(mm.norms[int(r)],F(p['s_root'])**int(r))
assert not mm.angle.cache_info().currsize and not mm.item.cache_info().currsize

@cache
def absolute(a,b):
    # mu |Y|^a ||phi||^b
    return sum(
              comb(a,i)*comb(b,j)*base(a-i,b-j,i,j)
              for i in range(a+1) for j in range(b+1))

@cache
def base(g,v,a,b):
    vals=[]
    for r in range(2,15,2):
        if a+b>r or (a+b==r and g+v):continue
        inv=1-F(a+b,r)
        ga=sm.norm(0,g,inv)
        vol=sm.norm(1,v,inv)
        if ga is None or vol is None:continue
        vals.append(ga*vol*mm.angle(a,b,(0,0,0),r))
    return min(vals)

def radial(j):
    # mu U^j ||X||²
    b=F('.824')
    return sum(comb(j,l)*delta**(j-l)*
         (absolute(2*l,2*j-2*l+2)+absolute(2*l+2,2*j-2*l)+
          2*b*absolute(2*l+1,2*j-2*l)+b*b*absolute(2*l,2*j-2*l)) for l in range(j+1))

def run():
    score=load('score_pde/checked')
    D=inputs()
    M=mm.run()
    for idx,k in enumerate(mm.K):
        M[k]['2']=[mm.weighted(idx,2,j) for j in range(5)]
    R=[radial(j) for j in range(5)]
    terms={}
    for a,k in labels.items():
        values=number(M[k]['2'])
        costs={}
        for j in range(1,5):
            q=F('2.974')+k
            row=score[str(k)][str(j)]
            drift=F(4,3)*(q*q*values[j]+(2*j*delta)**2*
                           (values[j-2] if j>=2 else F(1)/(2*delta)))
            direct=4*F(row['velocity2'])+2*R[j]+drift
            before=F(row['Dminus2'])
            assert before<=F(out(D[a][j]))
            D[a][j]=min(before,direct)
            costs[j]=dict(raw=out(direct),before=out(before),cross=out(drift))
        terms[a]=costs
    return dict(Dminus2={k:list(map(out,v)) for k,v in D.items()},radial=list(map(out,R)),details=terms,moments=M)
if __name__=='__main__':
    import json
    print(json.dumps(run(),indent=2))
