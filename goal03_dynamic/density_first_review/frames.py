"""Independent frame-cell enumeration and scalar temporal transfer checks."""
import sys,os,json
from pathlib import Path
from collections import Counter
from itertools import combinations,product
import numpy as np
root=Path(__file__).resolve().parent
sys.path[:0]=[str(root.parents[1]),str(root.parent/'density_lag_sum')]
from goal03_sigma.propagation import weights,legs
import rest as cut
import joint as tap
from rest import f
def read(name):return json.loads((root.parent/(name+'.json')).read_bytes())
def schedule():
    tags={n:set()for n in (1,2,3)}
    block=Counter();hours=Counter()
    tmax1=0;first=Counter();marks=set()
    for T in weights():
        first[''.join(sorted(j for j,t in zip('acdd',T)if t==0))]+=1
        for x in range(max(T)):
            E=tuple(sorted((j,t)for j,t in zip(legs,T)if t<=x))
            for i,(b,r) in enumerate(E):
                marks.add((x,E,i))
                for y in range(r,x+1):
                    for t in range(y,x+1):
                        A=tuple((j,d)for j,d in E if d<=t)
                        axis=''.join(f.abc[j] for j,u in A)
                        block[axis+':'+''.join(f.abc[j]for j,u in E)]+=1
                        label=tuple((j,max(0,u-y))for k,(j,u)in enumerate(E)if u<=t and k!=i)
                        m=len(A)
                        hours[m]+=1
                        if m==1:
                            tmax1=max(tmax1,t-y)
                            tags[m].add(f.abc[b])
                        else:
                            # If all at y then lag=t_actual-y_actual crosses two cells.
                            for k in ([t-y-1,t-y] if y<t and not any(d for j,d in label)else [t-y]):
                                tags[m].add(f.shape_name(b,label,k))
    assert tmax1==2
    for m,src in enumerate(('density_lag_onepair/checked','density_lag_two_end/higher','density_move_p/move'),1):
        official={t.replace('-','/')for t in read(src)['rows']}
        assert tags[m]==official,(m,tags[m]-official,official-tags[m])
    assert len(weights())==60
    return dict(frames=len(weights()),first=dict(sorted(first.items())),maximum_solo_cell=tmax1,
                distinct_tags=[len(tags[m])for m in tags],cell_count=[hours[m]for m in tags],
                cells=dict(sorted(block.items()))),marks
def rhs(p,E,j,mask,l0,N):
    # For fixed terminal rate at x use exact OU + integral of active frequency times OU.
    R=E[:j]+E[j+1:]
    i,r=E[j];h=f.h
    signs=[1 if mask>>a&1 else -1 for a in range(len(R))]
    lam=l0+sum(t*f.q(b)for t,(b,d)in zip(signs,R))
    assert lam>0
    pol=lambda u:1.+.25*u-.15*u**3
    U=pol(N.u)
    value=N.w@(tap.moment(p,E,j,mask,np.array([lam]),p+N.u)[0]*U)
    # A1, incl all single-early cuts.
    if R:
        lag=(np.arange(4)[:,None]+N.u).reshape(-1)
        K=tap.common(p,E,j,mask,np.array([lam]),p+N.u,lag)[0]
        value+=lam*(np.tile(N.w,4)@K@(N.w*U))
    else:
        for k in range(p-r+1):
            for a,v in enumerate(N.u):
                x=v+(1-v)*N.u if k==p-r else N.u
                w=N.w*(1-v)if k==p-r else N.w
                K=tap.common(p,E,j,mask,np.array([lam]),p+x,np.array([k+v]))[0,0]
                value+=lam*N.w[a]*(K@(w*pol(x)))
    for A,V,k,y in cut.each(E,p):
        if E[j] not in A or (y is not None and r>y):continue
        # A threshold separates even duplicate reads uniquely by their absolute time.
        bits=[b for b,t in enumerate(R) if t in V]
        assert tuple(R[b]for b in bits)==V
        m=sum(1<<q for q,b in enumerate(bits)if signs[b]>0)
        rate=l0+sum(signs[b]*f.q(R[b][0])for b in bits)
        W=cut.weight(N,[rate],m,p,A,V,k,y)[0]
        value+=rate*(N.w@W@U)
    return value
def independent(p,E,j,N):
    # Direct integral of the first mark density, retaining all read times.
    r=E[j][1];h=f.h
    ans=0.
    for x,w in zip(N.u,N.w):
        for d in range(r,p+1):
            width=x if p==d else 1.
            y=d+width*N.u
            weight=sum(f.q(i)*np.maximum(y-t,0.)for i,t in E)
            ans+=w*(1.+.25*x-.15*x**3)*h*width*(N.w@np.exp(-h*weight))
    return ans
def check():
    info,marks=schedule()
    N=f.Nodes(10);Q=f.Nodes(23);err=[];abs0=[]
    for p,E,j in sorted(marks):
        ref=independent(p,E,j,Q)
        for mask in range(1<<(len(E)-1)):
            for lam in (106.,297.4,539.5):
                x=rhs(p,E,j,mask,lam,N)
                err.append(abs(x/ref-1))
                abs0.append(abs(x-ref))
    assert max(err)<1.e-10,max(err)
    info.update(distinct_marks=len(marks),tests=len(err),relative=max(err),absolute=max(abs0))
    return info
if __name__=='__main__':print(json.dumps(check(),indent=1))
