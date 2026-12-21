"""Exchange method for the signed polynomial inequalities. No proposal trusted."""
from source import *
import numpy as np
from scipy.optimize import linprog
def separate(T,d=0):
    if all(min(row)>=0 for row in T):return []
    corners=[(s,t) for i,s in [(0,0.),(-1,1e4)] for j,t in [(0,0.),(-1,1e4)] if T[i][j]<0]
    if corners:return corners
    assert d<52
    return [(a/(2+a) if i==0 else 1+2*a,b) for i,row in enumerate(split(T))
            for b,a in separate(list(zip(*row)),d+1)]
def solve(K,p):
    opt=[('all',),('mode',)]
    for j in range(max(1,p-1),5):
        opt+=[('power',j,d,s,e0,en)
              for d in ('.095','.105','.115','.125','.14','.16','.19')
              for s in ('0','-.4','-.8')
              for e0 in ('.25','1','3','6')
              for en in ('.08','.2','.4')]
    values=[item(K,x) for x in opt]
    paid=np.array([float(c) for c,vs in values])
    rhs=[P(0),P(0),U**p,U**p]
    tab=[[a]+[-q[1][i] for q in values] for i,a in enumerate(rhs)]
    powers=sorted(set().union(*(set(r) for t in tab for r in t)))
    mats=[np.array([[float(t.get(k,0)) for t in row] for k in powers]) for row in tab]
    def evals(l,Y,V):
        vec=np.array([Y**i*V**j for i,j in powers]).T
        return vec@mats[l]/((1+Y*Y+.115*V)**max(p+1,5))[:,None]
    rho=np.r_[np.arange(0,7,.35),9.,12.,20.,80.,1e3]
    r,t=(x.ravel() for x in np.meshgrid(rho,np.linspace(0,np.pi,18)))
    M=np.vstack([evals(i,r*np.cos(t),r*r*np.sin(t)**2/.115) for i in range(4)])
    for it in range(80):
        A=M[:,1:]
        norm=np.maximum(abs(A).max(axis=0),paid/1e5)
        z=linprog(paid/norm,A_ub=A/norm,b_ub=-M[:,0]-1e-6,options={'primal_feasibility_tolerance':1e-9})
        assert z.success,z.message
        x=[F(round(max(0,r)*1e14),10**14) for r in z.x/norm]
        extras=[]
        for i,(R,*B) in enumerate(tab):
            G=-R-sum(w*b for w,b in zip(x,B) if w)
            points=set()
            for sgn in (-1,1):
                for ax in (0,1):
                    for a,u in separate(convert(G,sgn,ax)):
                        b=3*a
                        t=u/(1+u)
                        points.add((sgn*b*(t if ax==0 else 1),b*b*(1 if ax==0 else t)/.115))
            if points:
                Y,V=map(np.array,zip(*sorted(points)))
                W=evals(i,Y,V)
                vv=W[:,0]+W[:,1:]@(z.x/norm)
                extras.append(W[np.argsort(vv)[-12:]])
        if not extras:
            data=[[*k,str(w)] for w,k in zip(x,opt) if w]
            verify(K,p,data)
            print(K,p,it,z.fun/mm.h.sized[K],file=sys.stderr,flush=True)
            return data
        M=np.vstack([M]+extras)
    raise ValueError(K,p)
if __name__=='__main__':
    print(json.dumps({f'{K}_{p}':solve(K,p) for K in mm.K for p in (4,3,2,1)},indent=1))
