"""Find candidate Fisher costs; all candidates require separate integer certification."""
import os
for k in ('OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS'):os.environ[k]='1'
from model import *
import numpy as np
from scipy.optimize import linprog

def neg(T,d=0):
    if all(min(row)>=0 for row in T):return []
    if min(T[0][0],T[-1][0],T[0][-1],T[-1][-1])<0:
        return [(s,t) for i,s in [(0,0.),(-1,1e4)] for j,t in [(0,0.),(-1,1e4)] if T[i][j]<0]
    assert d<52
    return [(a/(2+a) if i==0 else 1+2*a,b) for i,row in enumerate(split(T))
            for b,a in neg(list(zip(*row)),d+1)]

def solve(K,p,eps):
    q=K+3
    var=[(name,i,j) for name in ['mass','slot'] for i in range(p+1) for j in range(p+1-i)]
    var+=[('aux',m,d,s) for m in [p,p+1] for d in ['.10','.115','.13','.15','.17','.195']
          for s in ['0','-.45']]
    var+=[('fish',m,d,'0',l) for m in range(p) for d in ['.105','.13','.15','.18'] for l in [q,2*q,4*q]]
    var+=[('fish',p,d,'0',l) for d in ['.115','.14'] for l in [q,2*q]]
    var+=[('mass',i,p+2-i) for i in range(p+3)]
    var+=[('mass',i,p+1-i) for i in range(p+2)]
    tab={}
    cs=[]
    for row in [('source',),*var]:
        c,items=expand(K,p,eps,[list(row)+[1]])
        cs.append(float(c))
        for key,G in items.items():
            tab.setdefault(key,[]).append(G)
    C=np.array(cs[1:])
    coeff={}
    for key,s in tab.items():
        labs=sorted(set(m for G in s for m in G))
        wt=np.array([[float(G.get(m,0)) for G in s] for m in labs])
        coeff[key]=labs,wt
    def evals(key,Y,V):
        w=Y*Y+.115*V
        labs,T=coeff[key]
        vals=np.vstack([Y**i*V**j for i,j in labs]).T@T
        return vals/(1+w[:,None])**(p+(2 if key[1] else 0))
    rho=np.r_[np.arange(0,7,.6),9.,16.,50.,1e3]
    r,t=(x.ravel() for x in np.meshgrid(rho,np.linspace(0,np.pi,11)))
    M=np.vstack([evals(key,r*np.cos(t),r**2*np.sin(t)**2/.115) for key in tab])
    for it in range(64):
        mat=M[:,1:];rhs=-M[:,0]
        norm=np.maximum(abs(mat).max(axis=0),1e-6)
        sol=linprog(C/norm,A_ub=mat/norm,b_ub=rhs-(.002 if p==3 else .02),
                    options={'primal_feasibility_tolerance':1e-9})
        if not sol.success:print(sol.message);break
        coef=[F(round(v*1e11),10**11) for v in sol.x/norm]
        data=[list(key)+[str(w)] for key,w in zip(var,coef) if w]
        extras=[]
        for key,(P0,*terms) in tab.items():
            G=-P0-sum(x*t for x,t in zip(coef,terms) if x)
            points=set()
            for sgn in (-1,1):
                for ax in (0,1):
                    for a,u in neg(convert(G,sgn,ax)):
                        g=3*a
                        t=u/(1+u)
                        points.add((sgn*g*(t if ax==0 else 1),g*g*(1 if ax==0 else t)/.115))
            if points:
                Y,V=map(np.array,zip(*sorted(points)))
                r=evals(key,Y,V)
                violation=r[:,0]+r[:,1:]@(sol.x/norm)
                extras.append(r[np.argsort(violation)[-12:]])
        if not extras:
            check=verify(K,p,eps,data)
            print(K,p,it,check,flush=True)
            return data
        if it%5==0:print(K,p,it,len(M),sol.fun+cs[0],flush=True)
        M=np.vstack([M]+extras)
    return None

if __name__=='__main__':
    for K,p in [(9,3),(9,4)]:
        data=solve(K,p,F(1,10))
        if data:print(json.dumps(data,indent=1))
