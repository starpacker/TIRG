"""Refine only three candidates with signed inequality violations at real states."""
import os
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
from verify import *
from goal03_dynamic.tail_cv.verify import split
import numpy as np
from scipy.optimize import linprog

def separate(T,d=0):
    if all(min(row)>=0 for row in T):return []
    corners=[(s,t) for i,s in [(0,0.),(-1,1e5)] for j,t in [(0,0.),(-1,1e5)] if T[i][j]<0]
    if corners:return corners
    assert d<52
    return [(a/(2+a) if i==0 else 1+2*a,b) for i,row in enumerate(split(T))
            for b,a in separate(list(zip(*row)),d+1)]

def solve(K,p):
    Q=F('2.974')+K
    n=mm.h.sized[K]
    var=[(name,i,j) for name in ['mass','slot'] for i in range(p+1) for j in range(p+1-i)]
    var+=[('aux',m,d,s) for m in sorted(set((1,p-1,p,p+1))) for d in ['.10','.115','.13','.15','.17','.195']
          for s in ['0','-.45']]
    var+=[('f','.115')]
    cost=np.array([float(budget(0 if name=='mass' else K,*arg)) if name in ('mass','slot') else 0. for name,*arg in var])
    cap=3
    tab={}
    for k in [9,81]:
        for b in [0,1]:
            r=F(b,n)*v
            scalar=2*U**p*(z*z+v-F('3.948'))
            R=F(4,3)*(Q*U-2*p*delta)**2*U**(p-2)
            P0=scalar+r*R
            C=[]
            for name,*arg in var:
                if name=='aux':
                    m,d,s=arg
                    P1=h(m,F(d),F(s),k)
                elif name=='f':
                    P1=2*U**p+r*((cap-2*Q)*U**p/3+h(p,delta,0,k)+F(16,3)*p*delta*U**(p-1))
                else:
                    i,j=arg
                    P1=-(r if name=='slot' else 1)*y**(2*i)*(delta*v)**j
                C.append(P1)
            tab[k,b]=[P0,*C]
    def evals(k,b,Y,V):
        w=Y*Y+.115*V
        vals=np.array([sum((float(x)*Y**i*V**j for (i,j),x in a.items()),0*Y) for a in tab[k,b]]).T
        return vals/((1+w)**(p+1)*(1+b*V/n))[:,None]
    rho=np.r_[np.arange(0,7,.45),9.,12.,20.,80.,1e3]
    r,t=(x.ravel() for x in np.meshgrid(rho,np.linspace(0,np.pi,16)))
    M=np.vstack([evals(k,b,r*np.cos(t),r**2*np.sin(t)**2/.115) for k,b in tab])
    for it in range(40):
        mat=M[:,1:];rhs=-M[:,0]
        norm=np.maximum(abs(mat).max(axis=0),1e-6)
        sol=linprog(cost/norm,A_ub=mat/norm,b_ub=rhs-.005,
                    bounds=[(0,None)]*(len(cost)-1)+[(0,norm[-1]*cap)],
                    options={'primal_feasibility_tolerance':1e-9})
        assert sol.success
        coef=[F(round(v*1e12),10**12) for v in sol.x/norm]
        data=[list(key)+[str(w)] for key,w in zip(var,coef) if w]
        extras=[]
        for (k,b),(P0,*terms) in tab.items():
            G=-P0-sum(x*t for x,t in zip(coef,terms) if x)
            points=set()
            for sgn in (-1,1):
                for ax in (0,1):
                    for a,u in separate(convert(G,sgn,ax)):
                        g=3*a
                        t=u/(1+u)
                        points.add((sgn*g*(t if ax==0 else 1),g*g*(1 if ax==0 else t)/.115))
            if points:
                Y,V=map(np.array,zip(*sorted(points)))
                r=evals(k,b,Y,V)
                violation=r[:,0]+r[:,1:]@(sol.x/norm)
                extras.append(r[np.argsort(violation)[-8:]])
        if not extras:
            check=build(K,p,data)
            print(K,p,it,check,flush=True)
            return data
        print(K,p,it,len(M),sol.fun,flush=True)
        M=np.vstack([M]+extras)
    raise ArithmeticError('no certificate')

if __name__=='__main__':
    vals={}
    for K,p in [(9,4),(9,3),(18,4)]:
        vals[f'{K}_{p}']=solve(K,p)
    print(json.dumps(vals,indent=1))
