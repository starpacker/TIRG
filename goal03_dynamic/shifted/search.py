"""Moment/SOS dual for the centred score. Cone search at specific Y,V points only."""
import numpy as np
from scipy.optimize import linprog
import sys,json
from cert import get,check,F as Exact
from goal03_dynamic.tail_cv.verify import split
def separate(M,d=0):
    if all(min(row)>=0 for row in M):return []
    corners=[(x,y) for i,x in [(0,0.),(-1,1e6)] for j,y in [(0,0.),(-1,1e6)] if M[i][j]<0]
    if corners:return corners
    assert d<52
    return [(a/(2+a) if i==0 else 1+2*a,b) for i,row in enumerate(split(M))
            for b,a in separate(list(zip(*row)),d+1)]
def solve(K,p):
    from math import comb
    q=K+2.974
    M=np.array(get('jac_cost/checked')['upper'][str(K)][:p+1],float)
    D=np.array(get('strong_angular/force')[str(K)]['rms'][:p+1],float)**2
    E=[get('six_defect/weighted')['mode'][str(K)][0]['upper']]+[
        get('strong_angular/source')[f'{K}_{j}']['velocity_new'] for j in range(1,p+1)]
    s='adc'[(9,18,45).index(K)]
    F=np.array(get('strong_score/units')['Dminus2'][s][:p],float)
    W=np.array(get("shifted_audit/row")[str(K)]["zero"][:p+1],float)
    split_zero='--unsplit' not in sys.argv
    paid=np.r_[M/q,D,M,E,F,W if split_zero else []].astype(float)
    n=p+1;nv=len(paid)
    # z=2qw, variables for D^2, M^2, v^2, old Dminus^2 all paid directly.
    # Z=(I - L/2q)z-U^p+C/4+H, P=z-χ+C/2+H, A=Dcost-χ+C+H.
    # Z >= P^2/A + G^2/B. G=|∇z|/q.
    zero=np.zeros((n,n))
    I=np.eye(n)
    def coeff(Y,V,k):
        d=.115
        u=Y**2+d*V
        z=Y+.824
        L=1+122*d-Y*z-Y*z**3/6+(-d-z*(Y+d*z)/2)*V+(-d+.02*Y)*k*V-d*V*V/6
        L+=V*(Y+3*d*z-.06*d*k)**2/(24*d)
        hh=Y*Y+d*d*V
        B=np.array([u**j for j in range(n)]).T
        X=np.array([j*u**max(0,j-1) for j in range(n)]).T
        H=np.array([j*(j-1)*u**max(0,j-2) for j in range(n)]).T
        T=B-(L[:,None]*X+2*hh[:,None]*H)/q
        G=X*(2*(d*np.sqrt(V) if split_zero else np.sqrt(hh))/q)[:,None]
        Z=X*(2*abs(Y)/q)[:,None] if split_zero else 0*X
        return B,T,G,Z,(1+u)**(p+1)
    a=np.r_[np.linspace(0,6.,54),7.,9.,12.,20.,45.,1000.]
    u,k,t=(i.ravel() for i in np.meshgrid(a,[9,81],np.linspace(-1,1,39)))
    B,T,G,Z,d=coeff(u*t,u**2*(1-t*t)/.115,k)
    def plane(j,s,t,c):
        b=B[j]
        r=b[:,-1]
        v=s[:,None]
        z=t[:,None]
        l=c[:,None]
        return np.c_[2*v*b+2*z*G[j]+2*l*Z[j]-T[j],-v*v*b,-(z*z+l*l)*b,-(v-.5)**2*b,
                    -(1-v)**2*b[:,:-1],(-l*l*b if split_zero else b[:,:0]),-(1-s)**2*r]/d[j,None]
    use=np.arange(len(u))[::17]
    cuts=np.vstack([plane(use,np.full(len(use),s),np.full(len(use),t),np.full(len(use),t if split_zero else 0)) for s,t in [(0,0),(-1,0),(.5,0),(1,0),(0,1),(0,2)]])
    cuts=np.vstack([cuts,np.r_[np.zeros(2*n-1),-1,np.zeros(2*n-1),-1,np.zeros((2 if split_zero else 1)*n-1),-1]])
    for it in range(125):
        sc=np.maximum(np.max(abs(cuts[:,:-1]),0),paid/1e5)
        lp=linprog(paid/sc,A_ub=cuts[:,:-1]/sc,b_ub=cuts[:,-1]-2e-6,options={'primal_feasibility_tolerance':1e-9})
        if not lp.success:raise RuntimeError(lp.message)
        x=lp.x/sc
        dz,da,db,dc,dh,dw=np.split(x,[n,2*n,3*n,4*n,5*n-1])
        A=B@(da+dc)+B[:,:-1]@dh-B[:,-1]
        P=B@(dz+dc/2)+B[:,:-1]@dh-B[:,-1]
        B2=B@db
        s=np.clip(P/np.maximum(A,1e-19),-1e3,1e3)
        t=np.clip((G@dz)/np.maximum(B2,1e-19),-1e3,1e3)
        c=np.clip((Z@dz)/np.maximum(B@(db+dw),1e-19),-1e3,1e3) if split_zero else 0*t
        mat=plane(np.arange(len(d)),s,t,c)
        gap=mat[:,:-1]@x-mat[:,-1]
        if gap.max()<0:
            vec=[int(round(t*10**12)) for t in x]
            pts=set()
            def add(k,M):
                for r,h in separate(M):pts.add((3*r,k,(h-1)/(h+1)))
            check(K,p,vec,Exact(0),add)
            if not pts:break
            r,k1,y=map(np.array,zip(*sorted(pts)))
            b1,t1,g1,z1,d1=coeff(r*y,r**2*(1-y*y)/.115,k1)
            B=np.vstack([B,b1]);T=np.vstack([T,t1]);G=np.vstack([G,g1]);d=np.r_[d,d1];Z=np.vstack([Z,z1])
            continue
        idx=gap[:len(u)].reshape(-1,len(a),39).max(axis=2).argmax(axis=0)*len(a)*39+np.arange(len(a))*39
        idx+=gap[:len(u)].reshape(-1,39)[idx//39].argmax(axis=1)
        idx=np.r_[idx,np.arange(len(u),len(d))]
        cuts=np.vstack([cuts,mat[idx[gap[idx]>0]]])
    print(K,p,'old',get('strong_score/units')['Dminus2']['adc'[(9,18,45).index(K)]][p],paid@x,gap.max(),it,file=sys.stderr,flush=True)
    return [int(round(t*10**12)) for t in x]
if __name__=='__main__':
    print(json.dumps({f'{k}_{p}':solve(k,p) for k in (9,18,45) for p in (4,3,2,1)},indent=1))
