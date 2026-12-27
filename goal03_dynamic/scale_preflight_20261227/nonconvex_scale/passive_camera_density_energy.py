"""Deterministic energy-shell lower envelope for Jensen observed passive density.
Numerical screening of conservative global amplitude bounds; no outward arithmetic yet."""
from passive_camera_density_jensen import *
from itertools import product
def screen(m=2.974,step=.025):
 J=Jensen(m);q=J.q
 # amplitude simplex, use upper p at each boundary grid cell, all times r<=1/q
 cells=[]
 for i in range(round(1/step)):
    for j in range(round(1/step)):
        lo=i*step;ll=j*step
        if lo+ll>=1:continue
        cells.append([min(1,lo+step),min(1,ll+step),max(0,1-lo-ll)])
 cells=np.array(cells)
 # conditional covariance ranges from actual t grid; conservative expand to [0,1/q] for cert screen
 vis=np.zeros(N,bool)
 for i in camera:vis[i]=vis[N-1-i]=True
 vhi=1/q;vlo=vhi*(~vis)
 # crude constant W0 lower from exact formula with covariance interval.
 Vlo,Vhi=vlo.sum(),vhi.sum();Qlo,Qhi=np.dot(q,vlo),np.dot(q,vhi);alpha=m-1
 def w0(V,Q,v):
    x=np.zeros((1,N),complex)
    return J.poly(x,v)[1][0]
 # use rigorous independent extremes: -.5 lapH, +.5 qC, -.25 c2const
 # coefficient alpha' =alpha-V/2 positive at these m, otherwise take both.
 apr=[alpha-Vhi/2,alpha-Vlo/2];amin=min(apr);amax=max(apr)
 # mean zero qC=alpha' Vq
 qClo=min(a*b for a in apr for b in [Qlo,Qhi])
 c2const=max(a*a for a in apr)*Vhi+J.poly(np.zeros((1,N),complex),vhi)[2][0]-(alpha-Vhi/2)**2*Vhi
 W0=-alpha*N/2+N*Vlo/4+.5*qClo-.25*c2const
 H0=min(alpha*V/2-V*V/8 for V in [Vlo,Vhi])
 # EW mean part lower derived exactly using W_d<=Vhi and H2_s<=Vhi²
 s_coeff=N/4-Qhi/4-max(a*a for a in apr)/4+min(a*V for a in apr for V in [Vlo,Vhi])/4-Vhi**2/8
 q_coeff=amin/2
 quart_coeff=-(1/12+5*Vhi/48)
 # amplitude all nonnegative for worst polynomial absolute Fourier sums
 cmodes=[tuple(keys[i])for i in camera];Mkeys=cmodes+[tuple(-np.array(k))for k in cmodes]
 def poly_norm(a,degree):
    # each row 3 complex magnitudes, all coefficient absolute
    p={k:a[:,i%3]for i,k in enumerate(Mkeys)}
    base=p
    for _ in range(degree-1):
        z={}
        for k,v in p.items():
            for j,w in base.items():
                s=tuple(x+y for x,y in zip(k,j));z[s]=z.get(s,0.)+v*w
        p=z
    return sum(v*v for v in p.values()),sum(9*sum(i*i for i in k)*v*v for k,v in p.items())
 rows=[]
 for E in [15,20,30,40,50,60]:
    a=np.sqrt(E*cells/q[camera]);s=2*np.sum(a*a,axis=1);qM=2*np.sum(a*a*q[camera],axis=1);A4,D4=poly_norm(a,2);A6,D6=poly_norm(a,3)
    H=H0+min(amin/2,0)*s-A4/24 # coefficient H mean alpha/2−V/4=alpha'/2; drop positive
    W0m=W0+min(s_coeff,0)*s+min(q_coeff,0)*qM+quart_coeff*A4-D4/16-A6/144
    low=H+T*W0m-J.Zlog_upper
    rows.append(dict(E=E,min_log=float(low.min()),min_ratio=float(np.exp(low.min())),max_A4=float(A4.max()),max_A6=float(A6.max()),max_grad4=float((D4/4).max())))
 out=dict(scope='conservative central-energy envelope, exact algebra with floating coefficient/grid arithmetic; no outward certificate',mass=m,cell_step=step,Vlo=Vlo,Vhi=Vhi,W0_lower=W0,H0_lower=H0,s_coeff=s_coeff,q_coeff=q_coeff,rows=rows)
 (Path(__file__).with_suffix('.json')).write_text(json.dumps(out,indent=2)+'\n');print(out)
if __name__=='__main__':screen()
