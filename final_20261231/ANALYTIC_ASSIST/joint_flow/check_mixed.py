"""Exact verification of the mixed gradient certificate. No dynamics or sampling."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'joint_ward'))
from check_residual import F, A2, AHI, ALO, P1, bounds, check, riccati

# beta, distortion cap, mixing fraction, shift, offset, Young, Fisher, potential / 1e4, energy / 1e4
ROWS = [
 ('.234','3','.6320508','.0700546','.3869879','.6376671','.317685',(9114,-15290,-3545,2198),-10855),
 ('.15625','5.5','.636502','.0360577','.3513503','.5031379','.3259141',(1529,-12633,-2655,2215),-5710),
]

def verify(row):
    t,r,la,th,f,L,xi=map(F,row[:7])
    p1,p2,p3,p4=(F(p,10000) for p in row[7])
    energy=F(row[8],10000)
    B,H,g,gu,j2,j4=bounds(t,t)
    s=F(1,4)
    C=(1-s)/6
    p=(1-s)*(9-6*A2*(1-s)/s+t*s)
    check(0<p<=9-6*A2/s+t*s and 0<la<1 and 0<th<F(1,2),'metric')
    check(p3<0 and f>0 and L>0 and xi>0 and H[3]<1,'dual signs')
    v=1-la
    check(v*f<1,'constant')
    a0=th**2/(1-2*th)
    k0=(1-2*th)*(1-s*th)**2/(1-th)**2
    k1=(1-2*th)*(1-s)**2/(1-th)**2
    m0=(1-2*th)*(1-s)/(1-th)
    D0=v*v*(1-2*th)/(4*p)
    E0=6*la*la/s+max(la*la*36*A2*k0/(s*s*p),v*v/C+la*la*36*A2*k1/(s*s*p))
    W=v*la*6*m0/(9*s*p)
    Z0=v*v*j4/(1-s)
    G0=la**2*j2/(3*(1-s))-2*L*v*f
    U=(G0+xi*(B[3]+18*ALO*p3)-162*W)/(1-H[3])
    M=max(F(0),18*AHI*W*gu+xi*(p1+18*t*p3))
    A0=U*H[0]+xi*(B[0]-energy)+24*P1*W+3*M/4
    A1=U*H[1]+xi*(B[1]+p2)+18*t*W+M/3+Z0
    A2z=U*H[2]+xi*(B[2]+p4)-W
    A0+=L*L*(t*r-12*C*t*f+p*a0*(r-1))+6*L*v*th*t-2*L*(1-v*f)*g
    A1+=L*L*C*f*f-L*v*th
    margin=-(A0-A1**2/(4*A2z))/(2*L)
    slope=L*(t+p*a0)/2
    offset=6*L*C*f-3*v*th-L/2
    print('beta',row[0],'B*',row[1],'margin >',int(10**6*margin), 'slope <',int(10**6*slope)+1,'offset >',int(10**6*offset)-1,'[millionths]')
    print('e,d coefficients below zero by at least',int(-10**9*(E0+U)),int(-10**9*(D0+A2z)), '[billionths]')
    check(E0+U<=0 and D0+A2z<=0,'both discarded coefficients nonpositive')
    check(margin>F('.005'),'strict margin')
    check(margin/slope>(F('.06') if t==F('.234') else F('.15')),'cancellation threshold')
    riccati(row[7],energy)

if __name__=='__main__':
    for row in ROWS:
        verify(row)
