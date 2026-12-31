"""Rational certificate for the score shifts and Fisher trace credit."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'joint_ward'))
from check_residual import F, A2, AHI, ALO, P0, P1, bounds, weights, check, riccati

# beta, B*, lambda, theta, f, L, xi, j, r, u, nu, sigma, potential/1e4, energy/1e4
ROWS = [
 ('.234','4','.5564578','.0610732','.3199534','.4844200','.1892507',
  '1.0970448','.3938006','.0011518','-22.4646681','.128',
  (20156,-20275,-5488,2900),-13630),
 ('.15625','8','.5059999','.0380358','.1898268','.3522738','.1413702',
  '1.0963106','.4977043','.0015369','-24.0292978','.119',
  (14550,-19416,-5543,3383),-8513),
 ('.19','5.5','.5320607','.0481094','.2551806','.4124676','.1572697',
  '1.1208152','.4472416','.0017458','-18.7938218','.122',
  (17455,-20080,-5634,3204),-10870),
 ('.12','11','.5165064','.0267787','.0916724','.3212576','.1533229',
  '1.0544039','.6265314','.0015920','-22.7699581','.121',
  (8345,-16619,-4597,3222),-5030),
 ('.1','14','.4993896','.0229099','.0923115','.2999938','.1439738',
  '1.0008395','.6284318','.0017621','-22.3953389','.118',
  (6837,-15735,-4426,3240),-3410),
 ('.06','25','.5102318','.0126098','.0000005','.2718683','.1698797',
  '.8875542','.7151440','.0016473','-23.1652965','.122',
  (1220,-12040,-3209,2870),410),
 ('.03','50','.5685081','.0059979','.000001','.2602313','.2335117',
  '.8006936','.7374723','.0012890','-20.8732825','.135',
  (-2581,-8994,-2193,2482),3150),
]

def shell(ref,t,la,theta,L,j,r,s,Umin,Tmin,sigma,K):
    eta=1-la; h=s/(1-s); C=(1-s)/6
    J=g=0
    costs=[0]*4
    gap=[0]*4
    cells=128
    for i in range(cells):
        w,d=weights(ref,i,cells)
        a,b,c,e=[F((i+1)**n-i**n,n*cells**n) for n in (3,5,7,9)]
        J+=d*a
        g+=d*b
        # linear derivative coefficient A(k)=A0+eta*k, constant B(k)=j*eta*(theta-k)
        A0=L*C*r
        x,y,z=a+h*b,b+h*c,c+h*e
        row=[(j*eta)**2*(theta**2*x-2*theta*y+z),
             2*j*eta*(A0*(theta*x-y)+eta*(theta*y-z)),
             A0**2*x+2*A0*eta*y+eta**2*z,
             la*la*b/3+h*(A0**2*a+2*A0*eta*b+eta**2*c
                                -4*la*(A0*b+eta*c)/3+la**2*(b+c)/3)]
        for i0,x0 in enumerate(row):
            costs[i0]+=d*d*x0
        a0=w+t
        terms=[(a0*a0*a-18*a0*b+81*c)/(4*w),(-a0*a+9*b)/(12*w),a/(144*w),A2*b/(3*w)]
        for i0,x0 in enumerate(terms):
            gap[i0]+=x0
    jl,ju,gl,gu=4*P0*J,4*P1*J,4*P0*g,4*P1*g
    for i in range(cells):
        _,d=weights(ref,i,cells)
        check(d*d*(F(i,cells)**2*Umin+Tmin/ju**2+K)>=sigma,'trace multiplier')
    costs=[4*(P1 if x>=0 else P0)*x for x in costs]
    gap=[4*(P0 if x>=0 else P1)*x for x in gap]
    return jl,ju,gl,gu,costs,gap

def verify(row,t=None,lower=None):
    ref,R,la,theta,f,L,xi,j,r,u,nu,sigma=map(F,row[:12])
    t=ref if t is None else F(str(t))
    lower=ref if lower is None else F(str(lower))
    p1,p2,p3,p4=(F(p,10000) for p in row[12])
    energy=F(row[13],10000)
    B,H,*_=bounds(ref,t)
    s=F(1,4)
    C=(1-s)/6
    p=(1-s)*(9-6*A2*(1-s)/s+lower*s)
    check(p<=(1-s)*(9-6*A2*(1-s)/s)+t*s,'endpoint 1')
    check(0<p<=9-6*A2/s+t*s and 0<la<1 and 0<theta<F(1,2),'metric')
    check(p3<0 and 0<f<1 and L>0 and xi>0 and j>0 and r>0 and u>0 and nu<0 and sigma>0,'signs')
    eta=1-la
    alpha=theta**2/(1-2*theta)
    k0=(1-2*theta)*(1-s*theta)**2/(1-theta)**2
    k1=(1-2*theta)*(1-s)**2/(1-theta)**2
    m0=(1-2*theta)*(1-s)/(1-theta)
    D0=eta*eta*(1-2*theta)/(4*p)+u
    E0=6*la*la/s+max(la*la*36*A2*k0/(s*s*p),eta*eta/C+la*la*36*A2*k1/(s*s*p))+u*nu*nu
    W0=eta*la*6*m0/(9*s*p)
    wl,wu=(W0+2*u*nu/(9*a) for a in (ALO,AHI))
    check(wl>0,'virial')
    ql,qu=(18*a*w*j-2*L*eta*r for a,w in ((ALO,wl),(AHI,wu)))
    Umin,Umax=E0-qu,E0-ql
    check(Umin>0,'gradient multiplier')
    K=4*j*j*D0+L*L*C*r*r
    jl,ju,gl,gu,cost,gap=shell(ref,t,la,theta,L,j,r,s,Umin,xi,sigma,K)
    Tmax=xi+K*ju*ju
    check(all(x>=0 for x in B) and H[0]>0 and all(x<0 for x in H[1:]),'shell signs')
    M=max(F(0),cost[1]-8*j*jl*D0+18*AHI*wu*gu+xi*(p1+18*t*p3))
    A0=cost[0]-2*L*L*C*r*(1-f)*jl-ql*(gl if ql>=0 else gu)
    A0+=-Umin*H[0]+Tmax*B[0]-sigma*gap[0]-xi*energy+24*P1*wu+3*M/4
    A1=cost[2]-Umax*H[1]+Tmax*B[1]-sigma*gap[1]+xi*p2+18*t*wu+M/3
    A2z=-Umax*H[2]+Tmax*B[2]-sigma*gap[2]+xi*p4-wl
    A3=cost[3]-2*L*eta*f+E0-Umax*H[3]+Tmax*B[3]-sigma*gap[3]+xi*18*ALO*p3-162*wl
    A0+=L*L*(t*R-12*C*t*f+p*alpha*(R-1))+6*L*eta*theta*t-2*L*(1-eta*f)*gl
    A1+=L*L*C*f*f-L*eta*theta
    margin=-(A0-A1**2/(4*A2z))/(2*L)
    slope=L*(t+p*alpha)/2
    offset=6*L*C*f-3*eta*theta-L/2
    print('beta',t,'ref',row[0],'B*',row[1],'margin >',int(10**6*margin),'slope <',int(10**6*slope)+1,
          'offset >',int(10**6*offset)-1,'[millionths]')
    print('d,G coefficients below zero by at least',int(-10**9*(D0+A2z)),int(-10**9*A3),'[billionths]')
    check(A3<=0 and D0+A2z<=0,"discarded")
    check(margin>F('.0105') and offset<0 and slope>0,'strict margin')
    if t==ref:
        riccati(row[12],energy)

if __name__=='__main__':
    lo=F(0)
    for row in sorted(ROWS,key=lambda x:F(x[0])):
        hi=F(row[0]); lower=min(hi,4*lo/3)
        for t in (lo,hi):
            verify(row,t,lower)
        lo=hi
    check(lo==F('.234'),'coverage')
