"""Exact geometry and Fisher rational checks for the transfer disk."""
from check_centered import F, A2, AHI, ALO, P1, bounds, check, riccati, shell
# ref, lambda, ell, xi, j, u, nu, sigma, potential/1e4, energy/1e4
ROWS=[
('.234','.571307028','1.019612278','.233258638','1.22191713','.00147898318','-20.537267','.1315',(12801,-19522,-3477,2424),-15570),
('.19','.5459982','.9834927','.2007328','1.1725071','.0014064','-25.0862926','.127',(9899,-19404,-3336,2649),-12950),
('.15625','.5302328','.9626989','.1764895','1.0991271','.0018624','-21.0961504','.123',(7830,-19162,-3200,2813),-10940),
('.12','.5256076','.9517715','.166051','1.0212992','.0022125','-18.3782645','.121',(4872,-17985,-2879,2901),-8010),
('.08','.5297939','.9492596','.1702669','.9175338','.0022186','-17.8431304','.123',(1100,-15782,-2320,2871),-4400),
('.04','.5559467','.952138','.2019131','.8091698','.0017239','-19.1262874','.13',(-2417,-12548,-1683,2675),-350),
]
def verify(row,t):
    ref,la,L,xi,j,u,nu,sigma=map(F,row[:8])
    f=F(2,3); theta=r=lower=F(0); radius=F(1,2)
    t=ref if t is None else F(str(t))
    p1,p2,p3,p4=(F(p,10000) for p in row[8])
    energy=F(row[9],10000)
    B,H,*_=bounds(ref,t)
    s=F(1,4)
    C=(1-s)/6
    p=(1-s)*(9-6*A2*(1-s)/s+lower*s)
    check(p<=(1-s)*(9-6*A2*(1-s)/s)+t*s,'endpoint 1')
    check(0<p<=9-6*A2/s+t*s and 0<la<1 and theta==0,'metric')
    check(p3<0 and 0<f<1 and L>0 and xi>0 and j>0 and r==0 and u>0 and nu<0 and sigma>0,'signs')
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
    A3=cost[3]-2*L*eta*f*radius+E0-Umax*H[3]+Tmax*B[3]-sigma*gap[3]+xi*18*ALO*p3-162*wl
    A0-=2*L*(1-eta*f)*gl*radius
    A1+=L*L*C*f*f-L*eta*theta
    check(18*F('4.19')+81*t*t<(162-81*A2/4)/2,'G below half')
    A0+=max(A3,F(0))/2
    margin=-(A0-A1**2/(4*A2z))/(2*L)
    print('beta',t,'ref',row[0],'margin [millionths]',int(10**6*margin),'d spare, G coeff [billionths]',int(-10**9*(D0+A2z)),int(10**9*A3),flush=True)
    check(D0+A2z<=0 and margin>F('0.0001'),'discarded / margin')
    check(gl>F('.419') and gu<F('.5') and eta*f<F('.32'),'center')
    if t==ref: riccati(row[8],energy)

if __name__=='__main__':
    lo=F(0)
    for row in sorted(ROWS,key=lambda x:F(x[0])):
        hi=F(row[0])
        for t in (lo,hi):
            verify(row,t)
        lo=hi

    check(lo==F('.234'),'coverage')
    # G <= 1/2, G > .3459, simultaneous z bounds.
    for t,cap in [(F('.234'),F('7.2')),(F(0),F('4.5'))]:
        check(cap*cap-18*t*cap+(162-81*A2/4)*F('.3459')>18*F('4.19'),'z cap')
    check((9*F('.61')+F('7.2')/6)*8+F('7.2')*4/3<64,'inverse bound')
    check(F('.419')*F('.68')+F('.3459')*F('.32')>F('.39'),'center lower')
    # For T <= 1.2 and beta <= .234, E exp(2 beta t) <= 1.35.
    x=2*F('.234')*F('1.2')
    terms=[F(1)]
    for i in range(1,8):
        terms.append(terms[-1]*x/(i+1))
    check(sum(terms)+terms[-1]*x/(9-x)<F('1.35'),'mean exponential')
    # log(1.96) from the atanh series
    y=F('.96')/F('2.96')
    loglo=2*sum(y**i/i for i in (1,3,5,7))
    check(2*loglo/F('.96')-1>F('.40'),'step average')
    check((F('.4')-F('.01')/F('.39'))**2>F('.4')*F('1.35')/4,'step sign')
