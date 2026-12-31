"""Exact slope, clock and mixed-mass corollaries of the sign certificate."""
from check_joint import F, ROWS, A2, check
for i,cap,threshold,slope,mean in [(0,'.359','.3169','-.03','.04'),
                                    (2,'.178','.5136','-.08','.47')]:
    b,T,s,y,nu,t,L,c=map(F,ROWS[i])
    C=(1-4*s)/6
    P=(1-s)*(9-6*A2/s)
    w=L/2*(b+P*y*y/(1-2*y))
    check(w<F(cap) and 1-1/(T+c/F(cap))>F(threshold),'variance threshold')
    sigma=F(slope)
    check(c-t*F(mean)*sigma-sigma**2/(2*L*C)>0,'negative mass slope')
    if i==0:
        check(c-t*4*F('.001')-F('.001')**2/(2*L*C)>F('.0024'),'two-sided slope')
    for x,q,r in [(1,0,2),(5,4,-4),(-7,-8,6),(0,3,-2)]:
        left=L*C*(r-t*x*q)**2/2-sigma*x*r
        right=L*C*(r-t*x*q-sigma*x/(L*C))**2/2-(t*q*sigma+sigma**2/(2*L*C))*x*x
        check(left==right,'signed completion')
    print('PASS: beta',b,'mixed slope',sigma,'cancellation variance floor >',threshold)

