"""Volume-uniform mean-square and Green-Kubo separation certificate."""
from check_angles import price
from check_bias import F,check
from check_energy import riccati

ROWS=[
('.234',(33391,-21585,-9701,2849,10991),'.057'),
('.233',(33507,-21710,-9786,2875,11105),'.064'),
('.231',(33731,-21952,-9955,2926,11335),'.079'),
('.227',(34169,-22425,-10300,3028,11814),'.112'),
('.22',(34883,-23212,-10919,3205,12706),'.175'),
('.214',(35438,-23843,-11466,3357,13526),'.241'),
('.2',(36497,-25149,-12802,3707,15642),'.417'),
('.18',(37249,-26507,-14809,4179,19136),'.724'),
('.15625',(36377,-26984,-17121,4622,23773),'1.15'),
('.123',(29981,-24178,-18874,4678,29275),'1.74'),
('.09',(16889,-16149,-15895,3538,28240),'2.05'),
('.06',(6039,-8507,-10374,2071,21842),'2.03'),
('.03',(687,-4342,-6580,1151,17123),'1.98'),
('.02',(-302,-3518,-5748,951,16138),'1.97')]
def gain(row,t):
    return price(row,t)+t*(F(300,37)-6)


from check_bias import AHI,C,P1,bounds
R0=F('1.04')
def coeff(row,t,left):
    B,H,g0=bounds(F(row[0]),14,t)
    e=[x/(1-H[3]) for x in H[:3]]
    den=1-C+162*e[2]
    check(den>0,'quartic slope')
    a=(24*P1-162*e[0]+18*AHI*g0*F('.75'))/den
    b=(18*t-162*e[1]+6*AHI*g0)/den
    d=(1+162*e[2])/den
    z0=6*left+R0
    return a+d*z0*z0, b-2*d*z0

def main():
    prev=F(0)
    ends=[20,33,63,96,130,160,185,206,215,222,228,232,233,234]
    for row,hi in zip(reversed(ROWS),ends,strict=True):
        upper=F(hi,1000)
        check(upper>prev,'mass interval')
        a,b,c,d,k=row[1]
        riccati((a,b+k,c,d),F(row[2]))
        lower=min(gain(row,t) for t in [prev,upper])
        lines=[coeff(row,t,prev) for t in [prev,upper]]
        check(lines[0][1]<lines[1][1],'convex envelope')
        cap=max(a+b*(6*t+R0) for t,(a,b) in zip([prev,upper],lines))
        slope=lines[1][1]
        print(hi,int(10**6*lower),int(10**6*cap)+1,int(10**6*slope)+1,flush=True)
        check(lower>R0 and cap<F('12.5') and slope<F('3.5'),'uniform gap')
        prev=upper
    check(prev==F('.234'),'coverage')
    check(R0**2/F('12.5')>F('.0865') and F('3.5')*R0<25,'separation')
    print('PASS: surplus >1.04 and clock separation >8.65 percent.')

if __name__=='__main__':
    main()
