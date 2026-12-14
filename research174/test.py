from mpmath import mp
mp.dps=45
c=4*mp.erfinv(mp.mpf('.6'))**2
for rho,r in [(mp.mpf('.7'),mp.mpf('-.3')),(mp.mpf('-.5'),mp.mpf('.8'))]:
    a,b=[(1-x)/(1+x) for x in (rho,r)]
    k=2*a
    for n in (64,1024,16384,262144,4194304):
        d2=c/(n*a+mp.sqrt(n*n*a*a+2*n*b*c))
        I=2*d2*(n*a+1-a)
        J=2*d2**2*(n*b+1-b)
        R=lambda x:mp.erfc(mp.sqrt(x)/2)/2
        f=mp.exp(-c/4)/mp.sqrt(4*mp.pi*c)
        cost=(R(I)-R(I+J))*2/(f*(k*d2+2*b*d2**2))
        prediction=2*c*b/k**2
        print(rho,r,n,mp.nstr(cost,13),mp.nstr(prediction,13))
    assert abs(cost/prediction-1)<mp.mpf('.0001')
