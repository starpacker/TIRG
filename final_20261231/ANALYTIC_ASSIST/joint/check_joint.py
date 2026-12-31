"""Rational upper and lower envelopes for the joint feedback certificate."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'fixed_bias'))
from check_bias import F, P0, P1, A2, AHI, weights, bounds, check
ROWS = [
# upper beta, distortion, s, theta, nu, t, L, guaranteed signed ratio
('.234','1.45','.10028','.217','21.11','.64','1.52','.005'),
('.20','1.60','.10183','.18987','23.37','.58907','1.49375','.01'),
('.15625','2','.10667','.14247','22.36','.49213','1.4428','.01'),
('.10','3','.11246','.08731','20.99','.37577','1.39878','.01'),
('.05','6','.11751','.04057','19.58','.27146','1.35862','.01')]

def shell(b):
    g=kk=0
    for j in range(128):
        _,l=weights(b,14,j,128)
        g+=l*F((j+1)**5-j**5,5*128**5)
        kk+=l*l*F((j+1)**7-j**7,7*128**7)
    return 4*P0*g,4*P1*g,4*P1*kk

def envelope(row):
    b,T,s,y,nu,t,L,claim=map(F,row)
    gl,gu,M=shell(b)
    C=(1-4*s)/6
    P=(1-s)*(9-6*A2/s)
    check(C>0 and P>0 and 0<t<1 and 0<y<F(1,2) and nu>0 and L>0,'geometry')
    # Coefficients depending on H2 and H3 are independent of beta.
    bound=[]
    for beta in [F(0),b]:
        _,H,_=bounds(b,14,beta)
        a=1/(1-H[3])
        h0,h1,h2=[a*x for x in H[:3]]
        l=81*A2/(4*nu)
        de=162*a-nu
        dd=1-l+162*h2
        check(a>0 and de>0 and dd>0,'virial weights')
        w=max((1/C-2*L*t*a)/de,((1-2*y)/(4*P)-2*L*t*h2)/dd)
        check(w>0,'dual weight')
        # Lower polynomial c0+c1*z+c2*z**2, z >= 0
        c0=((1-t)*gl+t*h0-3*y*beta
            -L/2*(beta*T-12*C*t*beta+P*y*y*(T-1)/(1-2*y))
            -w/(2*L)*(24*P1-162*h0+18*AHI*gu*F(3,4)))
        c1=(t*h1+y/2-L*C*t*t/2-M/(2*L*(1-s))
            -w/(2*L)*(18*beta-162*h1+6*AHI*gu))
        c2=t*h2+w/(2*L)*(1+162*h2)
        check(c2>0,'strict convexity')
        z=max(F(0),-c1/(2*c2))
        bound.append(c0+c1*z+c2*z*z)
    return min(bound),L/2*(b+P*y*y/(1-2*y)),claim

if __name__=='__main__':
    for row in ROWS:
        m,p,c=envelope(row)
        print('beta <=',row[0], 'B <=',row[1], 'ratio floor millionths', int(10**6*m),
              'slope ceiling millionths', int(10**6*p)+1)
        check(m>c,'signed margin')

