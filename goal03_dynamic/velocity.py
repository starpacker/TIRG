"""Joint middle-frame and increment budgets, stationary continuous 3D box only."""
from math import factorial, comb
from fractions import Fraction as Q
from pathlib import Path
import json
from mpmath import iv
from mpmath.libmp import to_rational

iv.dps=46
R=iv.mpf
root=Path(__file__).resolve().parent
radii=json.loads((root/'ten/radii.json').read_bytes(),parse_float=str)['W']
h=R('.004')
nu=R('.001')
n=[6,12,24]
freq=[9,18,45]
def power(x,a,b):
    return R(x)**(R(a)/b)
def high(x,lo=False):
    a=Q(*to_rational(R(x)._mpi_[int(not lo)]))
    k=10**20
    p=a*k//1 if lo else -(-a*k//1)
    return ('-' if p<0 else '')+str(abs(p)//k)+'.'+str(abs(p)%k).zfill(20)
def up(z):return list(map(high,z))
def low(z):return high(z,True)
def moment(j,k):
    q=R('2.974')+freq[j]
    gaussian=power(factorial(k//2),1,k)/iv.sqrt(q)
    return gaussian+R(radii[str(max(k,6))])/iv.sqrt(2)*power(R(2)/n[j],1,k)
def noisy(j,k):
    B=moment(j,k)
    m=k//2
    return power(sum(comb(m,a)**2*factorial(a)*nu**a*B**(k-2*a) for a in range(m+1)),1,k)
def flow(j,k):
    V={2:R('1.631'),4:R('10500'),6:R('170000000')}[k]
    return power(V/(n[j]*2**(k//2-1)),1,k)
def step(j,u,p,noise=False):
    t=h*u
    return power(factorial(p//2),1,p)*iv.sqrt(2*(t+(nu if noise else 0))) + t*flow(j,p)
def B_moment():
    """Same old B witness. No new evaluation of its mean."""
    w=[]
    for u,a in zip((12,21,48),('-.115','-.195','-.92')):
        v=81-u
        I=(iv.exp(-u*h)-iv.exp(-v*h))/(v-u)
        w.append(h*R(a)/I)
    k=sum(w)/2
    lam=[v-k for v in w]
    M6=power(6,1,6)*iv.sqrt(2*h)
    b=[moment(j,6) for j in range(3)]
    B=[moment(j,4) for j in range(3)]
    z=[step(j,1,6) for j in range(3)]
    D=[step(j,2,4) for j in range(3)]
    triple=abs(k)*z[0]*z[1]*z[2]
    mart=vel=jump=one=two=three=R(0)
    elementary=triple
    for i in range(3):
        j,l=(i+1)%3,(i+2)%3
        mart+=lam[i]**2*(B[j]*B[l])**2
        vel+=2*h*abs(lam[i])*b[j]*b[l]*flow(i,6)
        jump+=abs(lam[i])*M6*(z[j]*b[l]+z[l]*b[j])
        elementary+=2*abs(lam[i])*z[i]*b[j]*b[l]
        # Noise at frame f on leg i. The two edge contributions at interior f cancel.
        ends=sum(map(abs,w))*B[j]*B[l]
        middle=abs(w[i])*(D[j]*B[l]+D[l]*B[j])+abs(w[j])*B[l]*D[j]+abs(w[l])*B[j]*D[l]
        one+=2*ends**2+3*middle**2
        # Unnoised leg i. Two noises at same frame or at adjacent frames.
        two+=w[i]**2*(2*B[i]**2+3*D[i]**2)+8*((abs(w[j])+abs(w[l]))*B[i])**2
        three+=8*w[i]**2
    mart=iv.sqrt(h*mart)
    clean=mart+vel+jump+triple
    assert clean<elementary
    noise=[one*nu/32,two*nu**2/32,three*nu**3/32]
    m2=clean**2+sum(noise)
    mean=R('.000001329436915')
    return dict(adjusted_weights=up(w),centered_weights=up(lam),
                clean_components_rms=up([mart,vel,jump,triple]),
                alternate_clean_triangle=high(elementary),sensor_second=up(noise),
                clean_rms=high(clean),second_upper=high(m2),mean_lower=low(mean),
                KL_lower=low(2*mean**2/m2))
def A_moment():
    c,b=noisy(2,12),noisy(1,12)
    rows=[]
    for u,v,k in [(1,1,6),(1,2,8),(1,3,2),(2,2,1)]:
        wedge=sum(step(i,u,6,True)*step(1-i,v,6,True) for i in [0,1])
        rows.append(k*c*b*wedge/(u*v))
    M=sum(rows)
    return dict(summands=up(rows),rms_upper=high(M),bound_from_inherited_KL=high(M*iv.sqrt(R('.026087')/2)/h**2))

def middle():
    # Antisymmetric contraction at the central frame. The first axis is a
    # current integral, the second is a signed average of forward drifts.
    W=[[6,-4,1],[-4,1,0],[1,0,0]]
    kernel=[[sum(Q(W[i][j],j+1) for j in range(t,3)) for t in range(3)] for i in range(3)]
    mass=sum(sum(map(abs,x)) for x in kernel)
    assert sum(map(sum,kernel))==1 and mass==Q(34,3)
    # L3 forward drift by score IBP on the two real coordinates of a complex mode.
    # R in L3/2 from the same Gaussian coupling, no static mass substitution.
    import itertools
    precision=[R('2.974')+9*sum(t*t for t in k) for k in itertools.product(range(-3,4),repeat=3)
               if sum(t*t for t in k)<=9]
    assert len(precision)==123
    beta=R('.824')
    m2=sum(1/t for t in precision)+beta**2
    m4=m2**2+2*sum(1/t**2 for t in precision)+4*beta**2/R('2.974')
    r=(power(m4,1,4)+R(radii['6']))**2
    a=[]
    for i in range(2):
        # Trace half and one radial eigenvalue half. At 2k the active
        # off-diagonal term has modulus .08 K_i |X_{2i}|.
        z=power(flow(i,2)*flow(i,4)**2,1,3)
        H=R('1.5')*(1+freq[i])+r+R('.04')*freq[i]*iv.sqrt(r/2)
        a.append(z/2+iv.sqrt(H+z*z/4))
    b=[moment(i,6) for i in range(3)]
    v=power(R('1.631')*R('10500')**R('1.5'),1,8)
    # v in L16/5 by interpolation between L2 and L4 (powers 1/4 and 3/4).
    cur=json.loads((root/'current/price.json').read_bytes())
    M=R(cur['tangent_p64_upper'])
    proj=[M*v*power(R(1)/n[i]/iv.sqrt(2),1,3) for i in range(2)]
    zpair=[proj[0]*b[1]+proj[1]*b[0],2*proj[1]*b[1]]
    apair=[a[0]*b[1]+a[1]*b[0],2*a[1]*b[1]]
    s=3*b[1]*(proj[0]*a[1]+proj[1]*a[0])
    p=zpair[0]*a[1]+apair[0]*proj[1]+zpair[1]*a[0]+apair[1]*proj[0]
    bound=(s+p)*b[2]/3*R(mass.numerator)/mass.denominator
    return dict(radial_L3_2=high(r),shell_drifts_L3=up(a),M6=up(b),
                projected_tangent_flow_L3=up(proj),kernel=[[str(i) for i in row] for row in kernel],
                forward_kernel_total_variation=str(mass),physical_F_abs_upper=high(bound),
                sign=None)

def main():
    assert __debug__
    print(json.dumps({'W':radii,'B':B_moment(),'A':A_moment(),'middle':middle()},indent=2))
if __name__=='__main__': main()
