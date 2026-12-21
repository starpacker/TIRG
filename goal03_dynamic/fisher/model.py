"""Fisher tests, all scalar polynomials in y and V."""
from pathlib import Path
import sys,json
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'score_direct'))
from common import budget,F,cache,old,delta,mm,comb,load,out
sys.path.insert(0,str(here.parents[1]))
from goal03_dynamic.tail_cv.verify import P,y,v,z,U,upper,convert,certify,split
forward=load('force_review/rms')
direct=load('score_direct/verified')
def a(s):return F(str(s))
@cache
def H(j,d,s):return ((y-s)**2+d*v)**j
@cache
def L(j,d,s,k):return upper(j,d,s,k,False)
@cache
def atom(j,d,s,l,k,K):
    m=1+K+(z*z+v)/2
    lam=l+1+K
    # pair-averaged ||(lambda-B')e_i||²
    R4=z**4+10*z*z*v+243*v*v
    M2=lam**2+lam*(z*z+v)+R4/4+a('.0016')*K*k*v
    J=H(j,d,s)
    core=2*l*J-(L(j,d,s,k) if j else P(0))
    Z=P(0)
    A=2*J*M2
    if j:
        A+=16*j*H(j-1,d,s)*((z-a('.04')*K)*(y-s)+d*v+d*(l+m))
    if j>=2:
        # Young: split the directional Hessian cross term.
        eps=F(1,4)
        A+=eps*J*M2
        weight=(16*j*(j-1)*d)**2/eps
        if j==2:A+=weight/(d*mm.h.sized[K])
        else:Z+=weight*H(j-3,d,s)
    return core,A,Z

def expand(K,p,eps,spec):
    n=mm.h.sized[K]
    q=a('2.974')+K
    b=U**p
    W={(k,j):P(0) for k in (9,81) for j in (0,1,2)}
    fee=F()
    for cell in spec:
        tag,*args,x=cell
        x=a(x)
        assert x>=0
        if tag=='source':
            fee+=x*(1+eps)*F(forward[str(K)]['D'][p])**2
            for k in (9,81):
                W[k,0]+=x*b
                for j in (1,2):
                    slot=0 if j==1 else v/n
                    W[k,j]+=x*(-4*(1+K+(z*z+v)/2)*b+
                        slot*(2*q*L(p,delta,F(),k)+16*(p*delta)**2*U**(p-2)/eps))
        elif tag=='fish':
            t,d,s,l=args
            d,s,l=map(a,(d,s,l))
            assert d>0 and l>0 and d<=1 and t>=0
            for k in (9,81):
                Z,R,Q=atom(t,d,s,l,k,K)
                W[k,0]-=x*Z
                W[k,1]+=x*R
                W[k,2]+=x*(R+Q*v/n)
        elif tag=='aux':
            t,d,s=args
            assert a(d)>0 and t>=1
            for k,j in W:
                if j:W[k,j]+=x*L(t,a(d),a(s),k)
        else:
            i,t=args
            assert min(i,t)>=0 and tag in ('mass','slot')
            fee+=x*budget(0 if tag=='mass' else K,i,t)
            for k,j in W:
                if j:W[k,j]-=x*y**(2*i)*(delta*v)**t*(1 if tag=='mass' else (j-1)*v/n)
    return fee,W

def verify(K,p,eps,rows):
    fee,W=expand(K,p,eps,[['source',1]]+rows)
    stats=[certify(convert(-G,sgn,ax)) for G in W.values() for sgn in (1,-1) for ax in (0,1)]
    ref=F(direct['Dminus2']['adc'[mm.K.index(K)]][p])
    return dict(upper=out(fee),previous=out(ref),boxes=sum(k for k,v in stats),depth=max(v for k,v in stats))
