"""Cheap finite state, interpolation and symbolic checks. No trajectories."""
from exact import *
from robust import launch_moments

def interpolation():
    # Coefficients for reconstructing the one-step area at (55,56,57).
    alpha={(0,1):-14,(0,2):75,(0,3):-98,(0,4):37,(1,2):-196,(1,3):280}
    for (i,j),x in list(alpha.items()):alpha[(4-j,4-i)]=x
    terms=[(4*i,4*j,b) for (i,j),b in alpha.items()]+[(7,9,-1024),(7,8,1024),(8,9,1024)]
    for d in range(1,5):
        for b in range(1,d+1):
            assert sum(c*comb(i,d-b)*comb(j-i,b) for i,j,c in terms)==0
    assert all(sum((int(i==t)-int(j==t))*b for (i,j),b in alpha.items())==0 for t in range(5))
    print('interpolation exact to total order 4')
def check():
    w=np.array(list(map(float,weights('joint.txt'))))
    # An unrelated finite state kernel, non-stationary, visibly nonreversible.
    pi=np.array([.2,.3,.5])
    U=np.array([[.2+.35j,.3-.1j,-.19+.1j],[.4-.1j,.25+.2j,.17-.2j],
                [-.4+.1j,.1-.3j,.13+.2j],[-.4+.1j,.1-.3j,.13+.2j]])
    K=np.array([[.2,.65,.15],[.1,.4,.5],[.2,.1,.7]])
    f=U[0]*U[1]
    u=U[2]*U[3]
    for n in [1,4]:
        T=np.linalg.matrix_power(K,n)
        D=T-np.eye(3)
        bracket=lambda f,u:T@(f*u)-f*(T@u)-u*(T@f)+f*u
        W=lambda P:u*(P@f)-f*(P@u)
        np.testing.assert_allclose(W(T@T)-W(T)-T@W(T),bracket(f,D@u)-bracket(u,D@f),rtol=1e-13,atol=1e-16)
    mu=[pi@np.linalg.matrix_power(K,48+j) for j in range(17)]
    prod0=lambda mask:U[mask].prod(0)
    data=[]
    for t in 4*both:
        coef=[prod0(t==j) for j in range(17)]
        mult=mu[0]*coef[0]
        for c in coef[1:]:mult=(mult@K)*c
        direct=mult.sum()
        B=t[:,None]>np.arange(16)
        lam=lambda b:1-.94+.94*np.where(b,a[k,None],1).prod(0)
        f,b=lam(B),lam(~B)
        front=np.cumprod(np.r_[1,b])
        pair=0j
        for s in range(15):
            if B[:,s].all():continue
            u=prod0(~B[:,s])
            x=(mu[s]*u)@K-b[s]*mu[s+1]*u
            for r in range(s+1,16):
                if not B[:,r].any():break
                v=prod0(B[:,r])
                x=x*coef[r]
                suffix=np.prod(f[r+1:])
                pair+=front[s]*suffix*(x@(K@v-f[r]*v))
                x=x@K
        data.append((direct,pair))
    left,right=np.r_[w,-w]@np.array(data)
    print('three-state contraction',left,right,'error',abs(left-right))
    assert abs(left-right)<1e-10 and abs(left)>1.e-4
def same_time():
    for p in (1.,.94):
        prob,t=clock(p)
        x=response(prob,t)[0]
        _,z=launch_moments(p,16)
        print('order-two equal-time coefficient',p,-x,z)
        assert abs(x+z)<1e-17
if __name__=='__main__':
    interpolation()
    check()
    same_time()
