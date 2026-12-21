"""Observable odd velocity in the clean and noisy frames. Current and actual lag."""
from movie import *
sys.path.insert(0,str(base.parent/'density_phase_variance'))
import power as p
def pair(l,u):return [dec(l,28,True),dec(u,28)]
def report():
    T=load('density_hidden_stein/movie')
    x=load('density_tri_visible/direct')
    y=load('density_tri_visible/joint')
    v=F(x['limits'][0])
    JA=F(load('density_phase_current/bounds')['J_c_micro'][0])/10**6
    JA_h=F(load('density_phase_movie/latest')['mean'][0])/(2*p.h)
    JB_h=F(load('density_tri_lag/movie')['B_micro_over_h'][0])/10**6
    au,bu=[F(T['fees'][j]['current_only']) for j in 'AB']
    s=[p.s[i]for i in (p.a,p.d,p.c)]
    q=[p.q[i]for i in (p.a,p.d,p.c)]
    assert all(0<F(z)<=t for z,t in zip(load('paired_caps/narrow')['noise_upper'],s,strict=True))
    k=(9,18,45)
    w=[sum((j-i)*b for j,b in zip(k,q))/(25*sum(q))for i in k]
    e=[1/o*(1+p.sig*p.root(F(1,m)))for m,o in zip((3,6,12),q)]
    # Each directional power has 3,6,12 independent Gaussian copies respectively.
    def noise(i):
        j,l=[j for j in range(3)if j!=i]
        return s[j]*s[l]+s[j]*e[l]+s[l]*e[j]
    def two(i):
        j,l=[j for j in range(3)if j!=i]
        return (1+p.sig*p.root(F(3)))/(q[j]*q[l])+noise(i)
    def weight(i):
        a=k[i]+3;b=81-a
        x,y=sorted((a,b))
        h=p.h
        I=(p.exp(x*h)[0]-p.exp(y*h)[1])/(y-x)
        assert I>0
        return h*F([115,195,920][i],1000)/I
    clean=F(y['J2']['limits'][1])
    noisy=clean+2*sum(z*z*noise(i)for i,z in enumerate(w))
    edge=2*sum(weight(i)**2*two(i)for i in range(3))
    g=p.g.upper();gn=(p.g+p.V).upper()
    A,B=2*JA**2/gn,v*v/noisy
    assert au<B and 0<A<au and B<bu
    return dict(scope='stationary squared visible speed, original physical time, not a movie KL',
       clean={'A':pair(2*JA**2/g,au),'B':pair(v*v/clean,bu)},
       noisy={'A':pair(A,au),'B':pair(B,bu)},ratio_B_over_A_lower=dec(B/au,15,True),
       noisy_actual_lag_lower={'A':dec(2*JA_h**2/gn,28,True),'B':dec(JB_h**2/edge,28,True)},
       denominators_upper={k:dec(t,28)for k,t in dict(g=g,g_noise=gn,J=clean,J_noise=noisy,J_lag=edge).items()})
if __name__=='__main__':
    r=report();print(json.dumps(r,indent=1))
    if (base/'speed.json').exists():assert r==load('density_hidden_stein/speed')
