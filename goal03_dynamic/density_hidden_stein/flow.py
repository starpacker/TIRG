"""Hidden Gaussian divergences for each orientation of the actual camera."""
from pathlib import Path
import sys
here_s=Path(__file__).resolve().parent
sys.path.insert(0,str(here_s.parent/'density_hist_cov'))
from center import bins,fock,p
from transfer import *
H=p.hodge
O=H.O
assert Path(H.__file__).resolve()==here_s.parent/'hodge_force'/'check.py'
def view(cam):
    return [modes[i] for i in ('adc' if cam=='A' else 'ade')]
def stencil(k,visible,w):
    m=Counter()
    f=Counter()
    for i,j in H.pairs(k):
        if i in visible and j in visible:continue
        a=q[i]*H.h(i,k)+q[j]*H.h(j,k)
        if i not in visible:
            m[i]=a/q[i] if j in visible else w*H.h(i,k)+(1-w)*a/(q[i]+q[j])
        f[tuple(sorted((i,j)))]+=a/2
    out=Counter()
    for i,z in m.items():
        j=diff(k,i);assert j!=O
        out[tuple(sorted((i,j)))]+=q[i]*z
    assert out==f
    return m,f
def contraction(k,m,cent):
    # Generalize H_{a,-k} to C_{a,-k} without assuming antisymmetry.
    c={i:m[i]-cent*H.h(i,k)for i,j in H.pairs(k)}
    z=Counter()
    for i,a in c.items():
        if not a:continue
        j=diff(k,i); l=neg(j)
        if i==O:z[k,]+=a*H.e0
        for W,v in defect(i,0).items():
            z[tuple(sorted(W+(j,)))]+=a*v
            if l in W:
                b=W.index(l)
                z[W[:b]+W[b+1:]]+=a*v*W.count(l)/q[j]
    coeff=z.pop((k,),F())   # visible gradient
    return z,coeff
def fourth(Z,k):
    B=bins(Z,k)
    four=p.walk(B)
    eight=fock.rbound({d:x for d,x in B.items()if x[0]})
    assert eight>=four**2*(1+sigma**2)
    return sq(four+sigma*sq(eight-four**2))
def calc(cam,w=F(1,2),cent=F(1,2)):
    H.verify_projection()
    V=view(cam);visible=set(V+[neg(i)for i in V])
    rows={};L=Counter();n2=n4=F()
    for k in V:
        m,f=stencil(k,visible,w)
        for i,y in m.items():
            j=diff(k,i)
            L[code(j)]+=2*y*y/q[j]
        z,coeff=contraction(k,m,cent)
        B=bins(z,k)
        u=cov(z);v=p.walk(B)
        mu2=u+sigma*sq(v-u*u)
        n2+=2*mu2
        f4=fourth(f,k)
        y4=mon((k,),4)*abs(coeff)
        n4+=2*(sq(f4)+y4)**2
        rows[str(K[k])]=dict(words=len(z),removed=str(coeff),gamma2=fmt(u),gamma4=fmt(v),mu2=fmt(mu2),
                             F4_sq=fmt(f4),linear4=fmt(y4))
    n4=(sq(n4)+abs(cent)*F(load('density_hist_cov/center.json')['L4']))**2
    return dict(camera=cam,w=str(w),center=str(cent),rows=rows,rms=fmt(sq(n2)),test4_sq=fmt(n4),
                Lmean=fmt(sum(L.values())),Lmax=fmt(max(L.values())),
                L={str(k):fmt(v)for k,v in sorted(L.items()) if v})
if __name__=='__main__':
    d=calc(*sys.argv[1:2],*map(F,sys.argv[2:]))
    print(json.dumps(d,indent=1))
