"""Wick correction through scalar degree three, all remaining degrees priced."""
from strong import *
from radius import penalty
import os
for k in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):
    os.environ[k]='1'
sys.path.insert(0,str(here.parent/'density_hodge_second'))
import forms as H
import mass,four
assert Path(H.__file__).resolve()==here.parent/'density_hodge_second/forms.py'
assert H.hd.q=={i:K[i]+m for i in K}
radius=F('3.5')
alpha0=F('.996')
beta=F('.610')
def weight(i):return alpha0+beta*K[i]
def shape(B):
    # Input Wick coefficient of each ordered scalar word is p(W)/|W|.
    # Only ranks 2,3 in ordinary powers enter the Hessian.
    def coeff(*W):
        h=bytes(H.index[v] for v in W)
        return F(B[min(H.images(h)).hex()])/len(h)
    t={i:coeff(i,H.neg(i))-3*b*coeff(i,H.neg(i),O) for i in K}
    G0={i:J[i]+3*coeff(i,H.neg(i),O) for i in K}
    U={i:c-G0[O]/2 for i,c in G0.items()}
    A={i:1+K[i]+2*b*J[i]-2*t[i]-8*U[i]**2 for i in K}
    assert all(A[i]>=alpha0+K[i] for i in K)
    assert all(G0[i]==U[i]+U[O] for i in K)
    c0=2*max(abs(G0[i]-2*U[i])/K[i] for i in K if i!=O)
    c=Counter()
    for i in K:
        for j in K:
            a=H.neg(add(i,j))
            if a not in K or O in (a,i,j):continue
            f=g(a,i,j)+3*coeff(a,i,j)-U[i]-U[j]
            c[a]+=4*f**2/(K[i]*K[j])
    D=max(c.values())+40*c0**2
    assert D<F('.11134')**2 and 1-F('.11134')*radius>=beta
    assert F('.11134')*81<F('10.25')
    return dict(pure0=out(A[O],21,-1),combined=out(iv.sqrt(rr(D))),
                c0=out(c0),radius=out(radius),constant='.996',slope='.610')

def generate(records):
    # Bins of the two omitted gradient orders, whitened in the output by weight(i).
    B=[[] for _ in range(3)]+[[Counter() for _ in range(d+1)] for d in (3,4)]
    raw=Counter()
    small={}
    for W,size,p in records:
        d=len(W)-1
        if d<3:
            small[bytes(H.index[i] for i in W).hex()]=str(p)
            continue
        den=math.prod(H.hd.q[i] for i in W)
        for z in set(W):
            h=list(W)
            h.remove(z)
            h=tuple(h)
            val=size*math.factorial(d)*p*p/(den/H.hd.q[z]*mass.multi(h))
            raw[d]+=math.factorial(d)*val
            n=math.ceil(val*mass.scale/weight(z))
            for l,k,multiplicity in mass.hist(h):B[d][l][k]+=n*multiplicity
    check=H.read('density_hodge_second/bins')['P']['by']
    assert len(small)==65 and all(raw[d]==F(check[d]) for d in (3,4))
    return dict(p=small,B=[[[[list(k),v]for k,v in sorted(r.items())] for r in b] for b in B])
def source():
    for W,size in H.reps():
        yield W,size,H.slots(W)[0]
def cost(data):
    B=[[{}for _ in range(d+1)]for d in range(5)]
    M={}
    mean=F()
    for d in (3,4):
        for l,row in enumerate(data['B'][d]):
            for k,v in row:
                k=tuple(k)
                M[k]=mass.orbits(k)
                B[d][l][k]=F(v,12*mass.scale*M[k])
        sums=[sum(v*M[k]for k,v in a.items())for a in B[d]]
        assert len(set(sums))==1
        mean+=sums[0]*math.factorial(d)
    f=four.fourth(B,M)
    variance=sum(f[1:])
    sig=F(H.read('density_mark_center/mass_checked')['sigma'])
    residual=H.ur(mean+sig*H.ur(variance))
    A=F(H.read('density_hodge_product/checked')['Q'])
    F0=penalty(radius)
    infl=rr(residual)+(rr(A)+F0)/iv.sqrt(rr(alpha0))
    return dict(weighted_gamma2=out(mean),weighted_variance=out(variance),weighted_tail=out(residual),
                stabilization=out(F0),A=out(A),weighted_fisher=out(infl**2),kl=out(infl**2/2))
def report():
    data=json.loads((here/'bins.json').read_bytes())
    return dict(curvature=shape(data['p']),estimates=cost(data))
if __name__=='__main__':
    assert __debug__
    if '--full' in sys.argv:
        bins=generate(source())
        if '--write' in sys.argv:
            with (here/'bins.json').open('x',encoding='ascii')as f:json.dump(bins,f,separators=(',',':'))
        else:assert bins==json.loads((here/'bins.json').read_bytes())
    obj=report()
    print(json.dumps(obj,indent=2))
    path=here/'cubic.json'
    if '--write' in sys.argv:
        with path.open('x',encoding='ascii') as f:json.dump(obj,f,indent=2);f.write('\n')
    else:assert obj==json.loads(path.read_bytes())
