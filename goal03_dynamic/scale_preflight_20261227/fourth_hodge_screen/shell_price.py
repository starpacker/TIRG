"""Shell-separated action upper, with optimal within-shell subset-momentum transfer."""
from pathlib import Path
import sys,json,time
from fractions import Fraction as F
from math import comb,factorial as fac,ceil
from collections import Counter
here=Path(__file__).resolve().parent
ROOT=Path('/tmp/tirg-active/goal03_dynamic');sys.path[:0]=[str(here.parent/'visible_stein_third'),str(ROOT/'density_hodge_second')]
from conditional_lift import fh,hd,S,O,multi,wc,total,combinations
import four,mass
from forms import fmt,ur
U=10**45
def generate_G():
    B=[[[Counter()for _ in range(d+1)]for d in range(5)]for _ in range(10)]
    for W,size in fh.reps():
        d=len(W)-1;k=fh.neg(W[0]);H=W[1:]
        C=(hd.e0 if k==O else F()) if d==0 else hd.e1 if d==1 else hd.g(k,*H) if d==2 else F(-1,6) if d==3 else F()
        p=C+fh.P(k,H)+S[W]
        for j in set(W):
            R=list(W);R.remove(j);R=tuple(R);coef=p*fac(d)/multi(R)
            v=ceil(U*size*coef*coef*wc(R)/fac(d))
            sh=sum(x*x for x in j)
            for l in range(d+1):
                for A in combinations(R,l):B[sh][d][l][mass.label(total(A))]+=v
    return B
def fromG(B):return [[{p:F(z,U*mass.orbits(p)*comb(d,l))for p,z in a.items()}for l,a in enumerate(n)]for d,n in enumerate(B)]
def fromT(B):return [[{tuple(p):F(z,(1<<104)*n*comb(d,l))for p,z,n in a}for l,a in enumerate(level)]for d,level in enumerate(B)]
def sqrtmass(B):return [ur(fac(d)*a[0].get((0,0,0),0))for d,a in enumerate(B)]
def sqsum(z):return sum(x*x for x in z)
def price(T,G,N):
    tp=four.transfer(G,sqrtmass(T));gp=four.transfer(T,sqrtmass(G))
    z=min(sqsum(tp),sqsum(gp))
    q1=four.transfer(G,four.transfer(G,[ur(x)for x in four.fourth(T,N)]))
    q2=four.transfer(T,four.transfer(T,[ur(x)for x in four.fourth(G,N)]))
    q3=four.transfer(G,four.transfer(T,[min(a,b)for a,b in zip(tp,gp)]))
    q4=four.transfer(T,four.transfer(G,[min(a,b)for a,b in zip(tp,gp)]))
    z4=min(sqsum(q)for q in (q1,q2,q3,q4))
    sig=F('.4251917227372341'); mu2=z+sig*ur(z4-z*z)if z*z*(1+sig*sig)<=z4 else ur((1+sig*sig)*z4)
    return ur(mu2),z,z4
def main():
    BC=generate_G();G=[fromG(b)for b in BC]
    print('G prepared',flush=True)
    X=json.load(open(here/'shells_rank5.json'));Y=json.load(open(here/'shells_rank6.json'))
    T=[fromT([[[] for _ in range(d+1)]for d in range(4)]+[x,y])for x,y in zip(X,Y)]
    out=[]
    for sh,(t,g) in enumerate(zip(T,G)):
        N={p:mass.orbits(p)for b in (t,g)for l in b for a in l for p in a}
        z,z2,z4=price(t,g,N)
        out.append(dict(shell=sh,T_gamma2=fmt(sqsum(sqrtmass(t)),24),G_gamma2=fmt(sqsum(sqrtmass(g)),24),action_muL2=fmt(z,24),action_gamma2=fmt(z2,24),action_gamma4=fmt(z4,24)))
        print(out[-1],flush=True)
    total=sum(F(x['action_muL2'])+F(1,10**24)for x in out)
    old=json.load(open(here/'partial_score_price.json'))
    result=dict(scope='shell split weighted tensor product majorant, no signed coefficient contraction',shells=out,muL2=fmt(total),radius=fmt((total+F(old['Rlow_plus_P']['muL2']))/2),old_e_upper=old['old_e_upper'])
    (here/'shell_price.json').write_text(json.dumps(result,indent=2)+'\n');print(result,flush=True)
if __name__=='__main__':main()
