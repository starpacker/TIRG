"""Proved innovation budgets. Initial a and sum Zi under passive window."""
import verify as V
from terminal import budget
from contrast import R,iv,sq
from contrast import a,dstar,D,t,tv,c
from pathlib import Path
def cost(row):
    v,e,k,u,w,*prices=row
    L,g=R(u)/10**6,R(w)/10**6
    assert L>1 and g>1
    _,initial,stages,charge=V.make([v,e,0,*prices])
    d=R(k)/100
    h=V.up(L+g*(V.cosh(d/2)-1))
    f=V.up(g*V.sinh(d/2))
    vmax=0
    for j in range(V.N):
        p,q=initial
        for x,y,b,m in stages:
            p=V.step(p,j,x,b,initial[0]);q=V.step(q,j,y,m,initial[1])
        vmax=max(vmax,h*p,f*q)
    return k,charge*vmax/(V.S*V.S),L/(L-1),g/(g-1)
def price():
    n=sq((V.E+V.Fo)*(iv.exp(48*D/32)-1)/(iv.exp(D/32)-1))
    print('pre48 L2 outward',n.b)
    assert n<R('.016847785')
    data=Path(__file__).with_name('split.tsv').read_text().splitlines()
    assert len(data)==99
    bounds=[('.000288270472','3.584239756','1.199707190','.004','.02434868','.0000370536'),
            ('.000269578570','6.746598014','1.193446685','.0018','.02532522','.0000400854'),
            ('.000319889308','2.293562329','1.217769371','.008','.02201487','.0000302909')]
    cols=list(zip(*[[int(k) for k in r.split()] for r in data]))
    assert len(cols)==3
    for row,bound in zip(cols,bounds):
        k,C,A,B=cost(row)
        assert k==26
        tv2=budget(k/100)
        fee=(iv.exp(t)-iv.exp(-R('1.37')))*(tv+tv2)
        Y=(dstar/a-fee)*2/c
        C0,A0,B0,al,be,du=map(R,bound)
        assert C<C0 and A<A0 and B<B0 and tv2<R('8.609443e-6')
        assert C0+A0*al**2+B0*max(16*du,be**2)<(dstar/a-(iv.exp(t)-iv.exp(-R('1.37')))*(tv+R('8.609443e-6')))*2/c
        print('suffix cap',k,'TV_extra',tv2.b,'budget squared',Y.a)
        print('cost C+A alpha^2+B beta^2',C.b,A.b,B.b)
        for l in ('.0018','.004','.008'):
            beta2=(Y-C-A*R(l)**2)/B
            print('alpha',l,'allowed beta',sq(beta2).a,'per step',(beta2/16).a)
        z=C+A*R('.004')**2+B*R('.020')**2
        print('illustrative common support .004,.020',(a*(c/2*z+fee)).b)
if __name__=='__main__':
    assert __debug__
    price()
