"""Joint fourth moment in the true camera derivative, including hidden input mass."""
from basis import *
from math import prod,comb,factorial as fac
from itertools import product
from collections import Counter
u=d.linear
o,K,q=d.o,d.K,d.q

def rates(mu,den):
    rows={k:[] for k in mu}
    cols={i:[] for i in u.N}
    for k,m in mu.items():
        for j,i in mom.pairs[k]:
            if i==o:continue
            x=u.trim(m/q(j)/(u.lower(K(i),den) if den else 1))
            rows[k].append(x)
            cols[i].append(x)
    def side(a):
        c=Counter(tuple(sorted(values)) for values in a.values())
        return tuple((n,(sum(x),max(x),tuple(Counter(x).items()))) for x,n in c.items())
    return u.price_block((side(rows),side(cols)),18)[0]

def run1(key):
    old=d.read('controlled_tilt/basis.json')[key]['sensor']
    geom=F(d.read('sensor_row/price.json')[key]['geom'])
    terms,mu,a=sensor.geometry(key)
    D=sensor.diag_g(terms,geom)
    tab={r:rates(mu,r) for r in [0,3]}
    c=sensor.adaptive(mu)
    def price(W,i,j,l,m,h,r,x):
        # Terms d^i w^(j+l) v^(l/2) (d w)^m w^(2h), with v=K-average.
        A=i+m;B=j+l+m+2*h
        H=l+(F(j,r) if r else 0)
        n=A+B
        opts=[]
        for den in range(max(4,n+n%2),15,2):
            if j*F(1,x)+F(n,den)>1:continue
            y=F(1)-F(n,den)-F(j,x)
            if i:
                if y<=0:continue
                s=next((z for z in range(2,49,2) if F(i,z)<=y),None)
                if s is None:continue
                z=D(s)**i
            else:z=1
            opts.append(z*d.angles.displacement(A,B,den,H))
        if opts:return min(opts)*W**j
    out=F()
    for i,j,l,m in product(range(5),repeat=4):
        h=4-i-j-l-m
        if h<0:continue
        opts=[]
        for r,row in tab.items():
            for x,W in row.items():
                v=price(W,i,j,l,m,h,r,x)
                if v is not None:opts.append(v)
                if not j:break
            if not j:break
        assert opts,(i,j,l,m,h)
        out+=min(opts)*a**l*geom**(m+h)*(c/2)**h*(24//prod(fac(n) for n in (i,j,l,m,h)))
    g=F(old['terms'][0])
    full=g+up(out,4)
    return dict(upper=txt(min(F(old['upper']),full)),gauss=txt(g),other=txt(up(out,4)),
                matrices={r:{x:txt(y) for x,y in row.items()} for r,row in tab.items()})

if __name__=='__main__':
    install_tilt()
    print(json.dumps({key:run1(key) for key in 'AB'},indent=1))
