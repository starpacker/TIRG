"""Physical short-time off-zero sensitivity. Supremum over lags up to the table entry."""
from field import *
from itertools import permutations, product as cartesian
force=read('grad_y/field.json')
orbit=read('orbit_new/account.json')
V=read('orbit_new/repriced.json')
alpha=F('.00781')
assert alpha>=F('.02')**2*F(35512,455)/4
assert ns=={9:6,18:12,45:24}
L=F('.016')
orders=range(6,15,2)
U=[F(t) for t in V['U_analytic']]
legs=V['leg6_analytic']
dr=orbit['Dminus2']
label={9:'a',18:'d',45:'c'}

@cache
def y(p):
    if p==0:return F(1)
    opts=[normal(p)+S0[p]]
    if p<=14:opts.append(up(U[p//2],p))
    return min(opts)

@cache
def radial(p):
    # (E ||X||^p)^(1/p) by the real Gaussian + the new coupling.
    z=up((normal(p)+b)**2+volume(p)**2)+S0[p]
    return z

@cache
def gradient(p):
    a=up((F(81)/F('83.974'))**(p//2)*prod(122+2*i for i in range(p//2)),p)
    return a+sqrtT[p]

@cache
def weighted(k,n,extra=''):
    vals=[]
    for p in orders:
        X=F(force[str(k)][str(p)]['norm'])
        s=F(1,6)-F(1,p)
        if extra:
            for a in pows:
                if s<F(1,a):continue
                g=radial(a) if extra=='R' else gradient(a)
                if not n:vals.append(X*g);continue
                left=s-F(1,a)
                if left<=0:continue
                h=2*ceil(n/(6*left))
                if h<=28:vals.append(X*g*up(y(h)**n,3))
        elif n:
            if not s:continue
            h=2*ceil(n/(6*s))
            if h<=28:vals.append(X*up(y(h)**n,3))
        else:vals.append(X)
    return min(vals,default=None)

@cache
def pos_exp(x):
    assert x>=0
    return sum(x**i/fac(i) for i in range(100))
@cache
def neg_exp(x):
    assert x>=0
    return round_up(1/pos_exp(x))
@cache
def E(x):
    assert x>=0 and x<F(1)
    return round_up(pos_exp(x)+2*x**100/fac(100))


@cache
def slope(k,n,h):
    full=weighted(0,n)
    raw=weighted(k,n)
    r=weighted(0,n,'R')
    g=weighted(0,n,'A')
    angular=up(F(1,4*ns[k]),6)
    all_rows=angular*full
    if r is not None and g is not None:
        energy=raw+up(h)*r/2+F('.02')*up(k)*h*g
        all_rows=min(all_rows,energy)
    options=[]
    for cap in range(500,1101,25):
        normal_price=E((alpha*cap-1)*h)*all_rows
        # bad cell: use the all-shell source; Holder (14,14,42).
        exponent=((F('.3')-14*alpha*h)*cap-F('95.324'))/14
        overflow=neg_exp(exponent)*F(force['0']['14']['norm'])*up(y(14*n)**n,3)
        options.append((normal_price+angular*overflow,cap,normal_price,angular*overflow))
    z,cap,main,tail=min(options)
    return z,dict(slope=show(z),good=show(main),tail=show(tail),A_cut=cap)


def advance(order,tab,h):
    return sum(comb(order,j)*h**(order-j)*F(tab[j])*prod(F('30.41')+4*i for i in range(j,order))
               for j in range(order+1))

@cache
def product(i,j,k,l,h):
    # Each physical lag is no greater than h.
    v=dr[label[i]]
    opts=[]
    for a,r,t,n in cartesian(range(4),range(5),range(5),range(3)):
        if 3*a+r+t+n!=15:continue
        z=slope(j,n,h)[0]
        cost=(6*z*up(advance(a,v,h))*up(advance(r,legs[str(k)],h),6)
              *up(advance(t,legs[str(l)],h),6))
        opts.append((cost,[a,r,t,n]))
    price,orders=min(opts)
    return dict(slope=show(price),orders=orders)


def run():
    details=[]
    for h in [F(1,1000),F(1,500),F(1,250),F(2,250),F(3,250),L]:
        slopes={k:[slope(k,n,h)[1] for n in range(3)] for k in ks}
        costs={label[i]+label[j]:product(i,j,k,l,h)
               for i,j,k,l in sorted(set(permutations((9,18,18,45)))) if k<=l}
        details.append(dict(max_lag=str(h),J_slope=slopes,history_slope=costs))
    return details

if __name__=='__main__':print(json.dumps(run(),indent=1))
