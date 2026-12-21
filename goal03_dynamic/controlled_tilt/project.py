"""Reprice the projection on each block of the physical quadratic flow."""
from basis import *
from collections import Counter
from math import factorial as fac,prod,comb,isqrt,ceil
u=d.linear
S,o,K,q,neg,grid=u.S,u.o,u.K,u.q,u.neg,u.grid
@cache
def geom(key,kind):
    O=set(sensor.visible(key))
    assert len(O)==6 and o not in O
    if kind=='visible':return {k:F(k in O) for k in S}
    if kind=='hidden':return {k:F(k not in O) for k in S}
    assert kind=='weighted'
    return {k:F(k not in O)*63/(63+F('.66871')*K(k)) for k in S}

@cache
def matrix(key,kind,r,z,h):
    weights=geom(key,kind)
    active=[k for k in S if weights[k]]
    Y={k:[] for k in active}
    cols={i:[] for i in S}
    den={i:z+(u.lower(K(i),r//2) if i!=o else 0) for i in S}
    for k in active:
        for i,j in mom.pairs[k]:
            t=u.trim(weights[k]*4*mom.U(i,j)**2/den[i]/q(j))
            Y[k].append(t)
            cols[i].append(t)
    def side(rows):
        data=Counter(tuple(sorted(a)) for a in rows.values() if a)
        return tuple((v,(sum(t),max(t),tuple(Counter(t).items()))) for t,v in data.items())
    blk=side(Y),side(cols)
    raw=u.price_block(blk,h)[0]
    opts={}
    for j,val in raw.items():
        p=r-2
        t=(F(1,p)-F(1,j)-F(1,r))/(F(1,p)-F(1,r))
        if not 0<=t<=1:continue
        a=u.dir_moment(r,p,z)
        b=u.dir_moment(r,r,z)
        i,n=t.numerator,t.denominator
        opts[j]=val*up(a**i*b**(n-i),n)
    return min((x,j) for j,x in opts.items())

def visible(key,base):
    O=sensor.visible(key)
    weight={i:10**15 for i in u.N}
    table={i:[] for i in u.N}
    for i in u.N:
        for k in O:
            j=u.add(k,neg(i))
            if j in weight:
                table[i].append((j,u.trim(mom.U(i,j)**2/u.lower(K(i)*K(j),4))))
            else:table[i].append((i,F()))
    assert all(neg(O[j])==O[j+3] for j in range(3))
    # Schur test in the real six-slot directional space, with conjugate weights.
    def sq(i,b):
        row=[up(c)*b[j] for j,c in table[i]]
        return sum((row[t]+row[t+3])**2 for t in range(3))/2
    for _ in range(30):
        w={i:up(sq(i,weight)) for i in weight}
        a=max(w.values())
        weight={i:max(1,ceil(10**15*x/a)) for i,x in w.items()}
        assert all(v==weight[neg(i)] for i,v in weight.items())
    cap=up(max(sq(i,weight)/x**2 for i,x in weight.items()))
    mixed=2*max(abs(mom.U(o,i)) for i in O)*d.angles.mixed(8,0,1,0,1)
    quad=cap*up(sharp.B[8],4)+mixed
    p,b,c=map(F,base['diag'])
    return dict(upper=txt(p+b+min(c,quad)),old_quad=txt(c),new_quad=txt(quad),schur=txt(cap))

@cache
def gauss(key,kind):
    D=geom(key,kind)
    # Ordered whitened force kernels in the projected space.
    a=Counter()
    b=Counter()
    c=0
    n=0
    scale=10**12
    for k,w in D.items():
        if not w:continue
        row=[]
        for i,j in mom.pairs[k]:
            t=mom.U(i,j)
            x=w*t*t*scale**2/(q(i)*q(j))
            m=isqrt(x.numerator//x.denominator)*(1 if t>=0 else -1)
            row.append((grid[i],grid[j],m))
            n+=1
            b[i]+=4*m*m
            c+=2*m*m
        for i,j,t in row:
            for r,s,v in row:a[tuple(sorted((i,j,-r,-s)))]+=t*v
    var=sum(t*t*prod(fac(x) for x in Counter(word).values()) for word,t in a.items())
    z=[F(c,scale**2),0,up(F(sum(t*t for t in b.values()),scale**4)),0,up(F(var,24*scale**4))]
    val=u.hermite(z,3)
    err=u.hermite([0,0,up(n)/scale],6)
    return {p:up(val[p//2],p)+up(err[p],p) for p in [4,6]}

@cache
def quadratic(key,kind,p):
    D=geom(key,kind)
    Y=tuple(k for k in u.N if D[k])
    matrix={k:Counter() for k in Y}
    for k in Y:
        for i,j in mom.pairs[k]:
            if o in (i,j):continue
            h=u.add(i,neg(j))
            a=abs(mom.U(i,j))
            den=2*u.lower(K(i)*K(j),p)
            matrix[k][k]+=a*a*D[k]/den
            if h in matrix:matrix[k][h]+=a*abs(mom.U(i,neg(j)))*up(D[k]*D[h])/den
    unit=10**16
    table={k:{a:ceil(v*unit) for a,v in row.items()} for k,row in matrix.items()}
    x={k:1 for k in Y}
    for _ in range(40):
        y={k:sum(t*x[i] for i,t in row.items()) for k,row in table.items()}
        assert min(y.values())>0
        x={k:ceil(F(y[k]*unit,max(y.values()))) for k in Y}
    beta=max(F(sum(t*x[i] for i,t in row.items()),unit*x[k]) for k,row in table.items())
    alpha=max(abs(mom.U(i,neg(i)))/u.lower(K(i),p) for i in u.N)
    assert D[o]==1
    h=2*max(abs(mom.U(o,i))*up(D[i]) for i in Y)*d.angles.mixed(2*p,0,1,0,1)
    return up(alpha**2+beta)*up(sharp.B[2*p],p)+h

def block(key,kind):
    parts={}
    for p in (4,6):
        g=gauss(key,kind)[p]
        m,h=matrix(key,kind,p+2,F('.02'),18 if p==4 else 24)
        z=quadratic(key,kind,p)
        old=F(d.read('controlled_tilt/basis.json')[key][kind]['U'+str(p)])
        parts[str(p)]=dict(gauss=txt(g),linear=txt(m),quad=txt(z),h=h,upper=txt(min(old,g+m+z)))
    return parts

def run():
    install_tilt()
    ref=d.read('controlled_tilt/basis.json')
    return {k:dict(visible=visible(k,ref[k]['visible']),weighted=block(k,'weighted'),
                   hidden=block(k,'hidden')) for k in 'AB'}
if __name__=='__main__':print(json.dumps(run(),indent=1))
