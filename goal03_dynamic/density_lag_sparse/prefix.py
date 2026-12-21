from lagaction import *
def unpack(n,a):
    h=bytes((a>>(7*j))&127 for j in reversed(range(n-1)))
    return h+bytes([codes.index(-sum(codes[i]for i in h))])
def prefix(tables):
    sys.path.insert(0,str(here.parent/'density_extra_freq'))
    import project as p
    r=p.r
    h,g,l,a,w=r.low()
    one=list(p.raw1())
    assert len(one)==len(h)
    vals,_=r.small(h,l,a,w)
    src={v:(x,y,z,t)for v,x,y,z,t in zip(h,l,a,one,w)}
    # Keep weighted overlaps on an integer grid; use square comparisons.
    V=10**23
    sums=[0]*5
    err=[0]*5
    with r.native('witness.c')as api:
        r.setup(api,h,g,vals)
        api.probe.argtypes=[ct.c_void_p,ct.c_int]
        api.probe.restype=ct.c_int64
        for n in range(3,7):
            for label,rate,_,delta in tables[n].tolist():
                if not delta:continue
                u=unpack(n,label)
                assert r.c.rate(u)==rate and u==r.c.canon(u)
                lam=F(rate,500)
                d=r.metric(lam)
                er=0
                if n<=5:
                    x,y,j,ww=src[u]
                else:
                    v=F(500**6,prod(q[i]for i in u))
                    x=F(api.probe(u,6),r.T)*v
                    er=F(200,r.T)*v
                    ww=v*mult(u)/len(orbit(u))
                    j=y=F()
                # Includes 2k<g,U> in column 0 to price the omitted exact mean of Ly.
                vals=[x/d+2*r.k*y,0,(x/d if d<0 else 0),(x+(2*(1-r.eta)*lam-2*r.b)*y)/d,j/d]
                for i,v in enumerate(vals):
                    if v:
                        sign=1 if v*delta>0 else -1
                        sums[i]+=sign*r.isqrt((F(delta*V,G)**2*lam/ww*v**2)//1)
                        err[i]+=1
                    if er and (i in (0,3)or i==2 and d<0):
                        err[i]+=1+r.isqrt((F(delta*V,G)**2*lam/ww*(er/d)**2)//1)
    return dict(grid=V,sums=sums,errors=err)

if __name__=='__main__':
    dest=Path(sys.argv[1])
    print(json.dumps(prefix({n:np.fromfile(dest/f'rank{n}.bin',dtype)for n in range(3,7)})))
