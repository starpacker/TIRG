"""Second symbolic test with a linearly varying history, including the middle-frame normalization."""
from transport import *
def primitive(x):
    # Integral of w^j times exp(x*w/D), stored by its two endpoints.
    if not x:return lambda j: {0:F(1,j+1)}
    z=F(D,x)
    def get(j):
        c=Counter({x:z})
        if j:
            for a,y in get(j-1).items():c[a]-=j*z*y
        else:c[0]-=z
        return c
    return get
def meanlag(tag,row):
    kind,p,label=tag
    z=Counter()
    for (t,b,j),v in row.items():
        for l,w in ((j,p),(j+1,1)):
            for e,c in primitive(b)(l).items():z[t+e]+=v*w*c
    if kind=='middle':
        r=R(label)
        for a,c in integral(row).items():z[a]-=c*F(D,r)
        for a,c in integral(unweight(row,r)).items():z[a-r]+=c
    return z
def check():
    _,old=basis_table(True)
    s,data=collect(old)
    counts=conservation(old,s,data)
    z=defaultdict(Counter)
    for ar,sign in ((old,-1),(data,1)):
        for tag,row in ar.items():
            lab=tag[-1]
            for d,x in row.items():
                price=z[modes(lab),d]
                c=F(rate(lab,d),1000) if sign>0 else F(-1)
                for a,v in meanlag(tag,x).items():price[a]+=c*v
                if sign>0:
                    for a,v in integral(x).items():price[a]+=v/h
    for k,t in z.items():assert not any(t.values()),(k,enclose(t))
    assert len(z)==counts==56
    return dict(constant=counts,linear=len(z),arithmetic='rational exponential coefficients')
if __name__=='__main__':print(json.dumps(check(),indent=1))
