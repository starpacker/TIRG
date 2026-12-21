"""Treat the binary64 proposals and stored terminal table as exact dyadic rationals."""
from floor import *
from fractions import Fraction as F
from math import prod,isqrt
def ceilq(a):return -((-a)//1)
def dec(a):
    n=ceilq(a*10**30)
    assert n>=0
    return str(n//10**30)+'.'+str(n%10**30).zfill(30)
def upper(a):
    u=isqrt(a.numerator*10**80//a.denominator)
    return F(u+1,10**40)
def run(path,trial):
    st,M,coeff,data,info=inputs(path)
    c=st.c
    floor=json.loads((here/'floor.json').read_bytes())
    assert digest(trial)==floor['control'] and floor['source']==info['sha256']
    t=np.fromfile(trial,dtype=field)
    assert len(t)==len(M.cols)-1 and not t['a'].any() and not t['b'].any()
    u=[F(float(x))for x in t['z']]
    k=max(x.denominator for x in u)
    raw=[0]*len(M.cols)
    energy=[F()for _ in range(6)]
    assert set(data)<=set(map(packh,M.cols)) and set(coeff)<=set(M.cols) and M.cols[0]==b''
    def w(h):return F(c.mul(h)*500**len(h),c.orbit(h)*prod(c.q[i]for i in h))
    for a,h,v,row in zip(t,M.cols[1:],u,M,strict=True):
        assert int(a['tag'])==packh(h) and not k%v.denominator
        b=int(v*k)
        for i,e in row:raw[i]+=b*e
        energy[len(h)]+=v*v*w(h)*F(c.rate(h),500)
    sums=[F()for _ in range(6)]
    for a,h in zip(raw,M.cols,strict=True):
        x,y=coeff.get(h,(0,0))
        b=F(a,c.B*k)+F(data.get(packh(h),(0.,0.))[1])
        l,r=F(x,st.grid)+b,F(y,st.grid)+b
        assert r>=l
        if not h:
            constant=[dec(l-F(1,10**30)),dec(r)]
        else:sums[len(h)]+=max(l*l,r*r)*w(h)*F(500,c.rate(h))
    return dict(source=info['sha256'],control=floor['control'],constant=constant,
                negative=dec(upper(sum(sums))),orders=[dec(upper(x))for x in sums[1:]],
                gradients=[dec(upper(x))for x in energy[1:]])
if __name__=='__main__':print(json.dumps(run(*map(Path,sys.argv[1:3])),indent=1))
