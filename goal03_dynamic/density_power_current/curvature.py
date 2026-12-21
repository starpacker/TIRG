"""A rigorously priced component of J'(0). The v wedge D remainder remains."""
from static import *
from math import ceil
def curl(name):
    i,_,j,_=words(name)
    a=Counter()
    for u in (i,122-i):
        for v in (j,122-j):
            z=c.ix.get(-c.w[u]-c.w[v],-1)
            if z<0:continue
            h=c.canon(bytes([u,v,z]))
            a[h]+=F(40000*(c.q[i]-c.q[j]),c.q[i]+c.q[j])
    return a
def down(x,d=8):
    n=x*10**d//1
    return ('-' if n<0 else '')+f'{abs(n)//10**d}.{abs(n)%10**d:0{d}d}'
def up(x,d=8):
    return down(F(ceil(x*10**d),10**d),d)
def charge(mat,name):
    energy=F(st.s.read('density_high/summary')['bands']['144']['energy'])
    q=curl(name)
    table={h:(x*st.grid//1,ceil(x*st.grid)) for h,x in q.items()}
    x=mat.solve(table)
    raw=[0]*len(mat.cols)
    for h,col in zip(mat.cols[1:],mat):
        for i,n in col:raw[i]+=x[h]*n
    lo,hi=F(raw[0],st.grid*c.B),F(raw[0],st.grid*c.B)
    r=F()
    for h,v in zip(mat.cols[1:],raw[1:]):
        a=q.get(h,0)+F(v,st.grid*c.B)
        r+=a*a*F(c.mul(h)*500**(len(h)+1),c.orbit(h)*c.rate(h)*prod(c.q[i]for i in h))
    high=st.r.high(x);h6=high[4,6]+high[5,6];h7=high[5,7]
    fee=st.root(energy*(r+h6*h6+h7*h7))
    assert lo>fee
    return dict(center=[down(lo),up(hi)],low=up(st.root(r)),six=up(h6),seven=up(h7),fee=up(fee),
                interval=[down(lo-fee),up(hi+fee)])
def report():
    mat=st.Matrix()
    assert curl('dc')==curl('de')
    return {k:charge(mat,k)for k in pairs[:4]}
if __name__=='__main__':
    val=report();print(json.dumps(val,indent=1))
    file=here/'curve.json'
    if file.exists():assert val==json.loads(file.read_bytes())
