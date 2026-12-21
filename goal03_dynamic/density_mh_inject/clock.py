"""Directed injection cost. The tracked clock layers are evaluated once per prefix."""
from launch import *
import power as source
import price
from mpmath import iv
iv.dps=50
B=F(11,640)
assert B==source.B
def val(n,z):
    # n even, layer ell on the expression for the injected kappa^n
    d=n//2
    layers=[source.better(z,n,j)for j in range(d+1)]
    mat,tail=source.series(n)
    w=source.S
    def A(j,l):return (F(layers[j][min(l,len(layers[j]))-1],w*w) if l else z[n][j])
    out=[]
    for e in range(d+1):
        t=A(d,e)
        for k,g in enumerate(mat,1):
            t+=sum(F(b,w)*A(j,e+k)for j,b in enumerate(g[d]))
        t+=tail*max(A(j,e) for j in range(d+1))
        out.append(source.up(B**e*t))
    return out,B**d*A(d,d)
@cache
def rows():
    assert iv.exp(iv.mpf('.54'))<iv.mpf('2.74')*iv.mpf('.62632568')
    assert F('.01719')>B+B**3/(6*(1-B**2/20))
    assert F('1.000148')>1+B**2/(2*(1-B**2/12))
    with contextlib.redirect_stdout(io.StringIO()):
        z,_,_=source.data()
    data=[]
    for i in range(16):
        r={};o={}
        for n in (2,4,6,8,10):r[n],o[n]=val(n,z)
        r['odd']=o
        c,s=F('1.000148'),F('.01719')
        r['mean']=c*z[2][1]+s*z[2][0]
        r['sd']=rt(c*c*z[4][2]+2*c*s*z[4][1]+s*s*z[4][0])
        r['old2']=c*price.charge(z,2,1)+s*price.charge(z,2,0)
        data.append(r)
        z=source.step(z,source.better)
    return data
def gross(init,refine):
    t=rows()
    values={}
    for n in (2,4,6):
        r=init[n]
        total=F()
        for z in t:
            total+=r*r
            a=z[n][-1] if n!=2 or refine else z['old2']
            h=rt(F(1,500))*rt(a,n)
            if refine:
                tilt=rt(F(1,500))*rt(z['odd'][n],n)
                assert h>=tilt
                r=rt((r+h)**n-F(n,2)*(h-tilt)*r**(n-1),n)
            else:r+=h
        values[n]=total
    return values
if __name__=='__main__':
    old,new=start()
    print('norms',*(list(map(float,gross(init,s).values()))for init,s in ((old,False),(new,True))))
