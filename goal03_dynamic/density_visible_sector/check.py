"""Rationally reproduce disjoint-sector upper bounds."""
from sector import *
from cross import projection
def exponent(x):
    assert x>0
    n=200
    s=t=F(1)
    for j in range(1,n+1):
        t*=x/j
        s+=t
    B=10**40
    hi=F(ceil(B/s),B)
    lo=F()if x>=n else F(B//(s+t*x/(n+1-x)),B)
    return lo,hi
def excess(a,x):
    w1=w2=F()
    for t in a:
        y=prod(t/(t-u) for u in a if u!=t)
        l,h=exponent(x/t)
        z=y*(h if y>0 else l)
        w1+=t*z;w2+=2*t*t*z
    assert min(w1,w2)>=0
    return w1,w2
def result(camera):
    L,e,s,ho,oo=geometry(camera)
    v,x,y=[(F('.0531'),6,4),(F('.0408'),3,2)][camera=='B']
    a=[10,x,y]
    G=schur(L,ho,a)
    C=24*root(s/v)+48*s/v
    assert C+10<=16 and max(e.values())<v
    rows={}
    D=D2=F()
    for k in L[:6]:
        z=row(L,G,k)
        d,d2=excess(z,up(v-e[k],20)-F(1,10**20))
        D+=d;D2+=d2
        assert e[k]==e[neg(k)]
        rows[str(k)]=dict(e=dec(e[k]),z=[dec(w)for w in z],excess=dec(d),excess2=dec(d2))
    tail=(max(16,12+C)*D+3*D2/v)/16
    u=v*sig**2+tail
    c,cinfo=projection(camera)
    static=(root(u+c)+root(F(load('density_prefix/tail')['tau2'])/3))**2
    return dict(v=dec(v),weights=a,rows=rows,square_op=dec(s),kurtosis=dec(10+C),tail=dec(tail),
                unseen=dec(u),cross=cinfo,cross_total=dec(c),projected_U=dec(u+c),static=dec(static))
def run():
    return {cam:result(cam)for cam in 'AB'}
if __name__=='__main__':
    ans=run()
    for name,rec in ans.items():print(name,{k:v for k,v in rec.items()if k!='rows'})
    f=here/'checked.json'
    if '--store'in sys.argv:
        with f.open('x')as g:json.dump(ans,g,indent=1);g.write('\n')
    else:assert json.loads(f.read_bytes())==ans
