"""Bound the hidden axis and the nonzero modes at the same prefix."""
from gram import *
from clock import source,val,iv
@cache
def states():
    with contextlib.redirect_stdout(io.StringIO()):z,_,_=source.data()
    table=[]
    for i in range(15):
        power={}
        for n in (2,4,8):
            allm,a=val(n,z)
            d=z[n][n//2]
            power[n]=(a,allm[-1],d,allm[0])
        table.append(power)
        z=source.step(z,source.better)
    return table
@cache
def costs(n,zet):
    # Return costs of the common clock and a signed zero-mean polynomial.
    foravg=[]
    for t in states():
        a,b=t[n][:2]
        c,d=t[2*n][2:]
        foravg.append((rt(a+zet*(b-a),n//2),rt(c+zet*(d-c),n)))
    return foravg
def direction(w,n):
    y=list(w)
    if n==2:
        for k,r in zip((10,19,46),(3,6,12)):
            y[K.index(k)]*=F(r-1,r)
    return tuple(y)
def corrected(w,n,camera):
    return lengths('*' if n==2 else camera,direction(w,n))
def vel(u,n,zet):
    a,v,e=u
    r=v if n==2 else e
    return [a*x+r*y for x,y in costs(n,zet)]
def free(n,initial,zero=True):
    z=F(13,28)
    a=corrected((F(1),)+(F(0),)*8,n,'*')
    pure=(F(1),F(0),F(0))
    if not zero:a=pure
    x=[min(c,d)for c,d in zip(vel(a,n,z),vel(pure,n,z))]
    y=[min(c,d)for c,d in zip(vel(a,n,F(0)),vel(pure,n,F(0)))]
    r=initial
    out=r*r
    d=F(1)-F('2.858')/1000
    for h,q in zip(x,y):
        h=rt(h/500);q=min(h,rt(q/500))
        # Moment dual tangent as a function of u^n, u=||I b||_n.
        # Majorant of each u^(n-k), k>=2, tangent at u=r.
        slope=(d**n-1)*r**n
        high=(d*r)**(n-1)*F(n,2)*(h+q)
        tail=F()
        for k in range(2,n+1):
            v=comb(n,k)*(d*r)**(n-k)*h**k
            slope+=F(n-k,n)*v
            tail+=v
        sl=(n-1)*(d*r)**(n-1)*h
        # Combine the capped and uncapped first-order terms, choose slope closest to zero.
        lam=min(F(1),max(F(0),-slope/sl))
        upper=(d*r)**n+tail+high+F(n,2)*lam*(d*r)**(n-1)*(h-q)+max(0,-slope-lam*sl)
        r=rt(upper,n)
        out+=r*r
    return out
def shifted(w,n,camera):
    z=F(4,7) if n==2 else F(19,28)
    prices=[]
    for i in range(1,16):
        combw=tuple(v*(1-a**(2*i))/(1-a*a) for v,a in zip(w,damp))
        u=corrected((F(),*combw),n,camera)
        y=vel(u,n,z)
        prices.append(sum(y[:i])/500)
    return sum(prices)
def main():
    assert __debug__
    _,init=start()
    data={}
    for n,key in [(2,'U'),(4,'V')]:
        zz=free(n,init[n])
        big=free(n,init[n],False)
        a=data[key]={'zero':fmt(zz),'all':fmt(big)}
        upper=F()
        for name in (['*'] if n==2 else ['A','B']):
            b=a[name]={}
            for i,r in enumerate([F(0),F(1,16),F(1)]):
                w=tuple(1-r+24*x for x in axis)
                b[['joint','shared','axis24'][i]]=fmt(shifted(w,n,name))
            b['flat']=fmt(shifted((F(1),)*8,n,name))
            upper=max(upper,min(F(b['joint'])+F(a['zero'])/16,F(b['shared'])+F(a['all'])/16))
            print(key,name,b,flush=True)
        a['both']=fmt(upper)
        assert upper<F('.00039153' if n==2 else '.00163819')
    f=Path(__file__).resolve().parent/'checked.json'
    if '--store' in sys.argv:
        with f.open('x') as fp:json.dump(data,fp,indent=1);fp.write('\n')
    else:assert data==json.loads(f.read_bytes())
    print(json.dumps(data,indent=1))
if __name__=='__main__':main()
