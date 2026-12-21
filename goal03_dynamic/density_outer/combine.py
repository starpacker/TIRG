"""Combine the old signed residual with the 2440 selected coefficients and affine normalization."""
from affine import *
def system():
    b=F(h['b']);a=F(h['a'])-F(1,10**15);d=F(h['d']);p0=F(h['p'])
    q=1-F(h['eta'])
    c=F(read('density_outer/credit')['credit'])
    u=R*q-b+p0*p0/d
    v=a*p0/d
    w=a*a/d-b+q*(c-F('2.88'))
    s=(v+sqrt(v*v-u*w))/u
    assert u>0 and v>0 and w<0 and a>p0*s and s*u>=v and (u*s-2*v)*s+w>=0
    E=R*(s*s-F('.02'))+c
    def budget(k):
        t=(1+k)/q
        k0=t*(b-a*a/d)+F('2.88')
        k1=2*t*a*p0/d
        k2=t*(b-p0*p0/d)-R
        return p.quadratic(k0,k1,k2,s)
    return dict(constant=str(c),sigma=up(s),energy=up(E),budgets={str(i):up(budget(F(i,100)))for i in range(0,51,2)})
def old_residual(scratch,data):
    tab=read('density_reprice/cross')
    assert tab['grid']==amp and tab['dual_grid']==P and tab['column_grid']==Q
    fmt=Struct('=16s16sH')
    hist=Counter()
    seen=Counter()
    matched={}
    for i in range(128):
        for key,word,n in fmt.iter_unpack((scratch/('d'+str(i))).read_bytes()):
            z=int.from_bytes(word,'little',signed=True)
            f=1487*key[0]+sum(q[j-1]for j in key[1:]if j)
            assert f!=R*500
            hist[f]+=z*z;seen[f]+=1
            if key in data:
                assert key not in matched and data[key][2]==i and data[key][1]==n and data[key][3]*500==f
                matched[key]=z
    assert sorted([v,seen[v],hist[v]]for v in hist)==tab['histogram']
    L=sum(F(x*500,(R*500-a)*amp*amp)for a,x in hist.items() if a<R*500)
    H=sum(F(5000*x,amp*amp*(11*a-10*R*500))for a,x in hist.items() if a>R*500)
    err=ebound(H+L,tab['rows'])
    return matched,H-L,err,tab['dot']
def signed_cross(A,zs):
    uv=F()
    for key,z in zs.items():
        _,_,_,v,_,g,_,_,sign=A[key]
        d=v-R if v<R else F('1.1')*v-R
        x=F(z*sign,amp)/d
        uv+=x*F(rt(g)+int(x>0),P)
    return uv
def inner(x,y):return F(sum(a*b for a,b in zip(x,y)),Q*X**2)
def errs(c,y):
    return sqrt(F(sum((a*X-b*P)**2 for a,b in zip(c,y)),(P*Q*X)**2))
def add(x,y):return [a+b for a,b in zip(x,y)]
def output(space,scratch):
    data=rows()
    norm=system()
    zs,U0,ce0,c0=old_residual(scratch,data)
    direct=signed_cross(data,zs)
    ac=dot(data,columns(space,data))['new10']
    eff=Counter()
    for n in (9,10):eff.update(ac[n][1])
    U1=eff['low']+eff['high']
    ce1=ebound(eff['high']-eff['low'],len(data))
    c1=add(ac[9][0],ac[10][0])
    U2=F(1)/F('2.88')
    ce2=ebound(U2,1);c2=empty(space)
    x0=read('density_reprice/solution')
    xs=read('density_outer/solution')
    j=list(plans()).index('new10')*2
    x1=add(xs[j],xs[j+1])
    x2=read('density_outer/empty')
    y0,y1,y2=exact_mv(space,[x0,x1,x2])
    assert inner(x0,y1)==inner(x1,y0) and inner(x2,y1)==inner(x1,y2) and inner(x2,y0)==inner(x0,y2)
    defect0=F(read('density_reprice/checked')['amplitude_error'])
    defect1=F(norm['sigma'])*sqrt(eff['err'])
    Y=F(norm['budgets']['10'])
    def case(x,y,c,U,ce,defect):
        J=U+inner(x,y)
        K=inner(x,y2)
        L=U2+inner(x2,y2)
        base=errs(c,y)+ce
        b0=errs(c2,y2)+ce2
        rad=sqrt((J-K*K/L)/(Y-1/L))/L
        def price(a):
            Q0=inner(x,y)-2*a*K+a*a*inner(x2,y2)
            return sqrt(Y*(U+a*a*U2+upper(Q0,base+abs(a)*b0)))+defect
        def ends(sign):
            a=(10**14*(K/L+sign*rad)//1)/F(10**14)
            return a-sign*price(a),a
        lower,s1=ends(1)
        high,s2=ends(-1)
        return dict(raw=up(U),quad=up(inner(x,y)),cross=up(K),err=up(base),defect=up(defect),
            ordinary=up(price(F())),a_lower=up(s1),a_upper=up(s2),lower='-'+up(-lower),upper=up(high))
    a=case(x0,y0,c0,U0,ce0,defect0)
    b=case(x1,y1,c1,U1,ce1,defect1)
    total=case(add(x0,x1),add(y0,y1),add(c0,c1),U0+U1+2*direct,ce0+ce1,defect0+defect1)
    return dict(unit='1e-6',normalization=norm,metric=up(Y),coincident=len(zs),direct_cross=up(direct),
                inverse_cross=up(inner(x0,y1)),old=a,selected=b,combined=total)
if __name__=='__main__':
    result=output(Path(sys.argv[1]),Path(sys.argv[2]))
    print(json.dumps(result,indent=1))
    if '--write'in sys.argv:
        with (here/'combined.json').open('x',encoding='ascii')as f:json.dump(result,f,indent=1);f.write('\n')
    else:assert result==read('density_outer/combined')
