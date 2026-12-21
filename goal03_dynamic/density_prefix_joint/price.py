"""Joint kinetic/tail bound, exact rational arithmetic. No optimizer is called."""
from moments import read,fmt,F,ur,here,center,json,sys,comb
sys.path.insert(0,str(here.parent/'density_prefix_cut'))
from rates import baseline
a=F('.030')
ratio=F('.83')
T=F('.016')
c=ratio*T/4
L=F('1.6')
M=F(95)
slope=F('2.8')
d=F('.00651')
e=F('.000724')
v=F('.0745')
k=F('.102')
step=4096
def posterior():
    # h_a(x) <= ratio * x atanh x, including end limits.
    # The positive series floor through x^12 suffices. Lower bound the convex
    # polynomial by a mesh of intervals, increasing positive and negative parts.
    D=4096
    gap=min(a-F(i+1,D)+ratio*(1-a)*sum(F(i,D)**j/(2*j-1)for j in range(1,7))for i in range(D))
    assert gap>0
    # log(2) = 2 atanh(1/3)
    log2=F('.694')
    assert 2*(F(1,3)+F(1,3**3*3)+F(1,3**5*5)/(1-F(1,9)))<log2
    l=ur(a)-F(1,10**24)
    assert 0<l and l*l<=a
    js=(1-(2*l*a/3-a*a/4)/log2)/(1-a)
    return js,gap
def sep(t,m,eta):
    # Eliminate the residual, then split the explicit U and xi terms.
    assert 0<=t<slope
    q=slope*t/(slope-t)
    b=q*(1+eta)
    r=q*(1+1/eta)/4
    # b w - d w² - e |w|³ is maximized at w>=0. Round maximizer up.
    u=(ur(d*d+3*e*b)-d)/(3*e)
    assert u>=0
    return b*m+u*u*(d+2*e*u)+max(0,r-v)**2/(4*k)
def split(pos):
    # rational separation parameter. Its quality only affects tightness.
    hi=2000000;lo=0
    while hi-lo>1:
        t=(hi+lo)//2
        if F(t,10**6)**10>=pos**7:hi=t
        else:lo=t
    return F('.045')+F('.12')*hi/10**6
def slopes(m):
    assert 1+c*M>=2*c*(M+L)
    line=1+c*M
    edge=sep(line,m,split(F(2)))-M-(1-c*M)*L
    middle=F(-100)
    for i in range(step+1):
        f=F(i,step)
        u=(L+M)*f
        gap=sep(2*c*u,m,split(f))-c*(u*u+L*L)
        if gap>middle:middle=gap
    pad=c*((L+M)/step)**2/4
    return dict(edge=edge,mesh=middle,pad=pad,C=max(0,edge,middle+pad))
def combined():
    data=read('density_prefix_joint/moments')
    old=read('density_prefix/tail')
    f=read('density_prefix/flux')
    assert data['U']['centroid']==f['mean']
    m=F(f['mean'])
    J,margin=posterior()
    marks=slopes(m)
    mean=m+center()*ur(F(f['var']))
    base=baseline(a,L,T)*min(F(1),mean/L)
    items=dict(heat=base,intercept=marks['C'],centered2=d*F(old['delta']),
        centered3=e*F(data['U']['third']),explicit2=v*F(old['tau2']),
        explicit4=k*F(data['xi']['mu4']),residual=slope*F(old['tau2'])/4)
    fees=sum(items.values())
    source=read('density_movie_sector/result')['stationary']
    table={}
    for camera,obj in source.items():
        R=F(obj['four_JS_rate'])
        main=T*R*J
        price=main+T*fees
        assert price<F(obj['stationary'][1])
        table[camera]=dict(four_JS_rate=obj['four_JS_rate'],main=fmt(main),
                           tail=fmt(T*fees),upper=fmt(price))
    return dict(a=fmt(a),posterior_ratio=fmt(ratio),ratio_slack_floor=fmt(margin-F(1,10**18)),
                JS_coefficient=fmt(J),energy_mean=fmt(mean),
                separation={kk:str(z) for kk,z in marks.items() if kk!='C'},
                expenses={kk:fmt(z) for kk,z in items.items()},
                tail_rate=fmt(fees),price=table)
if __name__=='__main__':
    assert __debug__
    y=combined();print(json.dumps(y,indent=1));p=here/'checked.json'
    if '--store' in sys.argv:
        with p.open('x')as f:json.dump(y,f,indent=1);f.write('\n')
    else:assert y==json.loads(p.read_bytes())
