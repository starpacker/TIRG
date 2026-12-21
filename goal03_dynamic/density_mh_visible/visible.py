"""Bound all visible martingale orders while keeping the accepted and rejected branches."""
from exact import *
import power as target
from price import cov,B,rt,up
from contextlib import redirect_stdout
import json,io
def fmt(x):
    n=10**21
    a=-(-x.numerator*n//x.denominator)
    return str(a//n)+'.'+str(a%n).zfill(21)
def revenue():
    with redirect_stdout(io.StringIO()):
        z,m,s=target.data()
    w=[]
    for j in range(16):
        w.append(z)
        z=target.step(z,target.better)
    old=target.q4price(False)
    c=6*B/7
    # Independent rational reconstruction of old totals and linear projection.
    t=F(0);L=F(0);E=F(0);H=F(0)
    for k in w:
        e,o=target.source(k,m,s,old)
        p=cov(m,s,k[2][1],k[4][2])
        t+=e+o;E+=e;L+=p;H+=p*(c*c/6)/(1-c*c/6)
    assert t==F(85243992404885831,500000000000000000000)
    result=dict(old={k:fmt(v)for k,v in dict(total=t,linear=L,even=E,odd_above_linear=H,higher=H+E,linear_norm=rt(L),higher_norm=rt(H+E)).items()})
    ratio=F('1.717')/F('.62632568')
    clip=4096*F('2.413e-7')/(F('.55')-F('.113344'))**2
    for kind in ('A','B'):
        a=zmuls(kind)
        slope=a[1]-m/ratio
        assert slope>0
        q2=2*slope*m+ratio*(a[2]-2*slope*a[1]+slope*slope)
        q4=ratio*a[4]
        std=rt(ratio*(a[4]-a[2]**2)+clip*a[2]**2)
        def one(z,min_e):
            l=cov(m,s,z[2][1],z[4][2])
            e=cov(q2,std,z[2][0],z[4][0])/2
            if min_e**2*(q2**2+std**2)>=z[4][0]*q2**2:
                e=min(e,(min_e*q2+std*rt(z[4][0]-min_e**2))/2)
            e4=e*c*c/12/(1-c*c/30)
            o=min(c*cov(q2,std,z[2][1],z[4][2]),rt(z[8][4]*q4**3,4),c*c*l)
            o3=o/6/(1-c*c/20)
            return [l,e,o3,e4]
        # Two variants: elementary T4 lower and separately warranted affine start.
        assert (1-F('.03138')/2-F('.00436')*F('4.168'))**2>F('.933')
        assert (1-rt(F('.000008548457')))**2>F('.9941')
        for tag,lower in (('',F('.933')),('_affine',F('.9941'))):
            data=[one(u,lower)for u in w]
            l,e,o3,e4=map(sum,zip(*data))
            assert l==L
            d=e+o3+e4
            result[kind+tag]={k:fmt(v)for k,v in dict(tangent=slope,E_q2=q2,sd_q2=std,E_q4=q4,linear=L,quadratic=e,odd3=o3,even4=e4,higher=d,higher_norm=rt(d),total=d+l,total_norm=rt(d+l)).items()}
            result[kind+tag].update(gaussian={str(n):str(v)for n,v in sorted(a.items())},terms=[[fmt(v)for v in t]for t in data])
    return result
if __name__=='__main__':
    r=revenue()
    for x,y in r.items():print(x,{k:v for k,v in y.items()if type(v)==str})
    out=here/'checked.json'
    if '--write'in sys.argv:
        with out.open('x')as fp:json.dump(r,fp,indent=1);fp.write('\n')
    else:assert json.loads(out.read_bytes())==r
