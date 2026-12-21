"""Positive rational error budget for rare.h, assuming admissible input centers.
Reuse the 13^3 basis constants and floating-point hypotheses in ROUND.md.
"""
from pathlib import Path
from fractions import Fraction as F
import json,sys
p=F('1e-12')
def variance(U,U8,V,Z):
    return F('.022361')*(F('.0005')*(6724+41*F('22.85')*U**2+F('11.75')*U*V+
            F(5,12)*F('11.10')*F('11.75')*U8**4)+F('.25')*F('11.75')*Z**2+
            F('.5')*F('11.10')*F('.084')*U*Z)
def crude(x,y,q,z):
    # The noise L4 norms all are 1-Lipschitz, each < argument + offset.
    # Use these envelopes for positive derivative propagation as well.
    c,D,t,h,B,C=map(F,['3.331','5.21','.084','.001','.246','12.99'])
    d=h*(q+c*x**3/6);e=h*(z+c*c*x**3/6);s=x+e
    P=F('.4')*F('.022361')*(4*F('1.858')+F('.5')*F('11.75')*x*x)
    m1=(D*e**3+3*B*4*d+t*c*(3*x*(e*e+B)+2*e*(e*e+3*B)))/12
    m2=F('.5')*h*h*(F('1.858')*82*q+6724*c*x**3/6)
    m3=h/12*82*c*(e*(s*s+s*x+x*x)+3*B*s+t*x**3)
    m4=h/4*(D*(e*(x+s)*z+B*q+(s*s+B)*82*c*d)+8*C*s+t*c*x*x*z)
    m5=h/24*(F('11.75')*((s*s+B)*c*(s**3+3*B*s)+c*x**5+F('.012')*123*s*(s*s+B))+F('.000024')*4*7009*s)
    return P+F('.192')*y+m1+m2+m3+m4+m5+variance(s+1,s+1,z+c*82*d+40,e+1)
def upper(x):
    return -(-x.numerator//x.denominator)
def run():
    # crude bound for x4>1501
    HUGE=crude(F(21),F(7),F(151),F(505))
    assert HUGE<10**6
    # .3*36.1 - 1501/24 < -51, exp(-51)<1e-21
    assert sum(F(51)**j/F(__import__('math').factorial(j)) for j in range(80))>10**21
    x,y,q,z=F('6.3'),F('6.01'),F(151),F(505)
    s=crude(x,y,q,z)
    c=crude(x+3*p,y+p,q+5*p,z+80*p)
    assert s<1000 and (c-s)/p+c<10000
    # narrow error table in units of p
    e={}
    def put(name,exact,cap):
        assert exact<cap,(name,float(exact),cap)
        e[name]=upper(exact)
        return F(cap)
    fx=F('.18');f4=3;fx2=F(16);fx3=F(1020)
    assert F('.02')+F('.025')*y<fx
    assert 2*44*fx+F('.001')*40<fx2
    assert 3*43**2*fx+F('.001')*1700<fx3
    l4=put("fourth_sum",4*F('6.3')**3*3,3100)
    logw=put("exponent",l4/24+1,132)
    G=put("G",2+(fx3+F('.025')*1700)/6+1,181)
    m=F('.4')
    assert F('.02')+F('.001')*G+F('.001')*7+F('.025')*7<m
    Qm=put("Qm",82*m+F('.026')*180,38)
    t=put("t",2*47*m+F('.001')*55,38)
    u=put("u",3*47**2*m+m+F('.001')*2500,2700)
    v=put("v",u+F('.051')*2500,2850)
    k2=put("K2t",123*(t+F('.051')*55),5100)
    k3=put("K3m",7009*(m+F('.026')*7),4100)
    dx=put("dx",(u+3*(43**2*m+47*fx2)+2*fx3)/12+F('.00025')*(3300*fx2+43**2*(G+F('.025')*290))+F('.04')*3000,1400)
    dz=put("dz",F('.00025')*(47**2*Qm+2000*t+26*m)+(2*u+3*(2210*fx+43*t)+fx3)/12+F('.001')/24*(28000*t+2210*v+F('.012')*(272000*m+47*k2)+F('.000024')*k3)+F('.04')*3000,1650)
    mu=put("sqrt_mu",4*(dx+dz+F('.0005')*82*(G+Qm)+F('.001')/12*82*v+10)+F('.2')*26000,19000)
    # sqrt(p2), lower denominator 2*1.858
    pp=put("p2root",F('.5')*F('11.1')*2*F('6.3')*3+15*(F('1.858')*1+F('.25')*l4)/3+50,4500)
    var=variance(F(48),F(48),F(2050),F(6))
    growth=variance(48+25*p,48+25*p,2050+2200*p,6+35*p)
    gr=put("variance_fee",(growth-var)/p+var,12000)
    b=put("narrow",mu+F('.01')*pp+gr+100,32000)
    # The weight is normal on this region. Absorb its relative error
    # through padding a,b before raising to 1.2.
    assert (b+140*30000)*p<F('.00001')
    return {'crude_large_upper':upper(HUGE),'crude_local_upper':upper(s),
            'crude_local_error_e12':upper((c-s)/p+c),'narrow_errors_e12':e,
            'narrow_max':30000,'log_weight_error_e12':132,'inflation':'0.00001'}
if __name__=='__main__':
    rows=run();print(json.dumps(rows,indent=1))
    if '--save' in sys.argv:
        path=Path(__file__).resolve().parent/'rare.json'
        if path.exists():assert rows==json.loads(path.read_text())
        else:
            with path.open('x')as f:json.dump(rows,f,indent=1);f.write('\n')
