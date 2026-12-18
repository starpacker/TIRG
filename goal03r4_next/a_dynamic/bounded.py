"""Bounded posterior supports and directional trigger charges. No new events."""
from pathlib import Path
import sys,csv,json
from fractions import Fraction as Q
from mpmath import iv
here=Path(__file__).resolve().parent
root=here.parents[1]
sys.path.insert(0,str(root/'goal03r3/gate_pair'))
import assess
cert=assess.cert
iv.dps=49
R=iv.mpf
def r(x):
    t=Q(x);return R(t.numerator)/t.denominator
def pos(x):return (x+abs(x))/2
def smaller(x,y):return (x+y-abs(x-y))/2
def cap(x,b):return smaller(pos(x),b)
def output(x):
    a=int((x.b*10**15).b)+1
    assert x<r(Q(a,10**15))
    return '%d.%015d'%divmod(a,10**15)
L=r('1.37')
tau=r('.30')
q=1-iv.exp(-L-tau)
a=1/(1-iv.exp(-L))
def dynamics():
    assert (L+tau)<q*2*L
    rows=list(csv.reader((cert.here.parent/'gate_pair/products.csv').open()))
    assert len(rows)==96 and cert.scales==(24,30,36)
    prices=cert.layers()
    w,t=cert.correction()
    fees=[]
    for i,c in enumerate(cert.scales):
        theta=r(Q(c,1000))
        b=theta*r('.99')
        z=[sum(int(row[j]) for row in rows) for j in (5+4*i,6+4*i)]
        avg=sum(iv.exp(R(y)/10**13) for y in z)/2
        product=w*theta*(1-iv.exp((iv.log(avg)-16)/cert.N))+b*t
        bad=(L+tau)*r('4e-9')
        tail=R(0)
        assert cert.levels[i]==990*c
        for j,k in zip(cert.levels[i:],cert.levels[i+1:]+(2740000,)):
            m,n=R(j)/10**6,R(k)/10**6
            charge=prices[j]/(n-m)
            top=smaller(L+tau,q*n)
            bot=smaller(L+tau,q*m)
            tail+=charge*(pos(top-b)-pos(bot-b))
        fee=16*(product+bad+tail)
        fees.append(fee)
        print('theta, product, excess, bad, total',c,*[output(x) for x in (product,tail,bad,fee)])
    assert all(fees[0]<x for x in fees[1:])
    dy=assess.flow(*assess.inputs(),fees[0],trace=False)
    print('q, dynamic, decrement',output(q),output(dy),float((r('.000262754')-dy).a))
    return dy
def price(dynamic):
    base=here.parent
    first=json.loads((base/'first_bounds.json').read_text('utf8'))
    old=json.loads((root/'goal03r3/CERTIFICATE.json').read_text('utf8'),parse_float=str)
    j=json.loads((base/'joint_fiber/price.json').read_text('utf8'))
    x=old['certified_inputs']
    assert Q(x['A_mixture_dynamic_upper'])==Q('.000262754')
    s=r(j['S_upper'])
    D=r(first['Dv_upper'])-a*(r('.000262754')-dynamic)
    M=r(x['A_log_tail_upper'])
    tail=r(j['components']['fixed_tail'])
    print('bounded support D',output(D))
    print('upper A',output(r('3.0061')*(D+r('1.07')*a*s)+r('1.03901')*M))
    for key in ('certified_inputs','without_extra_fifth_column_assumption'):
        k=r(old[key]['B_drive_information_upper'])
        print('upper B',key,output(r('3.01')*(D+2*L*a*s)+r('4.59')*k+r('1.22')*M+tail))
if __name__=='__main__':
    assert __debug__
    price(dynamics())
