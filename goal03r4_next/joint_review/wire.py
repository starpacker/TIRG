"""Independently price the camera tail and corrected static bound; no 053 law."""
from fractions import Fraction as Q
from pathlib import Path
from mpmath import iv
import csv,json,sys
here=Path(__file__).resolve().parent
case=here.parent/'joint_fiber'
top=here.parents[1]
old=top/'goal03r3'
sys.path.insert(0,str(old/'gibbs_fix'))
import honest
iv.dps=55
R=iv.mpf
def r(x):
    y=Q(x)
    return R(y.numerator)/y.denominator
def cap(x,n=16):
    y=int((x.b*10**n).b)+1
    assert x<r(Q(y,10**n))
    return Q(y,10**n)
def fmt(x,n=16):
    y=cap(x,n)*10**n
    return f'{int(y)//10**n}.{int(y)%10**n:0{n}}'
def clock():
    with (top/'research338/excess.csv').open() as f:
        table={Q(64*int(x),10**5):Q(int(y),10**36) for x,y in csv.reader(f)}
    bound=min(y for x,y in table.items() if x<=Q('.34'))
    a=honest.raw(128);b=honest.raw(512)
    assert (a['sha']==b['sha'][:128]).all()
    # Rebuild 400 calls exactly, avoiding the convex hull code.
    P=[min(honest.bound(int(t['D'][j-1200]),t['n']) for t in (a,b)) for j in range(3000,3400)]
    assert all(y<=x for x,y in zip(P,P[1:]))
    return bound+sum(P)/10**4
def theta_tail():
    table={int(k):Q(v['call']) for k,v in json.loads((case/'tails.json').read_text('utf8')).items()}
    ticks=sorted(k for k in table if k>=410)
    assert ticks[0]==410 and ticks[-1]==4000
    total=R(0)
    for i,j in zip(ticks,ticks[1:]):
        h=R(j-i)/100;t=iv.exp(h);z=iv.exp(-R(i)/100)
        # Affine interpolation in exp(s) using normalized basis.
        right=1-h/(t-1)+z*(h/(t-1)-1/t)
        left=h+z*(1-1/t)-right
        assert left>0 and right>0
        total+=r(table[i])*left+r(table[j])*right
    total+=r(table[4000])*(82+iv.exp(-R(40)))+r('1.8e-16')
    print('number of call knots and fixed sign tail ceiling',len(ticks),fmt(total))
    return cap(total)
def main():
    oldcert=json.loads((old/'CERTIFICATE.json').read_text('utf8'),parse_float=str)
    inputs=oldcert['certified_inputs']
    paper=json.loads((case/'price.json').read_text('utf8'))
    sd=clock()
    assert sd<=Q(paper['S_upper'])
    loss=2*r('1.65')*r(sd)/(1-iv.exp(-r('1.37')))
    assert loss<r(paper['deficit'])
    print('direct corrected-clock ceiling, debit',fmt(r(sd)),fmt(loss))
    tail=theta_tail()
    assert tail<=Q(paper['components']['fixed_tail'])
    # Verify the receipt at the exact D* actually charged.
    d=Q(paper['components']['mixture'])/Q('3.24')
    x=Q(inputs['B_drive_information_upper'])
    x0=Q(oldcert['without_extra_fifth_column_assumption']['B_drive_information_upper'])
    a=Q(inputs['A_log_tail_upper'])
    upper=Q('3.24')*(d+cap(loss))+Q('4.58')*x+Q('.95')*a+tail
    assert upper<=Q(paper['B_upper'])
    assert upper+Q('4.58')*(x0-x)<=Q(paper['basic_B_upper'])
    print('D* used, B upper ceiling',float(d),fmt(r(upper),17))
    print('A sign-averaged fee, fixed labels',a,x,x0)
    assert all(m not in sys.modules for m in ('law','calendar_bound','enclose','project','replay'))
if __name__=='__main__':
    assert __debug__
    main()
