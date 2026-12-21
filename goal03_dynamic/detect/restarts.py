"""Fixed-box symmetric tests. Exact rational rounding, no trajectory evaluations."""
import sys
from pathlib import Path
from math import comb,ceil
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'channel'))
from account import F,log,read,dec,json
from functools import cache
T=10**18
target=F(1,5)
def hi(x):return dec(F(ceil(x*T),T))
def lo(x):return dec(F(x*T//1,T))

@cache
def risk(n,bias):
    # Exact majority risk for odd n at a rational bias.
    assert n%2==1 and 0<bias<1
    a,b=bias.numerator,bias.denominator
    # Integral recurrence R_{2k+1}=R_{2k-1}-bias/2 binom(2k,k)(pq)^k
    p=(b-a)
    t=p*(b+a)
    f=(2*b)**2
    c=1
    z=p
    m=1
    d=2*b
    for k in range(1,(n+1)//2):
        c=c*2*(2*k-1)//k
        m*=t
        z=z*f-a*c*m
        d*=f
    if n<=11:
        assert z==sum(comb(n,i)*(b-a)**i*(b+a)**(n-i) for i in range(n//2+1,n+1))
    return F(z,d)

def limit(I):
    # bias solves bias * log((1+bias)/(1-bias))=I
    a,b=0,T//2
    def value(a):
        t=F(a,T)
        return [t*u for u in log((1+t)/(1-t))]
    assert 0<I<value(b)[0]
    while a+1<b:
        c=(a+b)//2
        x,y=value(c)
        if y<I:a=c
        elif x>I:b=c
        else:raise ValueError(c)
    return F(a,T),F(b,T)

def affinity(s,I,J):
    a,b=map(F,('.475476269','.525036722') if s=='A' else ('.423135912','.582169178'))
    # x=z^2. Certify a I/4 + b JS >= 1-affinity after division by x.
    deg=40
    def ratio(k):return F(2*comb(2*k,k),4**k)
    assert ratio(deg+2)<a
    c=[(a+b/k-ratio(k))/(4*k-2) for k in range(1,deg+2)]
    B=[sum(c[i]*F(comb(j,i),comb(deg,i)) for i in range(j+1)) for j in range(deg+1)]
    def check(row,d=0):
        if min(row)>=0:return 1
        assert d<35
        l,r=[],[]
        while row:
            l.append(row[0]);r.append(row[-1])
            row=[(p+q)/2 for p,q in zip(row,row[1:])]
        return check(l,d+1)+check(r[::-1],d+1)
    boxes=check(B)
    H=a*I/4+b*J
    from math import isqrt
    t=1-(1-H)**2
    j=isqrt(t.numerator*T*T//t.denominator)
    assert F(j,T)**2<=t<=F(j+1,T)**2
    return F(j,T),F(j+1,T),dict(a=dec(a),b=dec(b),affinity_loss_upper=hi(H),boxes=boxes)

def lower(I,s=None,J=None):
    x,y=limit(I)
    info={}
    if J is not None:
        a,b,info=affinity(s,I,J)
        assert b<x
        x,y=a,b
    n=1
    while risk(n,y)>target:n=2*n+1
    l=1
    assert risk(l,y)>target
    while l+2<n:
        k=((l+n)//4)*2+1
        if risk(k,y)>target:l=k
        else:n=k
    assert n==l+2 and risk(n,x)<target
    return dict(bias=[lo(x),hi(y)],joint_JS=info,last_odd_excluded=l,risk_lower=lo(risk(l,y)),
                next_odd_binary_risk_upper=hi(risk(n,x)),necessary=l+1)
def witness(a,b):
    # Mean >= a, second moment <= b. Never infer a posterior floor from a KL floor.
    z=a*a/b
    assert 0<z<1
    c,d=log(1-z)
    p,q=log(2*target)
    # .5 * (1-z)^n, with odd n
    n=ceil(p/d)
    n+=1-n%2
    assert n*z<1-z and n*d<=p and (n-2)*c>q
    # Explicit randomized rule with no likelihood evaluations.
    N=ceil(2*p/d)
    assert N*d<=2*p and (N-1)*c>2*q
    return dict(mean_lower=dec(a),second_upper=dec(b),m_lower=lo(z),alpha_upper=hi(n*z/(1-z)),
                sufficient_LLR=n,sufficient_score=N,chernoff_lower=lo(-d/2))
def endpoints():
    tab=read('joint/table')
    base=json.loads((here.parents[1]/'goal03_final/certificate.json').read_bytes())
    fifth=json.loads((here.parents[1]/'goal03r4_next/fifth_bounds.json').read_bytes())['joint']['channels']
    data={}
    for s,row in tab['camera_KL_nats'].items():
        data[s]={}
        for key in ('I_h_start','I_0_start','I_0_ss'):
            val=lower(F(row[key][1]))
            if key=='I_h_start':
                t=base['trials'][s]['trial']
                assert t==fifth[s]['trial'] and row[key]==fifth[s]['I']
                raw=val['necessary']
                val=lower(F(row[key][1]),s,F(fifth[s]['JS_upper']))
                val['KL_only_necessary']=raw
                val.update(witness(F(t['observable_mean_lower']),F(t['observable_second_upper'])))
            if key=='I_0_ss' and s=='B':
                val.update(witness(F('1.329436915e-6'),F(tab['B_witness_M2'])))
            if 'sufficient_LLR' not in val:val.update(sufficient_LLR=None,sufficient_score=None)
            val['chernoff_upper']=hi(-log(1-F(val['bias'][1])**2)[0]/2)
            data[s][key]=val
    data['threshold']=str(target)
    data['gate_D']=data['reopen']=False
    return data
if __name__=='__main__':
    assert __debug__
    print(json.dumps(endpoints(),indent=2))
