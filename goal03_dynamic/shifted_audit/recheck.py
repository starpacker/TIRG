"""Recompute the unmodified centred score certificate on four Y,V cones."""
import sys,json
from pathlib import Path
from fractions import Fraction as F
from math import ceil
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parents[1]))
from goal03_dynamic.tail_cv.verify import P,y,v,U,upper,convert,certify
assert __debug__
def get(name):return json.loads((here.parent/(name+'.json')).read_bytes())

def check(K,p,vec,entry,split=False):
    n=p+1
    d=F('.115')
    q=K+F('2.974')
    a='adc'[(9,18,45).index(K)]
    assert len(vec)==(6 if split else 5)*n-1 and min(vec)>=0
    vals=[F(x,10**12) for x in vec]
    z,c,B,e=[vals[j:j+n] for j in range(0,4*n,n)]
    t,w=vals[4*n:5*n-1],vals[5*n-1:]
    adj=F(entry['adjustment'])
    assert 0<=adj<1
    target=adj-1
    def at(x):return sum((u*U**j for j,u in enumerate(x)),P(0))
    s=at(z)
    beta=at(B)
    dc=at(c)
    u=at(e)
    b=at(t)+target*U**p
    A=dc+u+b
    cross=s+u/2+b
    g0=s.diff(0)**2/(q*q)
    g1=4*v*s.diff(1)**2/(q*q)
    assert all(x>=0 for x in A.values()) and A and beta
    trials=[]
    for k in [9,81]:
        L=sum((z[j]*upper(j,d,0,k,False) for j in range(1,n)),P(0))
        ss=s-L/(2*q)+u/4+b
        det=beta*(A*ss-cross**2)-A*(g0+g1)
        if split:
            zero=beta+at(w)
            det=beta*zero*(A*ss-cross**2)-A*(beta*g0+zero*g1)
        for sign in [1,-1]:
            for axis in [0,1]:
                trials.append(certify(convert(det,sign,axis)))
    M=[F(s) for s in get('jac_cost/checked')['upper'][str(K)]]
    E=[F(get('six_defect/weighted')['mode'][str(K)][0]['upper'])]+[
        F(get('strong_angular/source')[f'{K}_{j}']['velocity_new']) for j in range(1,p+1)]
    D=[F(x)**2 for x in get('strong_angular/force')[str(K)]['rms']]
    old=list(map(F,get('strong_score/units')['Dminus2'][a]))
    extra=F()
    if split:
        zero_cost=list(map(F,get('shifted_audit/row')[str(K)]['zero']))
        extra=sum(u*zero_cost[j] for j,u in enumerate(w))
    pay=(sum((z[j]/q+B[j])*M[j]+c[j]*D[j]+e[j]*E[j] for j in range(n))+
         sum(u*old[j] for j,u in enumerate(t))+extra)/(1-adj)
    assert F(ceil(pay*10**18),10**18)==F(entry['bound'])
    return dict(corners=len(trials),leaves=sum(y for y,r in trials),depth=max(r for y,r in trials))

def run(split=False):
    out={}
    prior=get('shifted/split_checked' if split else 'shifted/checked')
    for tag,vec in get('shifted/split' if split else 'shifted/refined').items():
        k,p=map(int,tag.split('_'))
        out[tag]=check(k,p,vec,prior[tag],split)
    return out

if __name__=='__main__':print(json.dumps(run('--split' in sys.argv),indent=1))
