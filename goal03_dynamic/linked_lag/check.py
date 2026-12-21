"""Link the transported defect and the early defect through the same 45 triangles."""
from pathlib import Path
import sys,json
from fractions import Fraction as F
from functools import cache
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'late'))
import join as j
sys.path.insert(0,str(here.parent/'tilted_dual'))
import bound
assert __debug__
j.install()
m=j.m
load=j.load
before=m.relation
pairs=m.pairrows
def names(b):return ['bR'+x[1:] for x in b]
@cache
def added(i,p,n):
    return dict(zip(names(['b'+i+str(p)+'_'+str(k) for k in range(m.B+1)]),m.t.elev()[n]))
def relation(pr):
    n0=n1=0
    for w,center,a,kind in before(pr):
        if kind in ('ibp','late_R'):
            lead='cL' if kind=='late_R' else 'c'
            key,= [k for k in a if k.startswith(lead)]
            i,p,n=key[len(lead)],int(key[len(lead)+1]),int(key.split('_')[1])
            if i in 'ad' and p<3:
                sign=1 if kind=='late_R' else -1
                a=a.copy()
                a.update({k:sign*v for k,v in added(i,p,n).items()})
                n0+=int(sign==1);n1+=int(sign==-1)
        yield w,center,a,kind
    assert n0==n1==6*(m.N+1)

def pairrows(pr):
    for idx,b,u,A,mul,e,err in pairs(pr):
        yield idx,b,u,A,mul,e,err
        if not b:continue
        assert len(b)==9 and len(u)==190
        d=names(b)
        yield idx+344,d,{k:F() for k in u},A,mul,F(),err
        AA={k:[*v,*(-x for x in v)] for k,v in A.items()}
        yield idx+688,b+d,u,AA,mul,e,2*err

def split(a,v,s):
    a,v,s=min(a,v+s),min(v,a+s),min(s,a+v)
    x,y,z=(a+s-v)/2,(v+s-a)/2,(a+v-s)/2
    assert min(x,y,z)>=0
    return x,y,z

def charges():
    B=bound.install()
    data=load('diagonal_force/prices')
    for k,row in data['force_rms'].items():
        B.angular[k]['rms']=row
    rows={}
    for n,t in enumerate(load('collapse/two')['rows']):
        if t['x']>=3 or not all(j==-1 for i,j in t['rem']):continue
        parts=B.process(t)
        i,b=t['pair']
        k,l=['acd'[v] for v,_ in t['rem']]
        x=t['x']+1
        T=x-t['t']-int(t['kind']=='t_high')
        assert x>=T>0
        force=B.Q(2,[r['upper'] for r in B.force['two'][i+b]],T)
        direct=2*m.q[i]*B.rt(B.X(i,4,2,x)*force)
        s=min(direct,parts[-1])
        v=sum(parts[:-1])
        # 2q_i times the derivative part. Input |X_i|^2 with terminal |Y|^6.
        coef=24*m.q[i]*F(T,250)*F(B.slopes[F(T,250)][B.K[b]]['slope'])
        sg=coef*B.rt(B.X(i,3,2,x))*B.rt(B.X(k,3,6,T)*B.X(l,3,6,T),6)
        ag=F(data['pairs'][n]['gradient'])
        a=F(data['pairs'][n]['drift'])
        unit=split(a+ag,v+ag+sg,s+sg)
        rows[n]=dict(A=str(a+ag),V=str(v+ag+sg),S=str(s+sg),
                     parts=list(map(str,[a,v,s,ag,sg])),unit=list(map(str,unit)))
    assert len(rows)==45
    return rows

def prices():
    data=load('diagonal_force/prices')
    data['pairs']+=[{} for _ in range(688)]
    for key,row in load('linked_lag/prices').items():
        for off,val,tag in zip((0,344,688),row['unit'],('force_A','force_V','force_AV')):
            data['pairs'][int(key)+off]={tag:val}
    return data
def main():
    m.relation=relation
    m.pairrows=pairrows
    if '--prices' in sys.argv:return charges()
    data=prices()
    if '--propose' in sys.argv:return m.propose(data)
    params=load('linked_lag/params')
    result=m.run(data,params)
    result['prior']=load('diagonal_force/combined')['full']['sector_upper']
    result['same_controls']=m.run(data,load('diagonal_force/controls'))['full']['sector_upper']
    return result
if __name__=='__main__':print(json.dumps(main(),indent=1))
