"""Independent normal completion and temperature layer bounds, no grouped TV."""
from spectral import *
from scipy.special import ndtri
from math import floor
import json
def rr(x):
    x=F(x)
    return R(x.numerator)/x.denominator
rows={}
for line in (base/'cone/force.tsv').read_text(encoding='utf8').splitlines()[1:]:
    k,p,e=map(int,line.split())
    rows[k]=F(p,10**60)
def Q(x,n=18):
    assert x>0
    a,b,c,d=R(0),R(1),R(1),x
    for i in range(1,n+1):
        a,b,c,d=b,x*b+i*a,d,x*d+i*c
    return b*iv.exp(-x*x/2)/(d*iv.sqrt(2*iv.pi))
@lru_cache(None)
def z(k):
    p=rows[k]
    q=R(floor(-ndtri(float(p/2))*1e7)-1)/10**7
    assert Q(q,31)*2>rr(p)
    return q
@lru_cache(None)
def shifted(k,i,power):
    b=power*iv.sqrt(R(9*i)/320)
    q=z(k)
    assert b<q
    return Q(q-b)+Q(q+b)
def transfer():
    vals=[]
    for i in range(64):
        v=shifted(300,i,1)
        for k in range(90,300):
            v+=shifted(k,i,1)/(80*iv.sqrt(iv.pi)*(iv.sqrt(R(k+1))+iv.sqrt(R(k))))
        vals.append(v)
    d48=sum(vals[:48]);d64=sum(vals)
    print('per-step normal completion TV48,TV64',d48.b,d64.b,flush=True)
    assert d48<R('1.16863e-12') and d64<R('4.72e-12')
    clip=iv.sqrt(R(2))*R('.100748')*iv.exp(-R(3)/R('.100748'))*(iv.exp(R('.675'))+iv.exp(R('.9')))
    print('clip, one-sided mean loss',clip.b,(clip+6*(d48+d64)).b,flush=True)
    assert clip+6*(d48+d64)<R('3.541e-11')
@lru_cache(None)
def shell(k):
    p=rr(rows[k])
    a=min((R('2.106')*p**(R(3)/8)).b,(R('2.559')*p**(R(2)/5)).b)
    b=R('.015')*p**(R(2)/5)
    g=iv.exp(R(k)/3200)*(iv.exp(R(1)/3200)-1)
    return g,a,b
@lru_cache(None)
def layers(i):
    out={90:R(0)}
    e=iv.exp(R(9*i)/320)
    for k in reversed(range(37,90)):
        g,a,b=shell(k)
        y=e*shifted(k,i,2)
        out[k]=out[k+1]+g*(y+a*a+2*b*iv.sqrt(y))
    return out
def early():
    raw=json.loads((here.parents[1]/'goal03r3/thermal.txt').read_text(encoding='utf8').splitlines()[-1])
    E=sum((8*rr(raw['prep'][u])+iv.sqrt(R(48))*R(d)/10**9)**2 for u,d in zip(('even','odd'),(497,958)))
    N=R(1);v=E
    for i in range(1,48):
        k=44+(6*i)//48
        a=iv.exp(R(k)/3200)
        v+=layers(i)[k]/(a*N)
        N=1+a*N
    out=iv.sqrt(v*N)
    assert out<R('.01645910')
    print('independent 48-step N',out.b,flush=True)
def energy():
    raw=json.loads((layer/'ordered.txt').read_text(encoding='utf8').splitlines()[-1][8:])
    for entry in raw:
        K=entry['K']
        W,_,_,_=params(K)
        u=[upper(layers(i)[K]) for i in range(1,63)]
        v=[max(1,ceil(float(x)**.5*1e15)) for x in u]
        # Ratio row upper. Check against the recorded diagonal multipliers in the receipt.
        def cost(i):
            return F(max(sum(abs(a)*b for a,b in zip(w[i],v)) for w in W),L*v[i])
        y=sum(x*cost(i) for i,x in enumerate(u))
        expected=F(entry['tail'])
        assert 0<y<=expected
        assert F(entry['cross'])**2>=(F(entry['energy'])+expected)*F(entry['back'])
        print('layer independent, original',K,float(y),float(expected),flush=True)
if __name__=='__main__':
    assert __debug__
    if 'tail' not in sys.argv:transfer()
    early()
    energy()
